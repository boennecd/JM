#include "subject.h"
#include <quadLik/gaussian/hermite.h>
#include <quadLik/gaussian/genz-keister-cache.h>
#include <algorithm>
#include <climits>
#include <cmath>
#include <memory>

namespace {
using arma::mat;
using arma::vec;
using rows = std::vector<std::vector<arma::uword>>;

rows group_rows(const Rcpp::IntegerVector &id, size_t n) {
    rows groups(n);
    for (R_xlen_t i = 0; i < id.size(); ++i) {
        if (id[i] < 1 || size_t(id[i]) > n)
            Rcpp::stop("Invalid Cox subject index");
        groups[id[i] - 1].push_back(i);
    }
    return groups;
}

// Own the design across calls from EM and the final score calculation.
// Keep original row indices so the baseline update receives rates in order.
struct design {
    mat X, Z, Xt, Zt, Xr, Zr, W, gram, XtX;
    vec y, d;
    const size_t n, q, p;
    const int order, level;
    rows obs, risk;
    mat center, spread;
    vec jac;

    design(Rcpp::List x, const vec &y_, const vec &d_, const mat &gram_,
           Rcpp::IntegerVector id, Rcpp::IntegerVector at_risk, Rcpp::List transform,
           int order, int level)
        : X(Rcpp::as<mat>(x["X"])), Z(Rcpp::as<mat>(x["Z"])),
          Xt(Rcpp::as<mat>(x["Xtime"])), Zt(Rcpp::as<mat>(x["Ztime"])),
          Xr(Rcpp::as<mat>(x["Xtime2"])), Zr(Rcpp::as<mat>(x["Ztime2"])),
          gram(gram_), XtX(X.t() * X), y(y_), d(d_), n(d.n_elem), q(Z.n_cols), p(X.n_cols),
          order(order), level(level), obs(group_rows(id, n)), risk(group_rows(at_risk, n)) {
        if (x.containsElementNamed("W") && !Rf_isNull(x["W"]))
            W = Rcpp::as<mat>(x["W"]);
        else
            W.set_size(n, 0);
        if (!n || !q || q > 512 || !p || X.n_rows != y.n_elem || Z.n_rows != y.n_elem ||
            size_t(id.size()) != y.n_elem || Xt.n_rows != n || Zt.n_rows != n ||
            Xr.n_rows != size_t(at_risk.size()) || Zr.n_rows != Xr.n_rows ||
            Xt.n_cols != p || Xr.n_cols != p || Zt.n_cols != q || Zr.n_cols != q ||
            W.n_rows != n || gram.n_rows != n || gram.n_cols != q * q)
            Rcpp::stop("Invalid Cox design");
        // Count on a lightweight descriptor before acquiring a grid.
        // The sparse grid cache allocates all its points on a miss.
        using namespace quadLik::gaussian;
        const size_t count = level ?
            quadLik::n_points(genz_keister_cached{size_t(level)}, q) :
            quadLik::n_points(hermite{order}, q);
        if (count > INT_MAX) Rcpp::stop("Too many quadrature points");
        if (!level) {
            const auto rule = hermite_rule(order);
            const double smallest = *std::min_element(rule.weights, rule.weights + rule.n_nodes);
            double weight = 1.;
            for (size_t j = 0; j < q; ++j) weight *= smallest;
            if (weight == 0.)
                Rcpp::stop("Some Gauss-Hermite weights rounded to zero. Reduce 'GHk'.");
        }
        if (transform.size()) {
            center = Rcpp::as<mat>(transform["center"]);
            spread = Rcpp::as<mat>(transform["spread"]);
            jac = Rcpp::as<vec>(transform["jac"]);
            if ((center.n_rows != 1 && center.n_rows != n) || center.n_cols != q ||
                spread.n_rows != q * q || spread.n_cols != center.n_rows ||
                jac.n_elem != center.n_rows)
                Rcpp::stop("Invalid Cox grid transformation");
        }
    }
};

struct cox_density final : quadLik::integrand {
    const design &x;
    const vec &jump, &event;
    const double sigma, alpha, normal, logprior;
    const mat precision;
    const vec residual, xt, xr, eta;
    const bool moments, update;
    const size_t width;
    size_t s = 0;
    vec center;
    mat spread;
    double jac;
    mutable double scale, peak;

    cox_density(const design &x, const vec &beta, double sigma, const mat &D,
                const vec &gamma, double alpha, const vec &jump, const vec &event,
                bool moments, bool update)
        : x(x), jump(jump), event(event), sigma(sigma), alpha(alpha),
          normal(-std::log(sigma) - 0.5 * std::log(2 * arma::datum::pi)),
          logprior(-0.5 * arma::log_det_sympd(D)), precision(arma::inv_sympd(D)),
          residual(x.y - x.X * beta), xt(x.Xt * beta), xr(x.Xr * beta),
          eta(x.W * gamma), moments(moments), update(update),
          width(1 + x.q + x.q * (x.q + 1) / 2 + 1 + update) {}

    size_t n_vars() const override { return x.q; }
    size_t n_out() const override { return moments ? width + x.risk[s].size() : 1; }

    bool prepare(size_t i) {
        s = i;
        scale = peak = R_NegInf;
        if (x.center.n_rows) {
            const size_t j = x.center.n_rows == 1 ? 0 : s;
            center = x.center.row(j).t();
            spread = arma::reshape(x.spread.col(j), x.q, x.q);
            jac = x.jac[j];
            return true;
        }

        // Fully adaptive rule. The longitudinal likelihood and Gaussian
        // prior give a quadratic in b. The event adds a linear term.
        vec linear(x.q, arma::fill::zeros);
        for (auto j : x.obs[s])
            linear += residual[j] * x.Z.row(j).t();
        linear = linear / (sigma * sigma) + x.d[s] * alpha * x.Zt.row(s).t();
        std::vector<arma::uword> active;
        for (auto h : x.risk[s])
            if (jump[h] != R_NegInf) active.push_back(h);
        arma::uvec indices(active);
        jm::subject model{
            precision + arma::reshape(x.gram.row(s), x.q, x.q) / (sigma * sigma),
            alpha * x.Zr.rows(indices), linear,
            alpha * xr.elem(indices) + eta[s] + jump.elem(indices), 0., 1.};
        center = arma::solve(model.precision, model.linear);
        mat upper = model.locate(center);
        if (upper.is_empty()) return false;
        jac = -arma::sum(arma::log(upper.diag()));
        spread = arma::inv(arma::trimatu(upper));
        return true;
    }

    // One column per quantity, one row per node. The first column holds
    // the log density until we know the scale for this subject.
    void eval(const double *z, size_t k, double *out,
              quadLik::simple_mem_stack<double> &work) const override {
        const size_t q = x.q;
        double *b = work.get(q);
        for (size_t j = 0; j < k; ++j) {
            double *v = out + j;
            double ref = 0., prior = 0.;
            for (size_t l = 0; l < q; ++l) {
                const double u = z[l * k + j];
                ref += u * u;
                b[l] = center[l];
                for (size_t t = 0; t < q; ++t)
                    b[l] += spread(l,t) * z[t * k + j];
                if (moments) v[(1 + l) * k] = b[l];
            }
            size_t col = 1 + q;
            for (size_t l = 0; l < q; ++l) {
                double dot = 0.;
                for (size_t t = 0; t < q; ++t) dot += precision(l,t) * b[t];
                prior += b[l] * dot;
                if (moments)
                    for (size_t t = 0; t <= l; ++t)
                        v[col++ * k] = b[l] * b[t];
            }
            // Cancel quadLik's standard normal density and apply N(0,D).
            double logp = logprior + 0.5 * (ref - prior);
            for (auto i : x.obs[s]) {
                double r = residual[i];
                for (size_t t = 0; t < q; ++t) r -= b[t] * x.Z(i,t);
                r /= sigma;
                logp += normal - 0.5 * r * r;
            }
            if (x.d[s]) {
                double marker = xt[s];
                for (size_t t = 0; t < q; ++t) marker += x.Zt(s,t) * b[t];
                logp += x.d[s] * (event[s] + eta[s] + alpha * marker);
            }

            // Reuse each increment h for the likelihood, the baseline
            // update and the two association derivatives h*m and h*m^2.
            double sum = 0., first = 0., second = 0.;
            size_t row = width;
            for (auto h : x.risk[s]) {
                double marker = xr[h];
                for (size_t t = 0; t < q; ++t) marker += x.Zr(h,t) * b[t];
                const double rate = std::exp(eta[s] + jump[h] + alpha * marker);
                sum += rate;
                if (moments) {
                    v[row++ * k] = rate;
                    first += rate * marker;
                    if (update) second += rate * marker * marker;
                }
            }
            if (moments) v[col * k] = first;
            if (update) v[(col + 1) * k] = second;
            *v = logp - sum;
            peak = std::max(peak, *v);
        }

        // All batches must use the same scale, including signed rules.
        // If a later batch raises the peak, finish finding the maximum
        // without exponentiating unsafe values. The caller retries once.
        if (scale == R_NegInf) scale = peak;
        if (!std::isfinite(scale) || peak > scale) {
            std::fill_n(out, k * n_out(), 0.);
            return;
        }
        for (size_t j = 0; j < k; ++j) out[j] = std::exp(out[j] - scale);
        for (size_t c = 1; c < n_out(); ++c) {
            double *v = out + c * k;
            for (size_t j = 0; j < k; ++j)
                v[j] = out[j] == 0. ? 0. : out[j] * v[j];
        }
    }
};

// Reduce one patient's integrated columns before reusing the workspace.
// The two Hessians differentiate the negative complete-data log likelihood
// with the posterior held fixed, as required by the Cox Newton updates.
struct summaries {
    Rcpp::NumericVector hazard, beta, survival;
    mat mean, second, variance, H, G;
    double rss = 0.;

    explicit summaries(const cox_density &f)
        : hazard(f.x.Xr.n_rows), beta(f.x.p), survival(f.x.W.n_cols + 1),
          mean(f.x.n, f.x.q), second(f.x.n, f.x.q * f.x.q),
          variance(f.x.n, f.x.q * f.x.q) {
        if (f.update) {
            H = f.x.XtX / (f.sigma * f.sigma);
            G.zeros(survival.size(), survival.size());
        }
    }

    void add(const cox_density &f, const double *v) {
        const design &x = f.x;
        const size_t s = f.s, q = x.q, a = x.W.n_cols;
        const double den = v[0];
        size_t col = 1 + q;
        double event_mean = f.xt[s];
        for (size_t l = 0; l < q; ++l) {
            mean(s,l) = v[1 + l] / den;
            event_mean += mean(s,l) * x.Zt(s,l);
            for (size_t t = 0; t <= l; ++t) {
                const double u = v[col++] / den;
                second(s,l*q+t) = second(s,t*q+l) = u;
                const double cov = u - mean(s,l) * mean(s,t);
                variance(s,l*q+t) = variance(s,t*q+l) = cov;
                rss += cov * (x.gram(s,l*q+t) + (l == t ? 0. : x.gram(s,t*q+l)));
            }
        }
        for (auto i : x.obs[s]) {
            double e = f.residual[i];
            for (size_t l = 0; l < q; ++l) e -= mean(s,l) * x.Z(i,l);
            rss += e * e;
            for (size_t t = 0; t < x.p; ++t)
                beta[t] -= e * x.X(i,t) / (f.sigma * f.sigma);
        }

        const double first = v[col++] / den;
        survival[a] += first - x.d[s] * event_mean;
        if (f.update) G(a,a) += v[col++] / den;
        for (size_t t = 0; t < x.p; ++t)
            beta[t] -= x.d[s] * f.alpha * x.Xt(s,t);
        double total = 0.;
        for (auto h : x.risk[s]) {
            const double rate = v[col++] / den;
            hazard[h] = rate;
            total += rate;
            for (size_t t = 0; t < x.p; ++t) {
                const double grad = rate * f.alpha * x.Xr(h,t);
                beta[t] += grad;
                if (f.update)
                    for (size_t l = 0; l <= t; ++l)
                        H(l,t) += grad * f.alpha * x.Xr(h,l);
            }
        }
        for (size_t t = 0; t < a; ++t) {
            survival[t] += (total - x.d[s]) * x.W(s,t);
            if (f.update) {
                G(t,a) += first * x.W(s,t);
                for (size_t l = 0; l <= t; ++l)
                    G(l,t) += total * x.W(s,t) * x.W(s,l);
            }
        }
    }

    Rcpp::List result(const Rcpp::NumericVector &ll) const {
        using namespace Rcpp;
        List z = List::create(_["score"] = survival, _["hazard"] = hazard);
        if (!G.is_empty()) z["hessian"] = arma::symmatu(G);
        List ans = List::create(_["logLik"] = ll, _["mean"] = mean, _["second"] = second,
            _["variance"] = variance, _["rss"] = rss, _["beta"] = beta, _["survival"] = z);
        if (!H.is_empty()) ans["hessian"] = arma::symmatu(H);
        return ans;
    }
};

template<class Rule>
SEXP integrate_subjects(const Rule &rule, cox_density &f) {
    quadLik::simple_mem_stack<double> work;
    std::vector<double> sums;
    Rcpp::NumericVector ll(f.x.n);
    std::unique_ptr<summaries> stats;
    if (f.moments) stats = std::make_unique<summaries>(f);
    for (size_t i = 0; i < f.x.n; ++i) {
        if (i % 64 == 0) Rcpp::checkUserInterrupt();
        if (!f.prepare(i)) {
            if (!f.moments) return Rcpp::wrap(R_NegInf);
            Rcpp::stop("Cannot find a conditional mode with positive definite information");
        }
        sums.resize(f.n_out());
        quadLik::integrate(sums.data(), rule, f, work);
        if (f.peak > f.scale) {
            f.scale = f.peak;
            quadLik::integrate(sums.data(), rule, f, work);
        }
        if (!(sums[0] > 0) || !std::isfinite(sums[0])) {
            if (!f.moments) return Rcpp::wrap(R_NegInf);
            Rcpp::stop("Nonpositive or nonfinite quadrature integral. "
                       "Check the starting values, use more points or change the rule.");
        }
        ll[i] = f.scale + std::log(sums[0]) + f.jac;
        if (stats) stats->add(f, sums.data());
    }
    if (!stats) return ll;
    return stats->result(ll);
}
}

// [[Rcpp::export]]
SEXP cox_design(Rcpp::List x, const arma::vec &y, const arma::vec &d,
                const arma::mat &gram, Rcpp::IntegerVector id,
                Rcpp::IntegerVector risk, Rcpp::List transform, int order, int level) {
    return Rcpp::XPtr<design>(new design(x, y, d, gram, id, risk, transform, order, level), true);
}

// [[Rcpp::export]]
SEXP cox_integrate(SEXP data, const arma::vec &beta, double sigma, const arma::mat &D,
                   const arma::vec &gamma, double alpha, const arma::vec &jump,
                   const arma::vec &event, bool moments, bool update) {
    Rcpp::XPtr<design> ptr(data);
    const design &x = *ptr;
    if (beta.n_elem != x.p || gamma.n_elem != x.W.n_cols || D.n_rows != x.q ||
        D.n_cols != x.q || event.n_elem != x.n || jump.n_elem != x.Xr.n_rows ||
        !(sigma > 0) || (update && !moments))
        Rcpp::stop("Invalid Cox quadrature inputs");
    cox_density f(x, beta, sigma, D, gamma, alpha, jump, event, moments, update);
    if (x.level)
        return integrate_subjects(*quadLik::gaussian::cached_genz_keister(x.q, x.level), f);
    return integrate_subjects(quadLik::gaussian::hermite_rule(x.order), f);
}
