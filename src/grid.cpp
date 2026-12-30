#include <RcppArmadillo.h>
#include <quadLik/quadrature-armadillo.h>
#include <quadLik/gaussian/genz-keister-cache.h>
#include <quadLik/gaussian/hermite.h>
#include <algorithm>
#include <climits>

namespace {
// Integrating one gives the signed rule weights in the same order as
// the points used for the predictors, posterior moments and M-step.
struct constant_one final : quadLik::integrand {
    size_t const d;
    explicit constant_one(size_t dimension) : d(dimension) {}
    size_t n_vars() const override { return d; }
    size_t n_out() const override { return 1; }
    void eval(double const *, size_t n, double *out,
              quadLik::simple_mem_stack<double> &) const override {
        std::fill_n(out, n, 1.);
    }
};

template<class Rule>
Rcpp::List read_grid(const Rule &rule, int dimension) {
    if (dimension < 1 || dimension > 512)
        Rcpp::stop("Invalid random effect dimension");
    if (quadLik::n_points(rule, dimension) > INT_MAX)
        Rcpp::stop("Too many quadrature points");
    quadLik::simple_mem_stack<double> work;
    auto saved = quadLik::integrate_with_contributions(rule, constant_one(dimension), work);
    return Rcpp::List::create(Rcpp::_["points"] = saved.points,
        Rcpp::_["w"] = Rcpp::NumericVector(saved.mass.begin(), saved.mass.end()));
}
}

// [[Rcpp::export]]
Rcpp::List genz_rule(int dimension, int level) {
    return read_grid(quadLik::gaussian::genz_keister_cached{size_t(level)}, dimension);
}

// [[Rcpp::export]]
Rcpp::List tensor_rule(int dimension, int order) {
    return read_grid(quadLik::gaussian::hermite{order}, dimension);
}

namespace {
// The conditional terms are evaluated once on the transformed grid. This
// lets us subtract a separate log maximum for each subject across *all*
// batches before integrating the density and its first two moments.
struct joint_density final : quadLik::integrand {
    const arma::mat &b;
    arma::mat scaled;
    arma::vec peak;
    const size_t n, q, stride;
    const bool moments;
    mutable size_t start = 0;

    joint_density(const arma::mat &nodes, const arma::mat &conditional,
                  const arma::vec &prior, const arma::vec &correction,
                  bool fixed, bool moments)
        : b(nodes), scaled(conditional), peak(conditional.n_rows),
          n(conditional.n_rows), q(b.n_cols), stride(fixed ? 1 : n), moments(moments) {
        if (!n || !q || !scaled.n_cols || b.n_rows != stride * scaled.n_cols ||
            correction.n_elem != scaled.n_cols || prior.n_elem != b.n_rows)
            Rcpp::stop("Inconsistent joint density dimensions");
        peak.fill(R_NegInf);
        for (size_t j = 0; j < scaled.n_cols; ++j) {
            for (size_t i = 0; i < n; ++i) {
                double &v = scaled(i,j);
                v += prior[j * stride + (fixed ? 0 : i)] + correction[j];
                peak[i] = std::max(peak[i], v);
            }
        }
        for (double &x : peak)
            if (!std::isfinite(x)) x = 0;
        scaled.each_col() -= peak;
        scaled = arma::exp(scaled);
    }

    size_t n_vars() const override { return q; }
    // b b' is symmetric. Ask quadLik for each product only once.
    size_t n_out() const override {
        return n * (moments ? 1 + q + q * (q + 1) / 2 : 1);
    }

    void eval(const double *, size_t count, double *out,
              quadLik::simple_mem_stack<double> &) const override {
        if (count > scaled.n_cols - start)
            Rcpp::stop("Inconsistent quadrature batches");
        for (size_t i = 0; i < n; ++i) {
            for (size_t j = 0; j < count; ++j) {
                const double value = scaled(i, start + j);
                double *p = out + i * count + j;
                *p = value;
                if (!moments) continue;
                size_t row = (start + j) * stride + (stride == 1 ? 0 : i);
                size_t col = 1 + q;
                for (size_t a = 0; a < q; ++a) {
                    const double first = value * b(row,a);
                    p[(1 + a) * n * count] = first;
                    for (size_t l = 0; l <= a; ++l)
                        p[col++ * n * count] = first * b(row,l);
                }
            }
        }
        start += count;
    }
};
}

// [[Rcpp::export]]
SEXP integrate_joint(const arma::mat &b, const arma::mat &conditional,
                     const arma::vec &prior, const arma::vec &correction,
                     const arma::vec &jacobian, const arma::vec &weights,
                     int order, int level, bool fixed, bool moments) {
    joint_density f(b, conditional, prior, correction, fixed, moments);
    const size_t n = f.n, q = f.q;
    if (jacobian.n_elem != f.stride || weights.n_elem != conditional.n_cols ||
        f.n_out() > INT_MAX)
        Rcpp::stop("Invalid quadrature dimensions");
    quadLik::simple_mem_stack<double> work;
    arma::mat result(n, f.n_out() / n);
    if (level)
        quadLik::integrate(result.memptr(), *quadLik::gaussian::cached_genz_keister(q, level), f, work);
    else
        quadLik::integrate(result.memptr(), quadLik::gaussian::hermite_rule(order), f, work);
    if (f.start != conditional.n_cols)
        Rcpp::stop("Incomplete quadrature traversal");
    Rcpp::NumericVector ll(n);
    for (size_t i = 0; i < n; ++i) {
        double total = result(i,0);
        if (!(total > 0) || !std::isfinite(total)) {
            if (!moments) return Rcpp::wrap(R_NegInf);
            Rcpp::stop("Nonpositive or nonfinite quadrature integral. "
                       "Check the starting values, use more points or change the rule.");
        }
        ll[i] = f.peak[i] + std::log(total) + jacobian[fixed ? 0 : i];
    }
    if (!moments) return ll;
    // The Cox E-step reduces the signed masses to risk summaries.
    // Other survival updates reuse them for new association parameters.
    for (size_t j = 0; j < weights.n_elem; ++j)
        f.scaled.col(j) *= weights[j];
    f.scaled.each_col() /= result.col(0);
    arma::mat mean = result.cols(1,q), second(n, q*q), variance(n, q*q);
    mean.each_col() /= result.col(0);
    size_t col = 1 + q;
    for (size_t j = 0; j < q; ++j) {
        for (size_t l = 0; l <= j; ++l) {
            second.col(j*q+l) = result.col(col++) / result.col(0);
            variance.col(j*q+l) = second.col(j*q+l) - mean.col(j) % mean.col(l);
            if (l != j) {
                second.col(l*q+j) = second.col(j*q+l);
                variance.col(l*q+j) = variance.col(j*q+l);
            }
        }
    }
    return Rcpp::List::create(Rcpp::_["logLik"] = ll, Rcpp::_["mass"] = f.scaled,
        Rcpp::_["mean"] = mean, Rcpp::_["second"] = second, Rcpp::_["variance"] = variance);
}
