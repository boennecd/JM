#include <RcppArmadillo.h>

namespace {
using Rcpp::NumericMatrix;
using Rcpp::NumericVector;
using Rcpp::IntegerVector;

void check_ids(const IntegerVector &id, int n) {
    for (int i : id)
        if (i < 1 || i > n)
            Rcpp::stop("Invalid subject or risk index");
}

// The marker may contain a current value, a slope, or both. Its coefficient
// includes any interaction with the subject's survival covariates.
struct marker {
    NumericMatrix event, risk;
    NumericVector coefficient;
    bool active;

    marker(const Rcpp::List &data, const NumericVector &coef, int m, int r, int k)
        : event(data[0]), risk(data[1]), coefficient(coef), active(coef.size() > 0) {
        if (active && (coef.size() != m || event.nrow() != m || event.ncol() != k ||
                       risk.nrow() != r || risk.ncol() != k))
            Rcpp::stop("Inconsistent marker dimensions");
    }
};

struct survival_term {
    const IntegerVector subject, risk;
    const NumericVector d, event_offset, risk_offset;
    const marker value, slope;
    const bool aft;
    const double shape;

    // Evaluate the log likelihood at one random-effects node. With a frozen
    // posterior, also reduce derivatives over nodes before multiplying by
    // the design matrices. This avoids one risk-set sum per coefficient.
    template<bool expected>
    Rcpp::List evaluate(int n, int k, const NumericMatrix &mass) const {
        const int m = subject.size(), r = risk.size();
        NumericMatrix ll(expected ? 0 : n, expected ? 0 : k);
        NumericVector hazard(expected ? r : 0), event_value(expected ? m : 0),
            event_slope(expected ? m : 0), risk_value(expected ? r : 0),
            risk_slope(expected ? r : 0);
        std::vector<double> total(m), terms(aft ? r : 0), peak(aft ? m : 0),
            multiplier(aft && expected ? m : 0);
        auto accumulate = [&](int h, int j, double z) {
            hazard[h] += z;
            if (value.active) risk_value[h] += z * value.risk(h,j);
            if (slope.active) risk_slope[h] += z * slope.risk(h,j);
        };
        // Process consecutive time points for the same survival record
        // together. Their posterior mass and marker coefficients agree.
        std::vector<int> ends;
        ends.reserve(m);
        for (int h = 0; h < r; ++h)
            if (h + 1 == r || risk[h] != risk[h + 1]) ends.push_back(h + 1);
        double loss = 0., log_shape_score = 0.;
        for (int j = 0; j < k; ++j) {
            if (j % 256 == 0) Rcpp::checkUserInterrupt();
            std::fill(total.begin(), total.end(), 0.);
            if (aft) std::fill(peak.begin(), peak.end(), R_NegInf);
            int start = 0;
            for (int end : ends) {
                const int i = risk[start] - 1;
                const double w = expected && !aft ? mass(subject[i] - 1,j) : 1.;
                int h = start;
                start = end;
                if (w == 0.) continue;
                const double a = value.active ? value.coefficient[i] : 0.;
                const double da = slope.active ? slope.coefficient[i] : 0.;
                double sum = total[i];
                for (; h < end; ++h) {
                    double eta = risk_offset[h];
                    if (value.active) eta += a * value.risk(h,j);
                    if (slope.active) eta += da * slope.risk(h,j);
                    if (aft) {
                        terms[h] = eta;
                        peak[i] = std::max(peak[i], eta);
                    } else {
                        // PH can accumulate the score immediately. AFT needs
                        // the full time integral before weighting the rates.
                        const double rate = std::exp(eta);
                        sum += rate;
                        if (expected) accumulate(h, j, w * rate);
                    }
                }
                total[i] = sum;
            }
            if (aft) {
                for (int h = 0; h < r; ++h) {
                    int i = risk[h] - 1;
                    terms[h] = std::exp(terms[h] - peak[i]);
                    total[i] += terms[h];
                }
            }
            for (int i = 0; i < m; ++i) {
                int s = subject[i] - 1;
                double w = expected ? mass(s,j) : 1.;
                double eta = event_offset[i];
                if (value.active) eta += value.coefficient[i] * value.event(i,j);
                if (slope.active) eta += slope.coefficient[i] * slope.event(i,j);
                double loglik = d[i] ? d[i] * eta : 0.;
                if (aft) {
                    // Differentiate with respect to log accelerated time.
                    // Normalize the shifted rates so tiny rates never require
                    // division by the unscaled cumulative rate.
                    double log_v = peak[i] + std::log(total[i]);
                    double cum = std::exp(shape * log_v);
                    if (d[i]) loglik += d[i] * (std::log(shape) + (shape - 1.) * log_v);
                    loglik -= cum;
                    if (expected) multiplier[i] = w;
                    if (expected && w != 0.) {
                        multiplier[i] *= (shape * cum - d[i] * (shape - 1.)) / total[i];
                        log_shape_score += w * ((cum - d[i]) * shape * log_v - d[i]);
                    }
                } else loglik -= total[i];
                if (expected) {
                    if (w == 0.) continue;
                    loss -= w * loglik;
                    if (value.active) event_value[i] += w * d[i] * value.event(i,j);
                    if (slope.active) event_slope[i] += w * d[i] * slope.event(i,j);
                } else ll(s,j) += loglik;
            }
            if (expected && aft) {
                for (int h = 0; h < r; ++h) {
                    double w = multiplier[risk[h] - 1];
                    if (w != 0.) accumulate(h, j, w * terms[h]);
                }
            }
        }
        if (!expected) return Rcpp::List::create(Rcpp::_["conditional"] = ll);
        return Rcpp::List::create(Rcpp::_["loss"] = loss, Rcpp::_["hazard"] = hazard,
            Rcpp::_["event.value"] = event_value, Rcpp::_["event.slope"] = event_slope,
            Rcpp::_["risk.value"] = risk_value, Rcpp::_["risk.slope"] = risk_slope,
            Rcpp::_["log.shape"] = log_shape_score);
    }
};
}

// [[Rcpp::export]]
Rcpp::List survival_terms(Rcpp::IntegerVector subject, Rcpp::IntegerVector risk,
                          Rcpp::NumericVector d, Rcpp::NumericVector event_offset,
                          Rcpp::NumericVector risk_offset, Rcpp::List value,
                          Rcpp::List slope, Rcpp::NumericVector alpha,
                          Rcpp::NumericVector dalpha, bool aft, double shape,
                          int n, int k, Rcpp::NumericMatrix mass) {
    const int m = subject.size(), r = risk.size();
    if (n < 1 || k < 1 || d.size() != m || event_offset.size() != m ||
        risk_offset.size() != r || value.size() != 2 || slope.size() != 2 ||
        (mass.size() && (mass.nrow() != n || mass.ncol() != k)))
        Rcpp::stop("Inconsistent survival dimensions");
    check_ids(subject,n);
    check_ids(risk,m);
    survival_term term{subject, risk, d, event_offset, risk_offset,
        marker(value,alpha,m,r,k), marker(slope,dalpha,m,r,k), aft, shape};
    return mass.size() ? term.evaluate<true>(n,k,mass) : term.evaluate<false>(n,k,mass);
}

// Sum the Gaussian log densities by subject without creating an
// observations-by-nodes matrix of residuals or normal densities.
// [[Rcpp::export]]
Rcpp::NumericMatrix add_longitudinal(Rcpp::NumericMatrix survival,
                                    Rcpp::NumericVector residual,
                                    Rcpp::NumericMatrix random,
                                    Rcpp::IntegerVector id, double sigma) {
    if (residual.size() != id.size() || random.nrow() != id.size() ||
        random.ncol() != survival.ncol() || !(sigma > 0.))
        Rcpp::stop("Invalid longitudinal inputs");
    check_ids(id,survival.nrow());
    const double constant = -std::log(sigma) - 0.5 * std::log(2. * arma::datum::pi);
    NumericMatrix result = Rcpp::clone(survival);
    for (int j = 0; j < random.ncol(); ++j)
        for (int i = 0; i < random.nrow(); ++i) {
            double z = (residual[i] - random(i,j)) / sigma;
            result(id[i]-1,j) += constant - 0.5 * z*z;
        }
    return result;
}

// Adaptive grids stack one row per subject within each node. Contract
// the subject's random effects directly with each observation's design
// instead of materializing a repeated matrix for every random effect.
// [[Rcpp::export]]
Rcpp::NumericMatrix adaptive_predictor(Rcpp::NumericMatrix b, Rcpp::NumericMatrix Z,
                                      Rcpp::IntegerVector id, Rcpp::IntegerVector columns,
                                      int k) {
    if (k < 1 || b.nrow() % k || id.size() != Z.nrow() || columns.size() != Z.ncol())
        Rcpp::stop("Inconsistent adaptive predictor dimensions");
    const int subjects = b.nrow() / k;
    check_ids(id, subjects);
    check_ids(columns, b.ncol());
    Rcpp::NumericMatrix result(id.size(), k);
    for (int j = 0; j < k; ++j) {
        double *out = result.begin() + static_cast<size_t>(j) * Z.nrow();
        for (int h = 0; h < Z.ncol(); ++h) {
            const double *node = b.begin() + static_cast<size_t>(columns[h] - 1) * b.nrow()
                                 + j * subjects;
            const double *z = Z.begin() + static_cast<size_t>(h) * Z.nrow();
            for (int i = 0; i < Z.nrow(); ++i)
                out[i] += z[i] * node[id[i] - 1];
        }
    }
    return result;
}

// Cox has one survival record per subject and one risk row per earlier
// event time. Compute the marker in place to avoid a risk rows x nodes
// matrix. First sum rates for the conditional density. Once quadLik has
// normalized the posterior, reduce rates and their first two derivatives
// with respect to the association coefficient.
// [[Rcpp::export]]
SEXP cox_risk(Rcpp::NumericMatrix b, Rcpp::NumericMatrix Z,
              Rcpp::IntegerVector risk, Rcpp::NumericVector fixed,
              Rcpp::NumericVector offset, double alpha, int n, int k,
              Rcpp::NumericMatrix mass) {
    const int r = Z.nrow(), q = Z.ncol();
    const bool expected = mass.size() != 0;
    if (n < 1 || k < 1 || q < 1 || b.ncol() != q || b.nrow() % k ||
        (b.nrow() / k != 1 && b.nrow() / k != n) || risk.size() != r ||
        fixed.size() != r || offset.size() != r ||
        (expected && (mass.nrow() != n || mass.ncol() != k)))
        Rcpp::stop("Inconsistent Cox risk dimensions");
    check_ids(risk, n);
    const int stride = b.nrow() / k;
    NumericMatrix total(expected ? 0 : n, expected ? 0 : k);
    NumericVector hazard(expected ? r : 0), first(expected ? r : 0);
    double second = 0.;
    for (int j = 0; j < k; ++j) {
        if (j % 128 == 0) Rcpp::checkUserInterrupt();
        for (int h = 0; h < r; ++h) {
            const int i = risk[h] - 1;
            const int row = j * stride + (stride == 1 ? 0 : i);
            const double w = expected ? mass(i,j) : 1.;
            if (w == 0.) continue;
            double random = 0.;
            for (int l = 0; l < q; ++l)
                random += Z(h,l) * b(row,l);
            const double marker = fixed[h] + random;
            const double rate = std::exp(offset[h] + alpha * marker);
            if (expected) {
                const double weighted = w * rate;
                hazard[h] += weighted;
                first[h] += weighted * marker;
                second += weighted * marker * marker;
            } else total(i,j) += rate;
        }
    }
    if (!expected) return total;
    return Rcpp::List::create(Rcpp::_["hazard"] = hazard,
                              Rcpp::_["first"] = first,
                              Rcpp::_["second"] = second);
}
