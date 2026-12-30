#include <RcppArmadillo.h>

namespace {
// Up to a constant the log posterior is linear - quadratic plus
// a * log(V) - V^shape, where V is a sum of exponentials. For PH
// models a = 0 and shape = 1. The event predictor is in linear.
struct subject {
    arma::mat precision, design;
    arma::vec linear, offset;
    double a, shape;

    double evaluate(const arma::vec &b, arma::vec *score, arma::mat *info) const {
        arma::vec pb = precision * b;
        double value = arma::dot(linear - 0.5 * pb, b);
        if (score) {
            *score = linear - pb;
            *info = precision;
        }
        if (offset.is_empty()) return value;

        arma::vec eta = offset + design * b;
        double peak = eta.max();
        arma::vec probability = arma::exp(eta - peak);
        double total = arma::sum(probability);
        double log_v = peak + std::log(total);
        double hazard = std::exp(shape * log_v);
        if (score) {
            probability /= total;
            arma::vec mean = design.t() * probability;
            double mult = a - shape * hazard;
            *score += mult * mean;
            *info -= mult * (design.t() * (design.each_col() % probability));
            if (shape != 1.)
                *info += (mult + shape * shape * hazard) * (mean * mean.t());
        }
        return value + a * log_v - hazard;
    }

    // Damped Newton steps. The AFT term need not be concave away from the
    // mode, so use the Gaussian precision for a fallback ascent direction.
    arma::mat locate(arma::vec &b) const {
        arma::vec score, step;
        arma::mat info, upper;
        for (int iter = 0; iter < 100; ++iter) {
            double current = evaluate(b, &score, &info);
            if (!std::isfinite(current) || !score.is_finite() || !info.is_finite())
                break;
            bool definite = arma::chol(upper, info);
            if (!definite) upper = arma::chol(precision);
            step = arma::solve(arma::trimatu(upper),
                               arma::solve(arma::trimatl(upper.t()), score));
            double gain = arma::dot(score, step);
            if (definite && gain <= 1e-16)
                return upper;
            double scale = 1.;
            while (scale > 1e-12) {
                double next = evaluate(b + scale * step, nullptr, nullptr);
                if (std::isfinite(next) && next >= current + 1e-4 * scale * gain -
                    1e-14 * (1. + std::abs(current))) break;
                scale *= .5;
            }
            if (scale <= 1e-12) break;
            b += scale * step;
        }
        return {};
    }
};
}

// [[Rcpp::export]]
SEXP adaptive_nodes(const arma::mat &points, const arma::mat &linear,
                    const arma::mat &gram, const arma::mat &prior,
                    const arma::mat &design, const arma::vec &offset,
                    const Rcpp::IntegerVector &id, const arma::vec &a,
                    double shape) {
    const size_t n = linear.n_rows, q = linear.n_cols, k = points.n_rows;
    if (!n || !q || !k || points.n_cols != q || gram.n_rows != n ||
        gram.n_cols != q * q || prior.n_cols != q || prior.n_rows != q ||
        design.n_cols != q || design.n_rows != offset.n_elem ||
        static_cast<size_t>(id.size()) != design.n_rows || a.n_elem != n ||
        !(shape > 0) || n > INT_MAX / k)
        Rcpp::stop("Invalid adaptive quadrature inputs");
    std::vector<std::vector<arma::uword>> rows(n);
    for (R_xlen_t j = 0; j < id.size(); ++j) {
        if (id[j] < 1 || static_cast<size_t>(id[j]) > n)
            Rcpp::stop("Invalid risk set index");
        if (offset[j] != R_NegInf)
            rows[id[j] - 1].push_back(j);
    }

    arma::mat nodes(n * k, q);
    Rcpp::NumericVector log_jacobian(n);
    for (size_t i = 0; i < n; ++i) {
        if (i % 128 == 0) Rcpp::checkUserInterrupt();
        arma::uvec indices(rows[i]);
        subject model{prior + arma::reshape(gram.row(i), q, q),
                      design.rows(indices), linear.row(i).t(), offset.elem(indices),
                      a[i], shape};
        arma::vec mode = arma::solve(model.precision, model.linear);
        arma::mat upper = model.locate(mode);
        // Let the caller reject a trial step if the mode search failed.
        if (upper.is_empty()) return R_NilValue;
        log_jacobian[i] = -arma::sum(arma::log(upper.diag()));
        arma::mat transformed = arma::solve(arma::trimatu(upper), points.t());
        transformed.each_col() += mode;
        for (size_t j = 0; j < q; ++j)
            for (size_t l = 0; l < k; ++l)
                nodes(i + n * l, j) = transformed(j, l);
    }
    return Rcpp::List::create(Rcpp::_["b"] = nodes,
                              Rcpp::_["log.jacobian"] = log_jacobian);
}
