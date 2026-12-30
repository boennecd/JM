#include "subject.h"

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
        jm::subject model{prior + arma::reshape(gram.row(i), q, q),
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
