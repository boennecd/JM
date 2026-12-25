#include <RcppArmadillo.h>
#include <quadLik/gaussian/genz-keister-cache.h>
#include <quadLik/gaussian/hermite.h>
#include <map>

namespace {
// JM uses the same nodes in the likelihood, score and EM updates. quadLik
// exposes a grid through integrate(). Collect its coordinates on the first
// pass and integrate indicator functions on the second to get the weights.
// Points related by signs and permutations have the same weight. Only one
// indicator per symmetry class is needed, even for large sparse grids.
class grid_reader final : public quadLik::integrand {
    arma::mat &nodes;
    mutable size_t start = 0;
    std::vector<size_t> representative;

public:
    explicit grid_reader(arma::mat &nodes) : nodes(nodes) {}
    size_t n_vars() const override { return nodes.n_cols; }
    size_t n_out() const override { return std::max<size_t>(1, representative.size()); }

    void eval(const double *x, size_t count, double *out,
              quadLik::simple_mem_stack<double> &) const override {
        if (count > nodes.n_rows - start)
            Rcpp::stop("Unexpected Genz-Keister batch size");
        std::fill_n(out, count * n_out(), 0.);
        if (representative.empty()) {
            for (size_t j = 0; j < n_vars(); ++j)
                std::copy_n(x + j * count, count, nodes.colptr(j) + start);
        } else {
            for (size_t j = 0; j < representative.size(); ++j) {
                size_t i = representative[j];
                if (i >= start && i < start + count)
                    out[j * count + i - start] = 1.;
            }
        }
        start += count;
    }

    std::vector<size_t> group_nodes() {
        start = 0;
        std::map<std::vector<double>, size_t> classes;
        std::vector<double> key(n_vars());
        std::vector<size_t> group(nodes.n_rows);
        for (size_t i = 0; i < nodes.n_rows; ++i) {
            for (size_t j = 0; j < n_vars(); ++j)
                key[j] = std::abs(nodes(i, j));
            std::sort(key.begin(), key.end());
            auto entry = classes.emplace(key, classes.size());
            if (entry.second)
                representative.push_back(i);
            group[i] = entry.first->second;
        }
        return group;
    }
};
}

// [[Rcpp::export]]
Rcpp::List genz_rule(int dimension, int level) {
    auto grid = quadLik::gaussian::cached_genz_keister(dimension, level);
    arma::mat nodes(grid->n_points(), dimension);
    grid_reader reader(nodes);
    quadLik::simple_mem_stack<double> work;
    quadLik::integrate(*grid, reader, work);
    auto group = reader.group_nodes();
    auto weights = quadLik::integrate(*grid, reader, work);
    Rcpp::NumericVector w(grid->n_points());
    for (size_t i = 0; i < group.size(); ++i)
        w[i] = weights[group[i]];
    return Rcpp::List::create(Rcpp::_["points"] = nodes, Rcpp::_["w"] = w);
}

// Use the same traversal order for the predictors, integrated moments and
// M-step weights. A tensor rule can visit several batches per dimension.
// [[Rcpp::export]]
Rcpp::List tensor_rule(int dimension, int order) {
    auto rule = quadLik::gaussian::hermite_rule(order);
    size_t count = 1;
    if (dimension < 1 || dimension > 512)
        Rcpp::stop("Invalid random effect dimension");
    for (int j = 0; j < dimension; ++j) {
        if (count > INT_MAX / rule.n_nodes)
            Rcpp::stop("Too many quadrature points");
        count *= rule.n_nodes;
    }
    arma::mat nodes(count, dimension);
    grid_reader reader(nodes);
    quadLik::simple_mem_stack<double> work;
    quadLik::integrate(rule, reader, work);
    std::map<double,double> weight;
    for (size_t j = 0; j < rule.n_nodes; ++j)
        weight[rule.nodes[j]] = rule.weights[j];
    Rcpp::NumericVector w(count, 1.);
    for (int j = 0; j < dimension; ++j)
        for (size_t i = 0; i < count; ++i)
            w[i] *= weight.at(nodes(i,j));
    return Rcpp::List::create(Rcpp::_["points"] = nodes, Rcpp::_["w"] = w);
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
    size_t n_out() const override { return n * (moments ? 1 + q + q*q : 1); }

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
                for (size_t a = 0; a < q; ++a)
                    p[(1 + a) * n * count] = value * b(row,a);
                for (size_t a = 0; a < q; ++a)
                    for (size_t l = 0; l < q; ++l)
                        p[(1 + q + a*q + l) * n * count] =
                            value * b(row,a) * b(row,l);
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
    // Keep signed posterior masses for the next M-step. Its parameters
    // change during optimization, but its posterior measure stays fixed.
    for (size_t j = 0; j < weights.n_elem; ++j)
        f.scaled.col(j) *= weights[j];
    f.scaled.each_col() /= result.col(0);
    arma::mat mean = result.cols(1,q), second = result.cols(q + 1, q + q*q);
    mean.each_col() /= result.col(0);
    second.each_col() /= result.col(0);
    arma::mat variance = second;
    for (size_t j = 0; j < q; ++j)
        for (size_t l = 0; l < q; ++l)
            variance.col(j*q+l) -= mean.col(j) % mean.col(l);
    return Rcpp::List::create(Rcpp::_["logLik"] = ll, Rcpp::_["mass"] = f.scaled,
        Rcpp::_["mean"] = mean, Rcpp::_["second"] = second, Rcpp::_["variance"] = variance);
}
