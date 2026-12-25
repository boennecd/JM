#include <RcppArmadillo.h>
#include <quadLik/gaussian/genz-keister.h>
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
    auto grid = quadLik::gaussian::make_genz_keister_grid(dimension, level);
    arma::mat nodes(grid.n_points(), dimension);
    grid_reader reader(nodes);
    quadLik::simple_mem_stack<double> work;
    quadLik::integrate(grid, reader, work);
    auto group = reader.group_nodes();
    auto weights = quadLik::integrate(grid, reader, work);
    Rcpp::NumericVector w(grid.n_points());
    for (size_t i = 0; i < group.size(); ++i)
        w[i] = weights[group[i]];
    return Rcpp::List::create(Rcpp::_["points"] = nodes, Rcpp::_["w"] = w);
}
