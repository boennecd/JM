#ifndef JM_SUBJECT_H
#define JM_SUBJECT_H

#include <RcppArmadillo.h>

namespace jm {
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

#endif
