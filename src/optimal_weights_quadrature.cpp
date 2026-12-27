// File: optimal_weights_quadrature.cpp
// Purpose: Accumulate Fisher Hermite moments without materializing a node-by-order matrix.

#include <Rcpp.h>
#include <algorithm>
#include <cmath>
#include <climits>
#include <vector>

// Called only for GLOWr's two-sided chi-square transform with two degrees of
// freedom. The nodes and weights on [-1,1] come from the same R rule as for
// custom transforms. Work is linear in pairs, nodes and orders. Scratch space
// holds one pair's values for a centered variance and one coefficient column.
// [[Rcpp::export(name = ".fisher_hermite_cpp", rng = false)]]
Rcpp::List fisher_hermite_cpp(const Rcpp::NumericVector& mu,
                              const Rcpp::NumericVector& scale,
                              int order, const Rcpp::NumericVector& nodes,
                              const Rcpp::NumericVector& weights) {
    if (order < 0 || order == INT_MAX || mu.size() != scale.size() ||
        nodes.size() == 0 || nodes.size() != weights.size())
        Rcpp::stop("Invalid Fisher quadrature dimensions or order.");

    const int count = mu.size();
    Rcpp::NumericMatrix coefficients(order + 1, count);
    Rcpp::NumericVector variance(count), second(count);
    std::vector<double> root(order + 1), inverse(order + 1);
    for (int k = 1; k <= order; ++k) {
        root[k] = std::sqrt(static_cast<double>(k));
        inverse[k] = 1 / root[k];
    }

    const double log_two = std::log(2.0);
    std::vector<double> values, mass;
    for (int j = 0; j < count; ++j) {
        Rcpp::checkUserInterrupt();
        // Even g implies b_k(-mu,s) = (-1)^k b_k(mu,s). Use the same
        // grid for opposite means so a nearly singular solve cannot amplify
        // different summation orders for mathematically equal expectations.
        const double mean = std::abs(mu[j]), sd = scale[j];
        if (!std::isfinite(mean) || !std::isfinite(sd) || sd <= 0)
            Rcpp::stop("The mean must be finite and the scale finite and positive.");
        double* b = coefficients.begin() + static_cast<R_xlen_t>(order + 1) * j;
        values.clear();
        mass.clear();

        // Match .normal_nodes(): split exactly at the kink of |mean + sd*u|.
        const double cut = -mean / sd;
        // All positive-order basis functions integrate to zero. Subtract
        // g(mean) before accumulation to avoid leakage of a large constant.
        const double offset = -2 * (log_two + R::pnorm(mean, 0, 1, false, true));
        const int parts = (cut > -12 && cut < 12) ? 2 : 1;
        for (int part = 0; part < parts; ++part) {
            const double left = part == 0 ? -12 : cut;
            const double right = part == parts - 1 ? 12 : cut;
            const int panels = std::max(1, static_cast<int>(std::ceil((right - left) / 0.1)));
            const double step = (right - left) / panels;
            for (int i = 0; i < panels; ++i) {
                const double lo = left + i * step;
                const double hi = i == panels - 1 ? right : left + (i + 1) * step;
                const double mid = (lo + hi) / 2, half = (hi - lo) / 2;
                for (R_xlen_t r = 0; r < nodes.size(); ++r) {
                    const double u = mid + half * nodes[r];
                    const double w = half * weights[r] * R::dnorm(u, 0, 1, false);
                    // The chi-square(2) inverse survival function is -2 log(p).
                    const double z = std::abs(mean + sd * u);
                    const double y = -2 * (log_two + R::pnorm(z, 0, 1, false, true));
                    values.push_back(y);
                    mass.push_back(w);
                    b[0] += w * y;
                    second[j] += w * y * y;
                    if (order == 0) continue;
                    const double wy = w * (y - offset);
                    double prev = 1, cur = u;
                    b[1] += wy * cur;
                    for (int k = 2; k <= order; ++k) {
                        const double next = (u * cur - root[k - 1] * prev) * inverse[k];
                        b[k] += wy * next;
                        prev = cur;
                        cur = next;
                    }
                }
            }
        }
        if (mu[j] <= 0) {
            for (int k = 1; k <= order; k += 2)
                b[k] = mu[j] == 0 ? 0 : -b[k];
        }
        for (std::size_t i = 0; i < values.size(); ++i) {
            const double delta = values[i] - b[0];
            variance[j] += mass[i] * delta * delta;
        }
    }
    return Rcpp::List::create(Rcpp::Named("b") = coefficients,
                              Rcpp::Named("Eg2") = second,
                              Rcpp::Named("Var") = variance);
}
