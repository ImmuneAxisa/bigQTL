// SPDX-License-Identifier: GPL-3.0-only
// bigQTL permutation beta fitting. See COPYING and inst/COPYRIGHTS.
//
// Source-informed adaptations of FastQTL's effective-DF learning, beta moment
// estimates and beta MLE, including the reference optimizer settings:
// https://github.com/francois-a/fastqtl/tree/3af620bac046b6e4ec06e26c95c7135e6d415c80/src
// Relevant upstream files: analysisPermutation.cpp, df.cpp and mle.cpp.
// Original FastQTL copyright notice (preserved as published):
// Copyright (C) 2015 Olivier DELANEAU, Alfonso BUIL, Emmanouil DERMITZAKIS & Olivier DELANEAU
// Reference fork: Francois Aguet. FastQTL's original portions are licensed
// under GNU GPL version 3 or (at your option) any later version. That grant
// is preserved; the combined bigQTL software is distributed under GPLv3.
//
// This is not a clean-room implementation. bigQTL uses R math functions and
// its own C++ simplex implementation instead of FastQTL's GSL calls, and adds
// fit-status reporting and explicit degenerate-case handling. No GSL source
// is vendored here. The simplex algorithm itself is standard Nelder-Mead.
// bigQTL adaptations and additions: 2026-12-04.

#ifndef BIGQTL_PERMUTATION_STATS_H
#define BIGQTL_PERMUTATION_STATS_H

#include <Rcpp.h>
#include <Rmath.h>

#include <algorithm>
#include <array>
#include <cmath>
#include <cstddef>
#include <limits>
#include <numeric>
#include <vector>

struct PermutationBetaFit {
    double effective_df;
    double shape1;
    double shape2;
    double p_effective;
    double p_beta;
    const char* status;
};

namespace permutation_stats {

constexpr double unavailable = std::numeric_limits<double>::quiet_NaN();

inline double correlation_tail(double correlation, double df) {
    const double squared = correlation * correlation;
    return squared >= 1.0 ? 0.0 : Rf_pf(df * squared / (1.0 - squared), 1.0, df, 0, 0);
}

template <std::size_t N>
using Point = std::array<double, N>;

// Nelder-Mead in one or two dimensions. Use the reference's relative initial
// steps and absolute root-mean-square simplex radius as the stopping rule.
template <std::size_t N, typename Objective>
bool minimize(Point<N>& estimate, unsigned int iterations, Objective objective) {
    struct Vertex {
        Point<N> point;
        double loss;
    };
    std::array<Vertex, N + 1> simplex;
    simplex[0] = {estimate, objective(estimate)};
    for (std::size_t axis = 0; axis < N; ++axis) {
        auto shifted = estimate;
        shifted[axis] += 0.1 * estimate[axis];
        simplex[axis + 1] = {shifted, objective(shifted)};
    }
    const auto loss_order = [](const Vertex& a, const Vertex& b) {
        return a.loss < b.loss;
    };

    for (unsigned int step = 0; step < iterations; ++step) {
        std::stable_sort(simplex.begin(), simplex.end(), loss_order);
        Point<N> face_center{};
        for (std::size_t i = 0; i < N; ++i) {
            for (std::size_t axis = 0; axis < N; ++axis) {
                face_center[axis] += simplex[i].point[axis] / N;
            }
        }
        auto trial = [&](double scale) {
            Point<N> point;
            for (std::size_t axis = 0; axis < N; ++axis) {
                point[axis] = face_center[axis] +
                    scale * (simplex.back().point[axis] - face_center[axis]);
            }
            return Vertex{point, objective(point)};
        };

        const auto reflected = trial(-1.0);
        if (reflected.loss < simplex.front().loss) {
            const auto expanded = trial(-2.0);
            simplex.back() = expanded.loss < simplex.front().loss ? expanded : reflected;
        } else if (std::isfinite(reflected.loss) && reflected.loss <= simplex[N - 1].loss) {
            simplex.back() = reflected;
        } else {
            if (reflected.loss <= simplex.back().loss) {
                simplex.back() = reflected;
            }
            const auto contracted = trial(0.5);
            if (std::isfinite(contracted.loss) && contracted.loss <= simplex.back().loss) {
                simplex.back() = contracted;
            } else {
                const auto best_point = simplex.front().point;
                for (std::size_t i = 1; i < simplex.size(); ++i) {
                    for (std::size_t axis = 0; axis < N; ++axis) {
                        simplex[i].point[axis] += (best_point[axis] - simplex[i].point[axis]) * 0.5;
                    }
                    simplex[i].loss = objective(simplex[i].point);
                }
            }
        }

        const auto best = std::min_element(simplex.begin(), simplex.end(), loss_order);
        if (!std::isfinite(best->loss)) {
            return false;
        }
        estimate = best->point;
        Point<N> center{};
        for (const auto& vertex : simplex) {
            for (std::size_t axis = 0; axis < N; ++axis) {
                center[axis] += vertex.point[axis] / simplex.size();
            }
        }
        double squared_radius = 0.0;
        for (const auto& vertex : simplex) {
            for (std::size_t axis = 0; axis < N; ++axis) {
                const double offset = vertex.point[axis] - center[axis];
                squared_radius += offset * offset;
            }
        }
        if (squared_radius / simplex.size() < 0.01 * 0.01) {
            return true;
        }
    }
    return false;
}

struct Moments {
    double mean;
    double variance;
};

inline Moments sample_moments(const std::vector<double>& values) {
    const double mean = std::accumulate(values.begin(), values.end(), 0.0) / values.size();
    double squared_error = 0.0;
    for (const double value : values) {
        const double difference = value - mean;
        squared_error += difference * difference;
    }
    return {mean, squared_error / (values.size() - 1)};
}

inline double moment_precision(Moments moments) {
    return moments.mean * (1.0 - moments.mean) / moments.variance - 1.0;
}

} // namespace permutation_stats

// The caller computes the empirical tail from the original exceedance count.
// Invoke this fit on the main R thread after the permutation workers join.
inline PermutationBetaFit fit_permutation_beta(
    double observed_abs_r, const std::vector<double>& maxima, double nominal_df,
    std::size_t cis_count
) {
    using namespace permutation_stats;
    PermutationBetaFit fit{nominal_df, unavailable, unavailable, unavailable, unavailable, "ok"};
    if (cis_count == 0 || !std::isfinite(observed_abs_r) || !(nominal_df > 0.0)) {
        fit.effective_df = unavailable;
        fit.status = "no_fit";
        return fit;
    }
    fit.p_effective = correlation_tail(observed_abs_r, nominal_df);

    const bool varied = maxima.size() > 1 &&
        std::any_of(maxima.begin() + 1, maxima.end(),
            [&](double value) { return value != maxima.front(); });
    if (!varied) {
        fit.status = "degenerate_permutations";
        // FastQTL uses a uniform beta for a single SNP or all-zero maxima.
        if (cis_count == 1 || (!maxima.empty() && maxima.front() == 0.0)) {
            fit.shape1 = fit.shape2 = 1.0;
            fit.p_beta = fit.p_effective;
        }
        return fit;
    }

    std::vector<double> p_values(maxima.size());
    const auto update_p_values = [&](double df) {
        for (std::size_t i = 0; i < maxima.size(); ++i) {
            if (i % 4096 == 0) Rcpp::checkUserInterrupt();
            p_values[i] = correlation_tail(maxima[i], df);
        }
        return sample_moments(p_values);
    };
    Point<1> df{nominal_df};
    const bool df_converged = minimize(df, 20, [&](const Point<1>& candidate) {
        if (candidate[0] > 0.0 && std::isfinite(candidate[0])) {
            const auto moments = update_p_values(candidate[0]);
            if (moments.variance > 0.0) {
                const double loss = std::abs(moments.mean * moment_precision(moments) - 1.0);
                if (std::isfinite(loss)) {
                    return loss;
                }
            }
        }
        return std::numeric_limits<double>::infinity();
    });
    if (!df_converged) {
        fit.status = "df_not_converged";
    }
    fit.effective_df = df[0];
    fit.p_effective = correlation_tail(observed_abs_r, fit.effective_df);

    const auto moments = update_p_values(fit.effective_df);
    fit.shape1 = fit.shape2 = 1.0;
    if (cis_count > 1 && moments.mean != 1.0) {
        const double precision = moment_precision(moments);
        if (!(moments.variance > 0.0 && moments.mean > 0.0 && moments.mean < 1.0 &&
              precision > 0.0 && std::isfinite(precision))) {
            fit.shape1 = fit.shape2 = unavailable;
            fit.status = "invalid_beta_moments";
            return fit;
        }
        Point<2> shapes{moments.mean * precision, (1.0 - moments.mean) * precision};
        if (cis_count > 10) {
            double log_p = 0.0;
            double log_complement = 0.0;
            for (double p : p_values) {
                if (p == 1.0) {
                    p = 0.99999999;
                }
                log_p += std::log(p);
                log_complement += std::log1p(-p);
            }
            const bool mle_converged = std::isfinite(log_p) && minimize(
                shapes, 1000, [&](const Point<2>& candidate) {
                    const double a = candidate[0];
                    const double b = candidate[1];
                    if (a > 0.0 && b > 0.0 && std::isfinite(a) && std::isfinite(b)) {
                        const double loss = p_values.size() * Rf_lbeta(a, b) -
                            (a - 1.0) * log_p - (b - 1.0) * log_complement;
                        if (std::isfinite(loss)) {
                            return loss;
                        }
                    }
                    return std::numeric_limits<double>::infinity();
                });
            if (!mle_converged) {
                fit.status = "beta_mle_not_converged";
            }
        }
        fit.shape1 = shapes[0];
        fit.shape2 = shapes[1];
    }
    fit.p_beta = Rf_pbeta(fit.p_effective, fit.shape1, fit.shape2, 1, 0);
    return fit;
}

#endif
