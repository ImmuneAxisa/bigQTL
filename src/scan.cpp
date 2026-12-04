// SPDX-License-Identifier: GPL-3.0-only
// bigQTL native scans. See COPYING and inst/COPYRIGHTS for license/notices.
//
// Regression and FBM access provenance: bigstatsr (Florian Prive), GPL-3.
// We instantiate univLinReg5 and the BMAcc/SubBMAcc/BMCode256Acc accessors
// from the installed bigstatsr headers; these are not bigQTL implementations.
// FBM memory mapping uses rmio (GPL-3), including mio (MIT).
// https://github.com/privefl/bigstatsr (audited with version 1.6.2)
// https://github.com/privefl/rmio (audited with version 0.4.0)
//
// Permutation methodology and source-informed adaptations: FastQTL,
// GPL-3.0-or-later, francois-a/fastqtl at
// 3af620bac046b6e4ec06e26c95c7135e6d415c80, src/analysisPermutation.cpp.
// Original FastQTL copyright notice (preserved as published):
// Copyright (C) 2015 Olivier DELANEAU, Alfonso BUIL, Emmanouil DERMITZAKIS & Olivier DELANEAU
// Reference fork: Francois Aguet. Original upstream portions retain their
// GPL-3-or-later grant; the combined bigQTL software is distributed under GPLv3.
// bigQTL adds FBM batching, joint conditioning, streaming output and documented
// numerical guards. Beta-fit provenance is detailed in permutation_stats.h.
// bigQTL adaptations and additions: 2026-12-04.

#include <bigstatsr/univLinReg.hpp>
#include <R_ext/Rdynload.h>
#include <R_ext/Visibility.h>
#include <bigstatsr/BMCodeAcc.h>

#ifdef _OPENMP
#include <omp.h>
#endif

#include <algorithm>
#include <atomic>
#include <chrono>
#include <cmath>
#include <condition_variable>
#include <cstdint>
#include <exception>
#include <limits>
#include <mutex>
#include <numeric>
#include <random>
#include <thread>
#include <type_traits>
#include <variant>
#include <vector>

#include "arrow_output.h"
#include "permutation_stats.h"

namespace {

using Index = std::size_t;
using Values = std::vector<double>;
using Indices = std::vector<Index>;
constexpr double missing = std::numeric_limits<double>::quiet_NaN();
constexpr Index max_fit_chunk = 4096;
// Window index, stock accessor column index, R index and regression outputs.
constexpr Index fit_column_bytes = 2 * sizeof(Index) + sizeof(int) + 3 * sizeof(double);

class ScanMatrix {
    using Reader = std::variant<BMAcc<unsigned char>, BMAcc<unsigned short>,
                                BMAcc<int>, BMAcc<float>, BMAcc<double>,
                                BMCode256Acc>;

    Rcpp::XPtr<FBM> address;
    Rcpp::NumericVector code;
    // Stock accessor operators are non-const even though the mapping is read-only.
    mutable Reader reader;

    static FBM* checked_address(Rcpp::XPtr<FBM>& address) {
        if (!address.get()) Rcpp::stop("Invalid FBM address.");
        return address.get();
    }

    static Rcpp::NumericVector code_table(SEXP object) {
        if (!Rf_inherits(object, "FBM.code256")) return Rcpp::NumericVector();
        Rcpp::Reference owner(object);
        const Rcpp::NumericVector source(static_cast<SEXP>(owner.field("code256")));
        if (source.size() != 256) Rcpp::stop("Invalid FBM.code256 lookup table.");
        return Rcpp::NumericVector(source.begin(), source.end());
    }

    static Reader make_reader(FBM* matrix, const Rcpp::NumericVector& code) {
        if (code.size()) {
            if (matrix->matrix_type() != 1) Rcpp::stop("Invalid FBM.code256 storage type.");
            return BMCode256Acc(matrix, code);
        }
        switch (matrix->matrix_type()) {
        case 1: return BMAcc<unsigned char>(matrix);
        case 2: return BMAcc<unsigned short>(matrix);
        case 4: return BMAcc<int>(matrix);
        case 6: return BMAcc<float>(matrix);
        case 8: return BMAcc<double>(matrix);
        default: Rcpp::stop("Unsupported FBM storage type.");
        }
    }

public:
    explicit ScanMatrix(SEXP object)
        : address(static_cast<SEXP>(Rcpp::Reference(object).field("address"))),
          code(code_table(object)), reader(make_reader(checked_address(address), code)) {}

    Index nrow() const { return address->nrow(); }
    Index ncol() const { return address->ncol(); }

    void read(Index col, const Indices& rows, Values& out) const {
        std::visit([&](auto& access) {
            for (Index i = 0; i < rows.size(); ++i) out[i] = access(rows[i], col);
        }, reader);
    }

    Rcpp::ListOf<Rcpp::NumericVector> fit(const Rcpp::IntegerVector& rows,
                                         const Rcpp::IntegerVector& columns,
                                         const arma::mat& design,
                                         const arma::vec& phenotype, int cores) const {
        return std::visit([&](auto& access) {
            using Access = std::decay_t<decltype(access)>;
            if constexpr (std::is_same_v<Access, BMCode256Acc>) {
                return bigstatsr::univLinReg5(
                    SubBMCode256Acc(address.get(), rows, columns, code, 1),
                    design, phenotype, cores);
            } else {
                using Storage = decltype(access(Index{}, Index{}));
                return bigstatsr::univLinReg5(
                    SubBMAcc<Storage>(address.get(), rows, columns, 1),
                    design, phenotype, cores);
            }
        }, reader);
    }
};

Indices indices(SEXP object, Index limit) {
    const Rcpp::IntegerVector input(object);
    Indices out;
    out.reserve(input.size());
    for (const int j : input) {
        if (j < 1 || static_cast<Index>(j) > limit) Rcpp::stop("FBM scan index out of bounds.");
        out.push_back(static_cast<Index>(j - 1));
    }
    return out;
}

double dot(const double* x, const double* y, Index n) {
    double sum = 0;
    for (Index i = 0; i < n; ++i) sum += x[i] * y[i];
    return sum;
}

double norm2(const Values& x) {
    return dot(x.data(), x.data(), x.size());
}

void center(Values& x) {
    const double mean = std::accumulate(x.begin(), x.end(), 0.0) / x.size();
    for (auto& value : x) value -= mean;
}

double project(Values& x, const Values& basis) {
    const Index n = x.size();
    center(x);
    const double original = norm2(x);
    for (Index offset = 0; offset < basis.size(); offset += n) {
        const double* q = basis.data() + offset;
        const double coefficient = dot(x.data(), q, n);
        for (Index i = 0; i < n; ++i) x[i] -= coefficient * q[i];
    }
    const double residual = norm2(x);
    // Columns explained by the design have only rounding noise left.
    const double tolerance = 8 * n * std::numeric_limits<double>::epsilon();
    return residual > original * tolerance * tolerance ? residual : 0;
}

void rank_normalize(Values& y, Indices& order, const Values& quantiles) {
    std::iota(order.begin(), order.end(), 0);
    std::sort(order.begin(), order.end(),
              [&](Index a, Index b) { return y[a] < y[b]; });
    Index start = 0;
    while (start < order.size()) {
        Index end = start + 1;
        while (end < order.size() && y[order[end]] == y[order[start]]) ++end;
        const double normal = quantiles[start + end - 1];
        for (Index i = start; i < end; ++i) y[order[i]] = normal;
        start = end;
    }
}

struct Candidate {
    int column;
    int window_offset;
    double beta = missing;
    double se = missing;
    double cor = missing;
    double t = missing;

    Candidate(int column, int window_offset) : column(column), window_offset(window_offset) {}
};

struct EmpiricalCutoffs {
    double lower;
    double upper;
};

EmpiricalCutoffs empirical_cutoffs(const Candidate& candidate, double df) {
    // PLINK 1.9 qassoc mperm uses a tolerance of 2^-30 on the squared
    // Wald statistic. Convert the thresholds once to absolute correlations.
    // Definition reference (not a vendored PLINK routine):
    // https://github.com/chrchang/plink-ng/blob/66bc5af039e03c6a2df93ab518a5f59049125fd9/1.9/plink_assoc.c#L9080-L9116
    constexpr double epsilon = 1.0 / (1U << 30);
    const double squared_t = candidate.t * candidate.t;
    const auto to_correlation = [df](double statistic) {
        if (statistic < 0) return -1.0;
        if (!std::isfinite(statistic)) return 1.0;
        const double t = std::sqrt(statistic);
        return t / std::hypot(t, std::sqrt(df));
    };
    const double absolute = std::abs(candidate.cor);
    const double roundoff = 8 * std::numeric_limits<double>::epsilon() * absolute;
    return {std::min(to_correlation(squared_t - epsilon), absolute - roundoff),
            std::max(to_correlation(squared_t + epsilon), absolute + roundoff)};
}

struct Task {
    Index phenotype;
    Index begin;
    Index end;
    unsigned int seed;
    double interval_start;
    double interval_end;
    Indices conditioning;
};

struct Result {
    std::vector<Candidate> candidates;
    Values maxima;
    Values y;
    Values scales;
    std::vector<std::uint32_t> pointwise_counts;
    Index n_cis = 0;
    Index n_tested = 0;
    int lead = -1;
    const char* status = "empty_cis";
    bool permutations_prepared = false;
    int exceedances = NA_INTEGER;
    PermutationBetaFit permutation_fit{NA_REAL, NA_REAL, NA_REAL, NA_REAL, NA_REAL, "no_fit"};
};

struct Scan {
    const ScanMatrix& genotype;
    const ScanMatrix& phenotype;
    const Rcpp::IntegerVector& fit_rows;
    const Indices& grows;
    const Indices& prows;
    const Indices& columns;
    const Values& positions;
    const Values& basis;
    const Values& quantiles;
    const int* fixed_perms;
    Index n_perm;
    Index perm_batch;
    Index fit_chunk;
    double df;
    bool return_nominal;
    bool conditioning_enabled;

    Scan with_basis(const Values& design_basis, Index permutations) const {
        const double residual_df = static_cast<double>(grows.size()) -
            design_basis.size() / grows.size() - 1;
        return {genotype, phenotype, fit_rows, grows, prows, columns, positions, design_basis,
                quantiles, fixed_perms, permutations, perm_batch, fit_chunk, residual_df,
                return_nominal, conditioning_enabled};
    }

    void fit(const Task& task, Result& result, int cores, const arma::mat& design) const {
        const Index n = grows.size();
        result.n_cis = task.end - task.begin;
        if (!result.n_cis) return;

        if (df <= 0) {
            result.status = "no_residual_df";
            if (return_nominal) {
                for (Index j = task.begin; j < task.end; ++j)
                    result.candidates.emplace_back(columns[j] + 1, j - task.begin);
            }
            return;
        }

        Values y(n), dosage(n);
        phenotype.read(task.phenotype, prows, y);
        if (!quantiles.empty()) {
            Indices order(n);
            rank_normalize(y, order, quantiles);
        }
        center(y);
        Values observed(y);
        const double yy = project(observed, basis);
        if (!(yy > 0 && std::isfinite(yy))) {
            result.status = "constant_phenotype";
            if (conditioning_enabled && return_nominal) {
                for (Index j = task.begin; j < task.end; ++j)
                    result.candidates.emplace_back(columns[j] + 1, j - task.begin);
            }
            return;
        }
        if (n_perm) result.scales.resize(task.end - task.begin);
        if (return_nominal) result.candidates.reserve(result.n_cis);
        double best = -1;
        double best_p = std::numeric_limits<double>::infinity();
        Index best_column = genotype.ncol();
        double best_distance = std::numeric_limits<double>::infinity();
        // Keep one bounded chunk so interrupts are serviced while scanning wide
        // cis windows. Matrix inputs are read directly from the FBM in each fit.
        const int fit_cores = static_cast<int>(std::min({static_cast<Index>(cores),
                                                        result.n_cis, fit_chunk}));
        Indices chunk;
        chunk.reserve(std::min(fit_chunk, result.n_cis));
        const arma::vec phenotype_view(y.data(), n, false, true);
        for (Index begin = task.begin; begin < task.end; begin += fit_chunk) {
            Rcpp::checkUserInterrupt();
            chunk.clear();
            const Index end = begin + std::min(fit_chunk, task.end - begin);
            for (Index j = begin; j < end; ++j) chunk.push_back(j);
            Rcpp::IntegerVector fit_columns(chunk.size());
            for (Index k = 0; k < chunk.size(); ++k) fit_columns[k] = columns[chunk[k]] + 1;
            const auto fits = genotype.fit(fit_rows, fit_columns, design, phenotype_view, fit_cores);
            const Rcpp::NumericVector betas = fits[0], errors = fits[1];
            for (Index k = 0; k < chunk.size(); ++k) {
                const Index j = chunk[k], col = columns[j];
                Candidate candidate(static_cast<int>(col + 1), static_cast<int>(j - task.begin));
                if (std::find(task.conditioning.begin(), task.conditioning.end(), col) !=
                    task.conditioning.end()) {
                    if (return_nominal) result.candidates.push_back(candidate);
                    continue;
                }
                double beta = betas[k], se = errors[k];
                const double term = beta * beta + se * se * df;
                // The fitted and residual sums of squares add to yy.
                double xx = yy / term;
                const double tolerance = 64 * n * std::numeric_limits<double>::epsilon();
                // Recompute near-zero cross-product differences for dosage-scale
                // inputs and near-perfect fits using the projected vectors.
                const bool collinear = !std::isfinite(xx) || xx <= n * tolerance;
                if (collinear || se * se * df <= term * tolerance) {
                    genotype.read(col, grows, dosage);
                    xx = project(dosage, basis);
                    if (xx > 0 && std::isfinite(xx)) {
                        beta = dot(observed.data(), dosage.data(), n) / xx;
                        double rss = 0;
                        for (Index i = 0; i < n; ++i) {
                            const double residual = observed[i] - beta * dosage[i];
                            rss += residual * residual;
                        }
                        se = std::sqrt(rss / df) / std::sqrt(xx);
                    }
                }
                if (xx > 0 && std::isfinite(xx) && std::isfinite(beta) && std::isfinite(se)) {
                    ++result.n_tested;
                    candidate.beta = beta;
                    candidate.se = se;
                    candidate.t = se > 0 ? std::abs(beta) / se :
                        std::numeric_limits<double>::infinity();
                    if (n_perm) {
                        const double correlation = std::isfinite(candidate.t) ?
                            candidate.t / std::hypot(candidate.t, std::sqrt(df)) : 1;
                        candidate.cor = std::copysign(correlation, beta);
                        result.scales[j - task.begin] = (collinear ? -1 : 1) / std::sqrt(xx);
                    }
                    const double absolute = n_perm ? std::abs(candidate.cor) : candidate.t;
                    const double distance = std::max({task.interval_start - positions[j], 0.0,
                                                      positions[j] - task.interval_end});
                    const double p = conditioning_enabled ?
                        2 * R::pt(candidate.t, df, false, false) : 0;
                    const bool better = conditioning_enabled ?
                        p < best_p || (p == best_p && col < best_column) :
                        absolute > best || (absolute == best && distance < best_distance);
                    if (better) {
                        best = absolute;
                        best_p = p;
                        best_column = col;
                        best_distance = distance;
                        if (return_nominal) {
                            result.lead = static_cast<int>(result.candidates.size());
                        } else {
                            result.candidates.assign(1, candidate);
                            result.lead = 0;
                        }
                    }
                }
                if (return_nominal) result.candidates.push_back(candidate);
            }
        }
        if (result.lead < 0) {
            result.status = "no_valid_variant";
            return;
        }
        if (n_perm) result.y = std::move(y);
        result.status = "ok";
    }

    void permute(const Task& task, Result& result, const std::atomic<bool>& stop,
                 bool check_interrupt = false) const {
        if (result.lead < 0) return;
        const Index n = grows.size();
        result.maxima.resize(n_perm);
        result.pointwise_counts.resize(result.candidates.size());
        Values shuffled(perm_batch * n), work(n), dosage(n);
        Indices order(fixed_perms == nullptr ? n : 0);
        std::mt19937 engine(task.seed);
        for (Index first_perm = 0; first_perm < n_perm; first_perm += perm_batch) {
            if (check_interrupt) Rcpp::checkUserInterrupt();
            const Index batch = std::min(n_perm - first_perm, perm_batch);
            for (Index b = 0; b < batch; ++b) {
                if (stop.load(std::memory_order_relaxed)) return;
                double* target = shuffled.data() + b * n;
                if (fixed_perms == nullptr) {
                    std::iota(order.begin(), order.end(), 0);
                    std::shuffle(order.begin(), order.end(), engine);
                    for (Index i = 0; i < n; ++i) work[i] = result.y[order[i]];
                } else {
                    const int* fixed = fixed_perms + (first_perm + b) * n;
                    for (Index i = 0; i < n; ++i) work[i] = result.y[fixed[i] - 1];
                }
                const double ss = project(work, basis);
                if (ss > 0 && std::isfinite(ss)) {
                    const double scale = 1 / std::sqrt(ss);
                    for (Index i = 0; i < n; ++i) target[i] = work[i] * scale;
                } else {
                    std::fill_n(target, n, 0);
                }
            }
            Index candidate_index = 0;
            for (Index j = task.begin; j < task.end; ++j) {
                if (check_interrupt && (j - task.begin) % max_fit_chunk == 0)
                    Rcpp::checkUserInterrupt();
                if (stop.load(std::memory_order_relaxed)) return;
                const Index offset = j - task.begin;
                const bool tracked = candidate_index < result.candidates.size() &&
                    static_cast<Index>(result.candidates[candidate_index].window_offset) == offset;
                const Index output_index = candidate_index;
                if (tracked) ++candidate_index;
                const double scale = result.scales[offset];
                if (scale == 0) continue;
                const auto cutoffs = tracked ? empirical_cutoffs(result.candidates[output_index], df) :
                    EmpiricalCutoffs{1.0, 1.0};
                genotype.read(columns[j], grows, dosage);
                center(dosage);
                // Near-collinear variants need residualized dosages to avoid
                // amplifying roundoff in the shuffled phenotype's projection.
                if (scale < 0) project(dosage, basis);
                std::uint32_t count = 0;
                for (Index b = 0; b < batch; ++b) {
                    const double* perm = shuffled.data() + b * n;
                    const double absolute = std::min(1.0, std::abs(dot(perm, dosage.data(), n) * scale));
                    double& maximum = result.maxima[first_perm + b];
                    if (absolute > maximum) maximum = absolute;
                    count += (absolute > cutoffs.lower) + (absolute > cutoffs.upper);
                }
                if (tracked) result.pointwise_counts[output_index] += count;
            }
        }
    }

};

// FastQTL-style inclusive absolute-correlation comparison. The relative
// machine-precision guard protects algebraically equal floating-point values;
// unlike the pointwise EMP1 rule, this has no PLINK squared-t tolerance.
double locus_empirical_cutoff(double correlation) {
    const double absolute = std::abs(correlation);
    return absolute - 8 * std::numeric_limits<double>::epsilon() * absolute;
}

int locus_exceedances(const Values& sorted_maxima, double correlation) {
    const auto first = std::lower_bound(sorted_maxima.begin(), sorted_maxima.end(),
                                        locus_empirical_cutoff(correlation));
    return static_cast<int>(sorted_maxima.end() - first);
}

bigqtl_arrow::Rows::Statistics variant_statistics(
    const Result& result, Index j, double df, const PermutationBetaFit& fit
) {
    const auto& candidate = result.candidates[j];
    const double pvalue = std::isnan(candidate.t) ? missing :
        2 * R::pt(candidate.t, df, false, false);
    bigqtl_arrow::Rows::Statistics stats{
        candidate.beta, candidate.se, candidate.beta / candidate.se, pvalue,
        missing, missing, missing, missing
    };
    if (!std::isfinite(candidate.cor) || result.maxima.empty()) return stats;

    const double denominator = static_cast<double>(result.maxima.size()) + 1;
    const int exceedances = j == static_cast<Index>(result.lead) ? result.exceedances :
        locus_exceedances(result.maxima, candidate.cor);
    stats[4] = candidate.cor;
    stats[5] = (1 + 0.5 * result.pointwise_counts[j]) / denominator;
    stats[7] = (1 + static_cast<double>(exceedances)) / denominator;
    if (std::isfinite(fit.p_beta)) {
        if (j == static_cast<Index>(result.lead)) {
            stats[6] = fit.p_beta;
        } else {
            const double effective = permutation_stats::correlation_tail(
                std::abs(candidate.cor), fit.effective_df);
            stats[6] = R::pbeta(effective, fit.shape1, fit.shape2, true, false);
        }
    }
    return stats;
}

Rcpp::IntegerVector one_based(const Indices& columns) {
    Rcpp::IntegerVector output(columns.size());
    std::transform(columns.begin(), columns.end(), output.begin(),
                   [](Index column) { return static_cast<int>(column + 1); });
    return output;
}

Rcpp::List export_gene(Result& result, Index index, double df, Index n_perm,
                       bool permutation, bool return_nominal, bigqtl_arrow::Output& output,
                       const Indices& conditioning) {
    auto& fit = result.permutation_fit;
    if (!result.permutations_prepared && result.lead >= 0 && !result.maxima.empty()) {
        const double lead = std::abs(result.candidates[result.lead].cor);
        fit = fit_permutation_beta(lead, result.maxima, df,
                                   conditioning.empty() ? result.n_cis : result.n_tested);
        std::sort(result.maxima.begin(), result.maxima.end());
        result.exceedances = locus_exceedances(result.maxima, lead);
        result.permutations_prepared = true;
    }

    const int n = result.lead < 0 ? 0 : 1;
    Rcpp::IntegerVector column(n);
    Rcpp::NumericVector beta(n), se(n), p(n);
    Rcpp::NumericVector cor(n), p_perm(n), p_beta_snp(n), p_emp2(n);
    if (n) {
        const auto stats = variant_statistics(result, result.lead, df, fit);
        const auto r_value = [](double value) { return std::isnan(value) ? NA_REAL : value; };
        column[0] = result.candidates[result.lead].column;
        beta[0] = r_value(stats[0]);
        se[0] = r_value(stats[1]);
        p[0] = r_value(stats[3]);
        if (permutation) {
            cor[0] = r_value(stats[4]);
            p_perm[0] = r_value(stats[5]);
            p_beta_snp[0] = r_value(stats[6]);
            p_emp2[0] = r_value(stats[7]);
        }
    }

    if (return_nominal) {
        // Cis windows are fitted in position order, whereas the public
        // nominal output uses the original genotype column order.
        const auto by_column = [&](Index a, Index b) {
            return result.candidates[a].column < result.candidates[b].column;
        };
        Indices order(result.candidates.size());
        std::iota(order.begin(), order.end(), 0);
        std::sort(order.begin(), order.end(), by_column);
        for (Index row = 0; row < order.size(); ++row) {
            if (row % max_fit_chunk == 0) Rcpp::checkUserInterrupt();
            const Index j = order[row];
            output.append(index, result.candidates[j].column,
                          variant_statistics(result, j, df, fit));
        }
    }

    auto summary = Rcpp::List::create(
        Rcpp::_["column"] = column, Rcpp::_["beta"] = beta, Rcpp::_["se"] = se,
        Rcpp::_["p"] = p,
        Rcpp::_["lead"] = n ? 1 : NA_INTEGER,
        Rcpp::_["status"] = result.status,
        Rcpp::_["exceedances"] = result.exceedances,
        Rcpp::_["n_cis"] = static_cast<int>(result.n_cis),
        Rcpp::_["n_tested"] = static_cast<int>(result.n_tested),
        Rcpp::_["effective_df"] = fit.effective_df, Rcpp::_["shape1"] = fit.shape1,
        Rcpp::_["shape2"] = fit.shape2, Rcpp::_["p_effective"] = fit.p_effective,
        Rcpp::_["p_beta"] = fit.p_beta, Rcpp::_["fit_status"] = fit.status);
    if (permutation) {
        summary.push_back(cor, "cor");
        summary.push_back(p_perm, "p_perm");
        summary.push_back(p_beta_snp, "p_beta_snp");
        summary.push_back(p_emp2, "p_emp2");
    }
    const auto& context = output.current_context();
    summary.push_back(static_cast<int>(index + 1), "phenotype_index");
    summary.push_back(context.analysis, "analysis");
    summary.push_back(context.step, "step");
    summary.push_back(context.indep, "indep");
    const Rcpp::CharacterVector label = context.conditioning_snps.empty() ?
        Rcpp::CharacterVector::create(NA_STRING) :
        Rcpp::CharacterVector::create(context.conditioning_snps);
    summary.push_back(label, "conditioning_snps");
    summary.push_back(static_cast<int>(n_perm), "n_perm");
    summary.push_back(one_based(conditioning), "conditioning_indices");
    return summary;
}

Values augmented_basis(const Scan& scan, const Indices& conditioning) {
    Values basis(scan.basis);
    const Index n = scan.grows.size();
    Values dosage(n);
    const double tolerance = 8 * n * std::numeric_limits<double>::epsilon();
    for (const Index column : conditioning) {
        Rcpp::checkUserInterrupt();
        scan.genotype.read(column, scan.grows, dosage);
        center(dosage);
        const double original = norm2(dosage);
        // Reorthogonalized modified Gram-Schmidt retains the orthonormal base
        // design and identifies conditioning columns already in its span.
        project(dosage, basis);
        const double residual = project(dosage, basis);
        if (!(residual > original * tolerance * tolerance && std::isfinite(residual))) continue;
        const double scale = 1 / std::sqrt(residual);
        for (const double value : dosage) basis.push_back(value * scale);
    }
    return basis;
}

struct ConditioningOptions {
    bool enabled = false;
    bool allbutone = false;
    bool permute = false;
    int max_steps = 0;
    double threshold = 0;

    explicit ConditioningOptions(const Rcpp::List& options) {
        if (!options.containsElementNamed("conditioning")) return;
        const Rcpp::List settings(options["conditioning"]);
        enabled = Rcpp::as<bool>(settings["enabled"]);
        if (!enabled) return;
        allbutone = Rcpp::as<bool>(settings["allbutone"]);
        permute = Rcpp::as<bool>(settings["permute"]);
        max_steps = Rcpp::as<int>(settings["max_steps"]);
        threshold = Rcpp::as<double>(settings["pval_threshold"]);
        if (max_steps < 0 || !std::isfinite(threshold) || threshold < 0 || threshold > 1)
            Rcpp::stop("Invalid stepwise threshold or maximum step count.");
    }
};

Rcpp::List conditional_scan(const Scan& initial, std::vector<Task>& tasks, int cores,
                            const ConditioningOptions& options, bigqtl_arrow::Output& output) {
    std::vector<Rcpp::List> summaries;
    Rcpp::List signals(tasks.size());
    const std::atomic<bool> stop(false);
    const Index n = initial.grows.size();
    const Index conditional_perms = options.permute ? initial.n_perm : 0;
    const auto fit_stage = [&](const Scan& scan, const Task& task, Result& result) {
        const arma::mat design(scan.basis.data(), n, scan.basis.size() / n);
        scan.fit(task, result, cores, design);
    };
    const auto finish_permutations = [&](const Scan& scan, const Task& task, Result& result) {
        if (!scan.n_perm) return;
        scan.permute(task, result, stop, true);
        // Only maxima and counts are needed when exporting a reused fit.
        Values{}.swap(result.scales);
        Values{}.swap(result.y);
    };
    const auto emit = [&](Index index, const Task& task, Result& result, Index n_perm, double df,
                          const char* analysis, int step, int indep) {
        output.set_context({analysis, step, indep, output.conditioning_label(task.conditioning)});
        summaries.push_back(export_gene(result, index, df, n_perm, initial.n_perm != 0,
                                        initial.return_nominal, output, task.conditioning));
    };
    const auto passing = [&](const Result& result, double df) {
        return result.lead >= 0 &&
            2 * R::pt(result.candidates[result.lead].t, df, false, false) < options.threshold;
    };
    for (Index i = 0; i < tasks.size(); ++i) {
        Rcpp::checkUserInterrupt();
        Task& task = tasks[i];
        Indices selected = task.conditioning;
        bool advanced;
        {
            const Values basis = augmented_basis(initial, task.conditioning);
            const Scan scan = initial.with_basis(basis, initial.n_perm);
            Result result;
            fit_stage(scan, task, result);
            finish_permutations(scan, task, result);
            emit(i, task, result, scan.n_perm, scan.df, "stepwise", 0, NA_INTEGER);
            advanced = passing(result, scan.df);
            if (advanced) selected.push_back(result.candidates[result.lead].column - 1);
        }

        Result last_passing;
        double last_df = 0;
        for (Index step = 1; advanced && step <= static_cast<Index>(options.max_steps); ++step) {
            task.conditioning = selected;
            const Values basis = augmented_basis(initial, task.conditioning);
            const Scan scan = initial.with_basis(basis, conditional_perms);
            Result result;
            fit_stage(scan, task, result);
            advanced = passing(result, scan.df);
            if (!advanced) break;

            finish_permutations(scan, task, result);
            emit(i, task, result, scan.n_perm, scan.df, "stepwise", step, NA_INTEGER);
            selected.push_back(result.candidates[result.lead].column - 1);
            if (options.allbutone) {
                last_passing = std::move(result);
                last_df = scan.df;
            }
        }
        if (advanced) {
            Rcpp::warning("max_steps (%d) reached for %s; stopping stepwise conditioning",
                          options.max_steps, output.phenotype_label(i).c_str());
        }
        signals[i] = one_based(selected);

        if (!options.allbutone || selected.size() < 2) continue;
        for (Index omit = 0; omit < selected.size(); ++omit) {
            task.conditioning = selected;
            task.conditioning.erase(task.conditioning.begin() + omit);
            const int step = static_cast<int>(task.conditioning.size());
            const int indep = static_cast<int>(omit + 1);
            if (omit + 1 == selected.size() && last_passing.lead >= 0) {
                emit(i, task, last_passing, conditional_perms, last_df, "allbutone", step, indep);
            } else {
                const Values basis = augmented_basis(initial, task.conditioning);
                const Scan scan = initial.with_basis(basis, conditional_perms);
                Result result;
                fit_stage(scan, task, result);
                finish_permutations(scan, task, result);
                emit(i, task, result, scan.n_perm, scan.df, "allbutone", step, indep);
            }
        }
    }
    Rcpp::List leads(summaries.size());
    std::copy(summaries.begin(), summaries.end(), leads.begin());
    auto result = output.finish(leads);
    result.push_back(signals, "signals");
    return result;
}

} // namespace

extern "C" SEXP bigqtl_scan(
    SEXP genotype_, SEXP phenotype_, SEXP grows_, SEXP prows_, SEXP columns_,
    SEXP first_, SEXP last_, SEXP pheno_columns_, SEXP basis_, SEXP seeds_,
    SEXP fixed_perms_, SEXP n_perm_, SEXP threads_, SEXP block_bytes_, SEXP rint_,
    SEXP conditioning_, SEXP positions_, SEXP intervals_, SEXP return_nominal_,
    SEXP output_) {
    BEGIN_RCPP
    const ScanMatrix genotype(genotype_), phenotype(phenotype_);
    const Rcpp::IntegerVector fit_rows(grows_);
    const Indices grows = indices(grows_, genotype.nrow());
    const Indices prows = indices(prows_, phenotype.nrow());
    const Indices columns = indices(columns_, genotype.ncol());
    const Indices pheno_columns = indices(pheno_columns_, phenotype.ncol());
    const Rcpp::IntegerVector first(first_), last(last_), seeds(seeds_);
    const Rcpp::NumericMatrix basis_matrix(basis_), intervals(intervals_);
    const Rcpp::List conditioning(conditioning_);
    const Values positions = Rcpp::as<Values>(positions_);
    const Index n = grows.size(), count = pheno_columns.size();
    const int rank = basis_matrix.ncol();
    if (prows.size() != n || static_cast<Index>(basis_matrix.nrow()) != n ||
        rank < 1 || n <= static_cast<Index>(rank) + 1)
        Rcpp::stop("Invalid sample maps or design rank for the FBM scan.");
    if (first.size() != count || last.size() != count || seeds.size() != count ||
        conditioning.size() != count || static_cast<Index>(intervals.nrow()) != count ||
        intervals.ncol() != 2 || positions.size() != columns.size())
        Rcpp::stop("Inconsistent FBM scan metadata.");
    auto basis = Values(basis_matrix.begin(), basis_matrix.end());
    if (!std::all_of(basis.cbegin(), basis.cend(), [](double value) { return std::isfinite(value); }))
        Rcpp::stop("Non-finite design basis.");

    const Rcpp::List output_options(output_);
    const ConditioningOptions conditioning_options(output_options);
    const int n_perm = Rcpp::as<int>(n_perm_);
    const bool return_nominal = Rcpp::as<bool>(return_nominal_);
    const int threads = Rcpp::as<int>(threads_);
    const double budget = Rcpp::as<double>(block_bytes_);
    if (n_perm < 0 || threads < 1 || !std::isfinite(budget) || budget <= 0 ||
        budget >= static_cast<double>(std::numeric_limits<Index>::max()))
        Rcpp::stop("Invalid permutation count, worker count or scratch budget.");

    const int* fixed_perms = nullptr;
    if (!Rf_isNull(fixed_perms_)) {
        const Rcpp::IntegerMatrix fixed(fixed_perms_);
        if (static_cast<Index>(fixed.nrow()) != n || fixed.ncol() != n_perm)
            Rcpp::stop("Fixed permutations must have n samples by n_perm columns.");
        fixed_perms = fixed.begin();
        Indices seen(n, n_perm);
        for (int p = 0; p < n_perm; ++p) {
            Rcpp::checkUserInterrupt();
            for (Index i = 0; i < n; ++i) {
                const int v = fixed_perms[p * n + i];
                if (v < 1 || static_cast<Index>(v) > n || seen[v - 1] == static_cast<Index>(p))
                    Rcpp::stop("Invalid fixed permutation.");
                seen[v - 1] = p;
            }
        }
    }
    std::vector<Task> tasks;
    tasks.reserve(count);
    Index max_window = 0, initial_conditions = 0;
    for (Index i = 0; i < count; ++i) {
        Index begin = 0, end = 0;
        if (first[i] <= last[i]) {
            if (first[i] < 1 || static_cast<Index>(last[i]) > columns.size())
                Rcpp::stop("Cis window is out of bounds.");
            begin = first[i] - 1;
            end = last[i];
            max_window = std::max(max_window, end - begin);
        }
        tasks.push_back({pheno_columns[i], begin, end, static_cast<unsigned int>(seeds[i]),
                         intervals(i, 0), intervals(i, 1),
                         indices(conditioning[i], genotype.ncol())});
        initial_conditions = std::max(initial_conditions, tasks.back().conditioning.size());
    }
    Values quantiles;
    if (Rcpp::as<bool>(rint_)) {
        quantiles.resize(2 * n - 1);
        for (Index i = 0; i < quantiles.size(); ++i) {
            if (i % 4096 == 0) Rcpp::checkUserInterrupt();
            const double rank_value = 1.0 + 0.5 * i;
            quantiles[i] = R::qnorm((rank_value - 0.375) / (n + 0.25), 0, 1, true, false);
        }
    }

    const Index bytes = static_cast<Index>(budget);
    const bool joint = conditioning_options.enabled || initial_conditions != 0;
    const Index additional_rank = initial_conditions + (conditioning_options.enabled ?
        static_cast<Index>(conditioning_options.max_steps) + 1 : 0);
    const Index max_rank = rank + std::min({n - rank, additional_rank,
                                            max_window + initial_conditions});
    const Index perm_count = static_cast<Index>(n_perm);
    const Index values_per_sample = 7 * sizeof(double) + sizeof(Index);
    const Index bytes_per_variant = sizeof(double) + (return_nominal ? sizeof(std::uint32_t) : 0);
    if (n > (std::numeric_limits<Index>::max() - fit_column_bytes) / values_per_sample ||
        max_window > (std::numeric_limits<Index>::max() - sizeof(std::uint32_t)) /
            bytes_per_variant)
        Rcpp::stop("Sample count or cis window exceeds the supported scratch size.");
    const Index per_column = n * sizeof(double);
    const Index per_fit_thread = per_column + max_rank * sizeof(double);
    if (joint && max_rank > (bytes / per_column) / 2)
        Rcpp::stop("block_bytes is too small for the joint conditioning design.");
    const Index joint_workspace = joint ? 2 * max_rank * per_column : 0;
    const Index fit_workspace = 4 * per_column + max_rank * sizeof(double) + joint_workspace;
    const Index one_fit = fit_workspace + per_fit_thread + fit_column_bytes;
    const Index one_perm_batch = 4 * per_column + n * sizeof(Index) +
        (joint ? max_rank * per_column : 0);
    const Index variant_scratch = n_perm ? max_window * bytes_per_variant +
        (return_nominal ? 0 : sizeof(std::uint32_t)) : 0;
    const Index sample_minimum = n_perm ? std::max(one_fit, one_perm_batch) : one_fit;
    // Leave space for the per-slot maxima and the main thread's beta fit.
    if (count && (sample_minimum > bytes || variant_scratch > bytes - sample_minimum ||
                  perm_count > (bytes - sample_minimum - variant_scratch) / (2 * sizeof(double))))
        Rcpp::stop("block_bytes is too small for one FBM scan and the permutation fit.");
    const Index maxima_bytes = count ? perm_count * sizeof(double) : 0;
    const Index minimum = count ? sample_minimum + variant_scratch + maxima_bytes : 0;
    const Index workers = n_perm && count ? std::min({
        count, joint ? Index{1} : static_cast<Index>(threads),
        (bytes - maxima_bytes) / minimum}) : 0;
    const Index fit_bytes = workers ? (bytes - maxima_bytes) / workers - variant_scratch : bytes;
    const Index perm_batch = workers ? std::min(perm_count,
        (fit_bytes - maxima_bytes - (one_perm_batch - per_column)) / per_column) : 0;
    Index cores = 1;
#ifdef _OPENMP
    if ((!n_perm || joint) && count) cores = std::min({static_cast<Index>(threads), max_fit_chunk,
        (fit_bytes - fit_workspace - fit_column_bytes) / per_fit_thread});
#endif
    const Index fit_chunk = count ? std::min(max_fit_chunk,
        (fit_bytes - fit_workspace - cores * per_fit_thread) / fit_column_bytes) : 0;
    const double df = n - rank - 1;
    const Scan scan{genotype, phenotype, fit_rows, grows, prows, columns, positions, basis, quantiles,
                    fixed_perms, perm_count, perm_batch, fit_chunk, df,
                    return_nominal, conditioning_options.enabled};

    bigqtl_arrow::Output output(output_options, count, genotype.ncol(), n_perm != 0,
                                 conditioning_options.enabled);
    if (conditioning_options.enabled)
        return conditional_scan(scan, tasks, static_cast<int>(cores), conditioning_options, output);
    if (initial_conditions) {
        Rcpp::List leads(count);
        const std::atomic<bool> stop(false);
        for (Index i = 0; i < count; ++i) {
            Rcpp::checkUserInterrupt();
            const Values augmented = augmented_basis(scan, tasks[i].conditioning);
            const Index joint_rank = augmented.size() / n;
            const arma::mat joint_design(augmented.data(), n, joint_rank);
            const Scan fixed_scan = scan.with_basis(augmented, perm_count);
            Result result;
            fixed_scan.fit(tasks[i], result, static_cast<int>(cores), joint_design);
            if (n_perm) fixed_scan.permute(tasks[i], result, stop, true);
            leads[i] = export_gene(result, i, fixed_scan.df, n_perm, n_perm != 0, return_nominal,
                                   output, tasks[i].conditioning);
        }
        return output.finish(leads);
    }

    const arma::mat design(basis.data(), n, rank, false, true);
    Rcpp::List leads(count);
    if (!n_perm) {
        for (Index i = 0; i < count; ++i) {
            Result result;
            scan.fit(tasks[i], result, static_cast<int>(cores), design);
            leads[i] = export_gene(result, i, df, 0, false, return_nominal, output,
                                   tasks[i].conditioning);
        }
        return output.finish(leads);
    }

    struct Slot {
        Result result;
        Index index = 0;
        bool pending = false;
        bool ready = false;
    };
    std::vector<Slot> slots(workers);
    std::exception_ptr error;
    std::mutex mutex;
    std::condition_variable changed;
    std::atomic<bool> stop(false);
    const auto worker = [&](Index slot_index) {
        Slot& slot = slots[slot_index];
        try {
            std::unique_lock<std::mutex> lock(mutex);
            while (!stop.load()) {
                changed.wait(lock, [&] { return slot.pending || stop.load(); });
                if (stop.load()) return;
                lock.unlock();
                scan.permute(tasks[slot.index], slot.result, stop);
                lock.lock();
                slot.pending = false;
                slot.ready = true;
                changed.notify_all();
            }
        } catch (...) {
            std::lock_guard<std::mutex> lock(mutex);
            if (!error) error = std::current_exception();
            stop.store(true);
            changed.notify_all();
        }
    };
    Rcpp::checkUserInterrupt();
    std::vector<std::thread> pool;
    pool.reserve(workers);
    const auto join = [&] {
        {
            std::lock_guard<std::mutex> lock(mutex);
            stop.store(true);
            changed.notify_all();
        }
        for (auto& thread : pool) thread.join();
    };
    try {
        for (Index slot = 0; slot < workers; ++slot) pool.emplace_back(worker, slot);
        Index next = 0, finished = 0;
        while (finished < count) {
            Rcpp::checkUserInterrupt();
            std::unique_lock<std::mutex> lock(mutex);
            if (error) std::rethrow_exception(error);
            const auto ready = std::find_if(slots.begin(), slots.end(),
                                            [finished](const Slot& slot) {
                                                return slot.ready && slot.index == finished;
                                            });
            if (ready != slots.end()) {
                lock.unlock();
                leads[finished] = export_gene(ready->result, finished, df, n_perm, true,
                                              return_nominal, output, tasks[finished].conditioning);
                lock.lock();
                ready->result = Result{};
                ready->ready = false;
                ++finished;
                continue;
            }
            const auto idle = std::find_if(slots.begin(), slots.end(),
                                            [](const Slot& slot) { return !slot.pending && !slot.ready; });
            if (next < count && idle != slots.end()) {
                lock.unlock();
                scan.fit(tasks[next], idle->result, 1, design);
                lock.lock();
                idle->index = next++;
                idle->pending = true;
                changed.notify_all();
                continue;
            }
            changed.wait_for(lock, std::chrono::milliseconds(100));
        }
    } catch (...) {
        join();
        throw;
    }
    join();
    Rcpp::checkUserInterrupt();

    return output.finish(leads);
    END_RCPP
}

static const R_CallMethodDef call_methods[] = {
    {"bigqtl_scan", reinterpret_cast<DL_FUNC>(&bigqtl_scan), 20},
    {nullptr, nullptr, 0}
};

extern "C" void attribute_visible R_init_bigQTL(DllInfo* dll) {
    R_registerRoutines(dll, nullptr, call_methods, nullptr, nullptr);
    R_useDynamicSymbols(dll, FALSE);
}
