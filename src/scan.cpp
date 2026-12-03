#include <bigstatsr/univLinReg.hpp>
#include <R_ext/Rdynload.h>
#include <R_ext/Visibility.h>
#include <bigstatsr/FBM.h>

#ifdef _OPENMP
#include <omp.h>
#endif

#include <algorithm>
#include <atomic>
#include <chrono>
#include <cmath>
#include <condition_variable>
#include <exception>
#include <limits>
#include <mutex>
#include <numeric>
#include <random>
#include <thread>
#include <vector>

#include "permutation_stats.h"

namespace {

using Index = std::size_t;
using Values = std::vector<double>;
using Indices = std::vector<Index>;
constexpr double missing = std::numeric_limits<double>::quiet_NaN();
constexpr Index max_fit_chunk = 4096;
constexpr Index fit_column_bytes = sizeof(Index) + 4 * sizeof(double);

struct MatrixView {
    Rcpp::XPtr<FBM> address;
    const void* data;
    Index nrow;
    Index ncol;
    int type;
    Values code;

    explicit MatrixView(SEXP object)
        : address(static_cast<SEXP>(Rcpp::Reference(object).field("address"))) {
        if (!address.get()) Rcpp::stop("Invalid FBM address.");
        data = address->matrix();
        nrow = address->nrow();
        ncol = address->ncol();
        type = address->matrix_type();
        if (type != 1 && type != 2 && type != 4 && type != 6 && type != 8)
            Rcpp::stop("Unsupported FBM storage type.");
        if (Rf_inherits(object, "FBM.code256")) {
            Rcpp::Reference owner(object);
            code = Rcpp::as<Values>(owner.field("code256"));
            if (type != 1 || code.size() != 256)
                Rcpp::stop("Invalid FBM.code256 lookup table.");
        }
    }

    template<class T>
    void read_column(Index col, const Indices& rows, bool contiguous, Values& out) const {
        const T* start = static_cast<const T*>(data) + col * nrow;
        if (contiguous) {
            std::copy_n(start + rows.front(), rows.size(), out.begin());
        } else {
            for (Index i = 0; i < rows.size(); ++i) out[i] = start[rows[i]];
        }
    }

    void read(Index col, const Indices& rows, bool contiguous, Values& out) const {
        switch (type) {
        case 1:
            read_column<unsigned char>(col, rows, contiguous, out);
            if (!code.empty()) {
                for (auto& value : out) value = code[static_cast<unsigned char>(value)];
            }
            break;
        case 2:
            read_column<unsigned short>(col, rows, contiguous, out);
            break;
        case 4:
            read_column<int>(col, rows, contiguous, out);
            for (auto& value : out) {
                if (value == std::numeric_limits<int>::min()) value = missing;
            }
            break;
        case 6:
            read_column<float>(col, rows, contiguous, out);
            break;
        case 8:
            read_column<double>(col, rows, contiguous, out);
            break;
        }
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

bool is_contiguous(const Indices& rows) {
    for (Index i = 1; i < rows.size(); ++i) {
        if (rows[i] != rows.front() + i) return false;
    }
    return true;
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

bool center_dosage(Values& x) {
    double sum = 0;
    Index observed = 0;
    for (const double value : x) {
        if (std::isinf(value)) return false;
        if (std::isfinite(value)) {
            sum += value;
            ++observed;
        }
    }
    if (observed == 0) return false;
    const double mean = sum / observed;
    if (!std::isfinite(mean)) return false;
    for (auto& value : x) value = std::isnan(value) ? 0 : value - mean;
    return true;
}

// The upstream regression reads each column in row order. Decode and center
// the column once per thread to keep its cross-products well conditioned.
struct DosageAccess {
    const MatrixView& genotype;
    const Indices& rows;
    const Indices& columns;
    const Indices& selected;
    bool contiguous;
    std::vector<Values>& scratch;
    Values& centered_ss;

    Index nrow() const { return rows.size(); }
    Index ncol() const { return selected.size(); }

    double operator()(Index i, Index j) const {
#ifdef _OPENMP
        Values& dosage = scratch[omp_get_thread_num()];
#else
        Values& dosage = scratch.front();
#endif
        if (i == 0) {
            genotype.read(columns[selected[j]], rows, contiguous, dosage);
            if (center_dosage(dosage)) {
                centered_ss[j] = norm2(dosage);
            } else {
                centered_ss[j] = 0;
                std::fill(dosage.begin(), dosage.end(), 0);
            }
        }
        return dosage[i];
    }
};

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
    double beta = missing;
    double se = missing;
    double cor = missing;
    double t = missing;

    explicit Candidate(int column) : column(column) {}
};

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
    Index n_cis = 0;
    Index n_tested = 0;
    int lead = -1;
    const char* status = "empty_cis";
};

struct Scan {
    const MatrixView& genotype;
    const MatrixView& phenotype;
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
    bool g_contiguous;
    bool p_contiguous;

    void fit(const Task& task, Result& result, int cores, const arma::mat& design) const {
        const Index n = grows.size();
        const auto candidate_in_window = [&](Index j) {
            return std::find(task.conditioning.begin(), task.conditioning.end(), columns[j]) ==
                task.conditioning.end();
        };
        for (Index j = task.begin; j < task.end; ++j) {
            if ((j - task.begin) % max_fit_chunk == 0) Rcpp::checkUserInterrupt();
            if (candidate_in_window(j)) ++result.n_cis;
        }
        if (!result.n_cis) return;

        Values y(n), dosage(n);
        phenotype.read(task.phenotype, prows, p_contiguous, y);
        if (!std::all_of(y.cbegin(), y.cend(), [](double value) { return std::isfinite(value); })) {
            result.status = "missing_phenotype";
            return;
        }
        if (!quantiles.empty()) {
            Indices order(n);
            rank_normalize(y, order, quantiles);
        }
        for (const Index col : task.conditioning) {
            genotype.read(col, grows, g_contiguous, dosage);
            if (!center_dosage(dosage)) continue;
            center(y);
            const double ss = norm2(dosage);
            if (ss > 0) {
                const double slope = dot(y.data(), dosage.data(), n) / ss;
                for (Index i = 0; i < n; ++i) y[i] -= slope * dosage[i];
            }
        }
        center(y);
        Values observed(y);
        const double yy = project(observed, basis);
        if (!(yy > 0 && std::isfinite(yy))) {
            result.status = "constant_phenotype";
            return;
        }
        if (n_perm) result.scales.resize(task.end - task.begin);
        if (return_nominal) result.candidates.reserve(result.n_cis);
        double best = -1;
        double best_distance = std::numeric_limits<double>::infinity();
        // Keep one bounded chunk so interrupts are serviced while scanning wide
        // cis windows. Matrix inputs are read directly from the FBM in each fit.
        const int fit_cores = static_cast<int>(std::min({static_cast<Index>(cores),
                                                        result.n_cis, fit_chunk}));
        std::vector<Values> scratch(fit_cores, Values(n));
        Indices chunk;
        chunk.reserve(std::min(fit_chunk, result.n_cis));
        const arma::vec phenotype_view(y.data(), n, false, true);
        for (Index begin = task.begin; begin < task.end; begin += fit_chunk) {
            Rcpp::checkUserInterrupt();
            chunk.clear();
            const Index end = begin + std::min(fit_chunk, task.end - begin);
            for (Index j = begin; j < end; ++j) {
                if (candidate_in_window(j)) chunk.push_back(j);
            }
            if (chunk.empty()) continue;
            Values centered_ss(chunk.size());
            const DosageAccess access{genotype, grows, columns, chunk, g_contiguous,
                                      scratch, centered_ss};
            const auto fits = bigstatsr::univLinReg5(access, design, phenotype_view, fit_cores);
            const Rcpp::NumericVector betas = fits[0], errors = fits[1];
            for (Index k = 0; k < chunk.size(); ++k) {
                const Index j = chunk[k], col = columns[j];
                Candidate candidate(static_cast<int>(col + 1));
                if (centered_ss[k] > 0 && std::isfinite(centered_ss[k])) {
                    double beta = betas[k], se = errors[k];
                    const double term = beta * beta + se * se * df;
                    // The fitted and residual sums of squares add to yy.
                    double xx = yy / term;
                    const double tolerance = 64 * n * std::numeric_limits<double>::epsilon();
                    // The upstream formula uses differences of cross-products.
                    // Recompute close cancellations directly to preserve precision.
                    const bool collinear = !std::isfinite(xx) || xx <= centered_ss[k] * tolerance;
                    if (collinear || se * se * df <= term * tolerance) {
                        genotype.read(col, grows, g_contiguous, dosage);
                        center_dosage(dosage);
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
                        const double correlation = std::isfinite(candidate.t) ?
                            candidate.t / std::hypot(candidate.t, std::sqrt(df)) : 1;
                        candidate.cor = std::copysign(correlation, beta);
                        if (n_perm) result.scales[j - task.begin] = (collinear ? -1 : 1) / std::sqrt(xx);
                        const double absolute = std::abs(candidate.cor);
                        const double distance = std::max({task.interval_start - positions[j], 0.0,
                                                          positions[j] - task.interval_end});
                        if (absolute > best || (absolute == best && distance < best_distance)) {
                            best = absolute;
                            best_distance = distance;
                            if (return_nominal) {
                                result.lead = static_cast<int>(result.candidates.size());
                            } else {
                                result.candidates.assign(1, candidate);
                                result.lead = 0;
                            }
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

    void permute(const Task& task, Result& result, const std::atomic<bool>& stop) const {
        if (result.lead < 0) return;
        const Index n = grows.size();
        result.maxima.resize(n_perm);
        Values shuffled(perm_batch * n), work(n), dosage(n);
        Indices order(fixed_perms == nullptr ? n : 0);
        std::mt19937 engine(task.seed);
        for (Index first_perm = 0; first_perm < n_perm; first_perm += perm_batch) {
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
            for (Index j = task.begin; j < task.end; ++j) {
                if (stop.load(std::memory_order_relaxed)) return;
                const double scale = result.scales[j - task.begin];
                if (scale == 0) continue;
                genotype.read(columns[j], grows, g_contiguous, dosage);
                center_dosage(dosage);
                // Near-collinear variants need residualized dosages to avoid
                // amplifying roundoff in the shuffled phenotype's projection.
                if (scale < 0) project(dosage, basis);
                for (Index b = 0; b < batch; ++b) {
                    const double* perm = shuffled.data() + b * n;
                    const double absolute = std::min(1.0, std::abs(dot(perm, dosage.data(), n) * scale));
                    double& maximum = result.maxima[first_perm + b];
                    if (absolute > maximum) maximum = absolute;
                }
            }
        }
    }

};

Rcpp::List to_r(const Result& result, double df) {
    const Index n = result.candidates.size();
    Rcpp::IntegerVector column(n);
    Rcpp::NumericVector beta(n), se(n), cor(n), p(n), log_p(n);
    for (Index j = 0; j < n; ++j) {
        if (j % 4096 == 0) Rcpp::checkUserInterrupt();
        const Candidate& candidate = result.candidates[j];
        column[j] = candidate.column;
        beta[j] = std::isnan(candidate.beta) ? NA_REAL : candidate.beta;
        se[j] = std::isnan(candidate.se) ? NA_REAL : candidate.se;
        cor[j] = std::isnan(candidate.cor) ? NA_REAL : candidate.cor;
        log_p[j] = std::isnan(candidate.t) ? NA_REAL :
            std::log(2.0) + R::pt(candidate.t, df, false, true);
        p[j] = std::isnan(candidate.t) ? NA_REAL : std::exp(log_p[j]);
    }
    int exceedances = NA_INTEGER;
    double effective_df = NA_REAL, shape1 = NA_REAL, shape2 = NA_REAL;
    double p_effective = NA_REAL, p_beta = NA_REAL;
    const char* fit_status = "no_fit";
    if (result.lead >= 0 && !result.maxima.empty()) {
        const double lead = std::abs(result.candidates[result.lead].cor);
        exceedances = std::count_if(result.maxima.begin(), result.maxima.end(),
                                    [&](double maximum) { return maximum >= lead - 8 * std::numeric_limits<double>::epsilon() * lead; });
        const auto fit = fit_permutation_beta(lead, result.maxima, df, result.n_cis);
        effective_df = fit.effective_df;
        shape1 = fit.shape1;
        shape2 = fit.shape2;
        p_effective = fit.p_effective;
        p_beta = fit.p_beta;
        fit_status = fit.status;
    }
    return Rcpp::List::create(
        Rcpp::_["column"] = column, Rcpp::_["beta"] = beta, Rcpp::_["se"] = se,
        Rcpp::_["cor"] = cor, Rcpp::_["p"] = p, Rcpp::_["log_p"] = log_p,
        Rcpp::_["lead"] = result.lead < 0 ? NA_INTEGER : result.lead + 1,
        Rcpp::_["status"] = result.status,
        Rcpp::_["exceedances"] = exceedances,
        Rcpp::_["n_cis"] = static_cast<int>(result.n_cis),
        Rcpp::_["n_tested"] = static_cast<int>(result.n_tested),
        Rcpp::_["effective_df"] = effective_df, Rcpp::_["shape1"] = shape1,
        Rcpp::_["shape2"] = shape2, Rcpp::_["p_effective"] = p_effective,
        Rcpp::_["p_beta"] = p_beta, Rcpp::_["fit_status"] = fit_status);
}

} // namespace

extern "C" SEXP bigqtl_scan(
    SEXP genotype_, SEXP phenotype_, SEXP grows_, SEXP prows_, SEXP columns_,
    SEXP first_, SEXP last_, SEXP pheno_columns_, SEXP basis_, SEXP seeds_,
    SEXP fixed_perms_, SEXP n_perm_, SEXP threads_, SEXP block_bytes_, SEXP rint_,
    SEXP conditioning_, SEXP positions_, SEXP intervals_, SEXP return_nominal_) {
    BEGIN_RCPP
    const MatrixView genotype(genotype_), phenotype(phenotype_);
    const Indices grows = indices(grows_, genotype.nrow);
    const Indices prows = indices(prows_, phenotype.nrow);
    const Indices columns = indices(columns_, genotype.ncol);
    const Indices pheno_columns = indices(pheno_columns_, phenotype.ncol);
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

    const int n_perm = Rcpp::as<int>(n_perm_);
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
    Index max_window = 0;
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
                         indices(conditioning[i], genotype.ncol)});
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
    const Index perm_count = static_cast<Index>(n_perm);
    const Index values_per_sample = 7 * sizeof(double) + sizeof(Index);
    if (n > (std::numeric_limits<Index>::max() - fit_column_bytes) / values_per_sample ||
        max_window > std::numeric_limits<Index>::max() / sizeof(double))
        Rcpp::stop("Sample count or cis window exceeds the supported scratch size.");
    const Index per_column = n * sizeof(double);
    const Index per_fit_thread = per_column + rank * sizeof(double);
    const Index fit_workspace = 4 * per_column + rank * sizeof(double);
    const Index one_fit = fit_workspace + per_fit_thread + fit_column_bytes;
    const Index one_perm_batch = 4 * per_column + n * sizeof(Index);
    const Index scale_scratch = n_perm ? max_window * sizeof(double) : 0;
    const Index sample_minimum = n_perm ? std::max(one_fit, one_perm_batch) : one_fit;
    // Leave space for the per-slot maxima and the main thread's beta fit.
    if (count && (sample_minimum > bytes || scale_scratch > bytes - sample_minimum ||
                  perm_count > (bytes - sample_minimum - scale_scratch) / (2 * sizeof(double))))
        Rcpp::stop("block_bytes is too small for one FBM scan and the permutation fit.");
    const Index maxima_bytes = count ? perm_count * sizeof(double) : 0;
    const Index minimum = count ? sample_minimum + scale_scratch + maxima_bytes : 0;
    const Index workers = n_perm && count ? std::min({count, static_cast<Index>(threads),
                                           (bytes - maxima_bytes) / minimum}) : 0;
    const Index fit_bytes = workers ? (bytes - maxima_bytes) / workers - scale_scratch : bytes;
    const Index perm_batch = workers ? std::min(perm_count,
        (fit_bytes - maxima_bytes - (one_perm_batch - per_column)) / per_column) : 0;
    Index cores = 1;
#ifdef _OPENMP
    if (!n_perm && count) cores = std::min({static_cast<Index>(threads), max_fit_chunk,
        (fit_bytes - fit_workspace - fit_column_bytes) / per_fit_thread});
#endif
    const Index fit_chunk = count ? std::min(max_fit_chunk,
        (fit_bytes - fit_workspace - cores * per_fit_thread) / fit_column_bytes) : 0;
    const double df = n - rank - 1;
    const Scan scan{genotype, phenotype, grows, prows, columns, positions, basis, quantiles,
                    fixed_perms, perm_count, perm_batch, fit_chunk, df,
                    Rcpp::as<bool>(return_nominal_), is_contiguous(grows), is_contiguous(prows)};

    const arma::mat design(basis.data(), n, rank, false, true);
    Rcpp::List output(count);
    if (!n_perm) {
        for (Index i = 0; i < count; ++i) {
            Result result;
            scan.fit(tasks[i], result, static_cast<int>(cores), design);
            output[i] = to_r(result, df);
        }
        return output;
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
                                            [](const Slot& slot) { return slot.ready; });
            if (ready != slots.end()) {
                lock.unlock();
                output[ready->index] = to_r(ready->result, df);
                lock.lock();
                ready->result = Result{};
                ready->ready = false;
                ++finished;
                continue;
            }
            const auto idle = std::find_if(slots.begin(), slots.end(),
                                            [](const Slot& slot) { return !slot.pending; });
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

    return output;
    END_RCPP
}

static const R_CallMethodDef call_methods[] = {
    {"bigqtl_scan", reinterpret_cast<DL_FUNC>(&bigqtl_scan), 19},
    {nullptr, nullptr, 0}
};

extern "C" void attribute_visible R_init_bigQTL(DllInfo* dll) {
    R_registerRoutines(dll, nullptr, call_methods, nullptr, nullptr);
    R_useDynamicSymbols(dll, FALSE);
}
