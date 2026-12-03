#include <Rcpp.h>
#include <R_ext/Rdynload.h>
#include <R_ext/Visibility.h>
#include <bigstatsr/FBM.h>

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

bool impute(Values& x) {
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
    for (auto& value : x) {
        if (std::isnan(value)) value = mean;
    }
    return true;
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
    double df;
    bool return_nominal;
    bool g_contiguous;
    bool p_contiguous;

    void run(const Task& task, Result& result, const std::atomic<bool>& stop) const {
        const Index n = grows.size();
        for (Index j = task.begin; j < task.end; ++j) {
            if (stop.load(std::memory_order_relaxed)) return;
            if (std::find(task.conditioning.begin(), task.conditioning.end(), columns[j]) ==
                task.conditioning.end()) ++result.n_cis;
        }
        if (!result.n_cis) return;
        Values y(n), observed(n), dosage(n);
        Indices order(n);
        phenotype.read(task.phenotype, prows, p_contiguous, y);
        if (!std::all_of(y.cbegin(), y.cend(), [](double value) { return std::isfinite(value); })) {
            result.status = "missing_phenotype";
            return;
        }
        if (!quantiles.empty()) rank_normalize(y, order, quantiles);
        for (const Index col : task.conditioning) {
            genotype.read(col, grows, g_contiguous, dosage);
            if (!impute(dosage)) continue;
            center(dosage);
            center(y);
            const double ss = norm2(dosage);
            if (ss > 0) {
                const double slope = dot(y.data(), dosage.data(), n) / ss;
                for (Index i = 0; i < n; ++i) y[i] -= slope * dosage[i];
            }
        }
        observed = y;
        const double yy = project(observed, basis);
        if (!(yy > 0 && std::isfinite(yy))) {
            result.status = "constant_phenotype";
            return;
        }
        const double observed_scale = std::sqrt(yy);
        const double inverse = 1 / observed_scale;
        for (auto& value : observed) value *= inverse;

        // Permutation batches occupy bounded memory. When the complete
        // phenotype-permutation matrix fits, each dosage is projected once.
        result.maxima.resize(n_perm);
        Values shuffled(n_perm ? perm_batch * n : 0);
        Values work(n_perm ? n : 0);
        std::mt19937 engine(task.seed);
        double best = -1;
        double best_distance = std::numeric_limits<double>::infinity();
        if (return_nominal) result.candidates.reserve(result.n_cis);
        Index first_perm = 0;
        do {
            const Index batch = std::min(n_perm - first_perm, perm_batch);
            for (Index b = 0; b < batch; ++b) {
                if (stop.load(std::memory_order_relaxed)) return;
                double* target = shuffled.data() + b * n;
                if (fixed_perms == nullptr) {
                    std::iota(order.begin(), order.end(), 0);
                    std::shuffle(order.begin(), order.end(), engine);
                    for (Index i = 0; i < n; ++i) work[i] = y[order[i]];
                } else {
                    const int* fixed = fixed_perms + (first_perm + b) * n;
                    for (Index i = 0; i < n; ++i) work[i] = y[fixed[i] - 1];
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
                const Index col = columns[j];
                if (std::find(task.conditioning.begin(), task.conditioning.end(), col) !=
                    task.conditioning.end()) continue;
                Candidate candidate(static_cast<int>(col + 1));
                genotype.read(col, grows, g_contiguous, dosage);
                const double xx = impute(dosage) ? project(dosage, basis) : 0;
                if (xx > 0 && std::isfinite(xx)) {
                    const double scale = std::sqrt(xx);
                    if (first_perm == 0) {
                        ++result.n_tested;
                        const double xy = dot(observed.data(), dosage.data(), n);
                        const double normalized_slope = xy / xx;
                        candidate.cor = std::max(-1.0, std::min(1.0, xy / scale));
                        candidate.beta = normalized_slope * observed_scale;
                        double rss = 0;
                        for (Index i = 0; i < n; ++i) {
                            const double residual = observed[i] - normalized_slope * dosage[i];
                            rss += residual * residual;
                        }
                        candidate.se = std::sqrt(rss / df) * (observed_scale / scale);
                        candidate.t = candidate.se > 0 ? std::abs(candidate.beta) / candidate.se :
                            std::numeric_limits<double>::infinity();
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
                    for (Index b = 0; b < batch; ++b) {
                        if (stop.load(std::memory_order_relaxed)) return;
                        const double* perm = shuffled.data() + b * n;
                        const double absolute = std::min(1.0, std::abs(dot(perm, dosage.data(), n) / scale));
                        double& maximum = result.maxima[first_perm + b];
                        if (absolute > maximum) maximum = absolute;
                    }
                }
                if (return_nominal && first_perm == 0) result.candidates.push_back(candidate);
            }
            if (result.lead < 0) {
                result.maxima.clear();
                result.status = "no_valid_variant";
                return;
            }
            first_perm += batch;
        } while (first_perm < n_perm);
        result.status = "ok";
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
                                    [&](double maximum) { return maximum >= lead; });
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
    const auto basis = Values(basis_matrix.begin(), basis_matrix.end());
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
    for (Index i = 0; i < count; ++i) {
        Index begin = 0, end = 0;
        if (first[i] <= last[i]) {
            if (first[i] < 1 || static_cast<Index>(last[i]) > columns.size())
                Rcpp::stop("Cis window is out of bounds.");
            begin = first[i] - 1;
            end = last[i];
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

    const Index values_per_worker = 5 * sizeof(double) + sizeof(Index);
    if (n > std::numeric_limits<Index>::max() / values_per_worker)
        Rcpp::stop("Sample count exceeds the supported scratch size.");
    const Index per_column = n * sizeof(double);
    const Index sample_scratch = 3 * per_column + n * sizeof(Index);
    const Index bytes = static_cast<Index>(budget);
    const Index scan_scratch = sample_scratch + (n_perm ? 2 * per_column : 0);
    const Index perm_count = static_cast<Index>(n_perm);
    // Keep at most one result per worker. Reserve another vector of length
    // n_perm for the main thread's beta fit.
    if (count && (scan_scratch > bytes ||
                  perm_count > (bytes - scan_scratch) / (2 * sizeof(double))))
        Rcpp::stop("block_bytes is too small for one FBM scan worker and the permutation fit.");
    const Index fit_scratch = count ? perm_count * sizeof(double) : 0;
    const Index base_scratch = sample_scratch + (n_perm ? per_column + fit_scratch : 0);
    const Index minimum = scan_scratch + fit_scratch;
    const Index workers = count ? std::min({count, static_cast<Index>(threads),
                                           (bytes - fit_scratch) / minimum}) : 0;
    const Index perm_batch = n_perm && workers ? std::min(perm_count,
        ((bytes - fit_scratch) / workers - base_scratch) / per_column) : 0;
    const double df = n - rank - 1;
    const Scan scan{genotype, phenotype, grows, prows, columns, positions, basis, quantiles,
                    fixed_perms, perm_count, perm_batch, df,
                    Rcpp::as<bool>(return_nominal_), is_contiguous(grows), is_contiguous(prows)};

    struct Slot {
        Result result;
        Index index = 0;
        bool ready = false;
    };
    Rcpp::List output(count);
    std::vector<Slot> slots(workers);
    std::exception_ptr error;
    std::mutex mutex;
    std::condition_variable changed;
    std::atomic<Index> next(0);
    std::atomic<bool> stop(false);
    const auto worker = [&](Index slot_index) {
        Slot& slot = slots[slot_index];
        try {
            while (!stop.load()) {
                const Index i = next.fetch_add(1);
                if (i >= count) break;
                scan.run(tasks[i], slot.result, stop);
                std::unique_lock<std::mutex> lock(mutex);
                slot.index = i;
                slot.ready = true;
                changed.notify_all();
                changed.wait(lock, [&] { return !slot.ready || stop.load(); });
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
    try {
        for (Index slot = 0; slot < workers; ++slot) pool.emplace_back(worker, slot);
        for (Index i = 0; i < count;) {
            Rcpp::checkUserInterrupt();
            std::unique_lock<std::mutex> lock(mutex);
            if (error) std::rethrow_exception(error);
            const auto ready = std::find_if(slots.begin(), slots.end(),
                                            [](const Slot& slot) { return slot.ready; });
            if (ready == slots.end()) {
                changed.wait_for(lock, std::chrono::milliseconds(100));
                continue;
            }
            lock.unlock();
            output[ready->index] = to_r(ready->result, df);
            lock.lock();
            ready->result = Result{};
            ready->ready = false;
            changed.notify_all();
            ++i;
        }
    } catch (...) {
        {
            std::lock_guard<std::mutex> lock(mutex);
            stop.store(true);
            changed.notify_all();
        }
        for (auto& thread : pool) thread.join();
        throw;
    }
    for (auto& thread : pool) thread.join();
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
