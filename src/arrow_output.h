// SPDX-License-Identifier: GPL-3.0-only AND Apache-2.0
// bigQTL's Arrow buffer ownership, batching and export code is GPLv3.
// The ArrowSchema/ArrowArray ABI declarations below follow Apache Arrow's
// C Data Interface (Apache-2.0); their upstream notice is retained below.
// See COPYING and inst/COPYRIGHTS. No libarrow C++ implementation is vendored.
// bigQTL adaptations and additions: 2026-12-04.

#ifndef BIGQTL_ARROW_OUTPUT_H
#define BIGQTL_ARROW_OUTPUT_H

#include <Rcpp.h>
#include <R_ext/Memory.h>

#include <algorithm>
#include <array>
#include <cmath>
#include <cstdint>
#include <limits>
#include <memory>
#include <string>
#include <string_view>
#include <vector>

// Apache Arrow C Data Interface ABI:
// https://arrow.apache.org/docs/format/CDataInterface.html
// Declaration reference: Apache Arrow cpp/src/arrow/c/abi.h (version 25.0.1).
// Licensed to the Apache Software Foundation (ASF) under one
// or more contributor license agreements. See the NOTICE file
// distributed with this work for additional information
// regarding copyright ownership. The ASF licenses this file
// to you under the Apache License, Version 2.0 (the
// "License"); you may not use this file except in compliance
// with the License. You may obtain a copy of the License at
// http://www.apache.org/licenses/LICENSE-2.0
// Unless required by applicable law or agreed to in writing,
// software distributed under the License is distributed on an
// "AS IS" BASIS, WITHOUT WARRANTIES OR CONDITIONS OF ANY
// KIND, either express or implied. See the License for the
// specific language governing permissions and limitations
// under the License.
// The upstream NOTICE and Apache-2.0 text are shipped in inst/licenses/.
#ifndef ARROW_C_DATA_INTERFACE
#define ARROW_C_DATA_INTERFACE
#define ARROW_FLAG_NULLABLE 2

struct ArrowSchema {
    const char* format;
    const char* name;
    const char* metadata;
    int64_t flags;
    int64_t n_children;
    ArrowSchema** children;
    ArrowSchema* dictionary;
    void (*release)(ArrowSchema*);
    void* private_data;
};

struct ArrowArray {
    int64_t length;
    int64_t null_count;
    int64_t offset;
    int64_t n_buffers;
    int64_t n_children;
    const void** buffers;
    ArrowArray** children;
    ArrowArray* dictionary;
    void (*release)(ArrowArray*);
    void* private_data;
};
#endif

namespace bigqtl_arrow {

template <typename CData>
void destroy(CData* data) {
    if (data->release) data->release(data);
    delete data;
}

template <typename CData>
using Owned = std::unique_ptr<CData, decltype(&destroy<CData>)>;

template <typename CData>
struct Children {
    std::vector<Owned<CData>> owned;
    std::vector<CData*> pointers;

    void add(Owned<CData> child) {
        owned.push_back(std::move(child));
        pointers.push_back(owned.back().get());
    }
};

template <typename CData, typename Storage>
void release(CData* data) {
    delete static_cast<Storage*>(data->private_data);
    data->release = nullptr;
    data->private_data = nullptr;
}

inline Owned<ArrowSchema> schema(const char* format, const char* name) {
    return Owned<ArrowSchema>(
        new ArrowSchema{format, name, nullptr, ARROW_FLAG_NULLABLE, 0, nullptr,
                        nullptr, release<ArrowSchema, Children<ArrowSchema>>, nullptr},
        destroy<ArrowSchema>);
}

struct StringColumn {
    std::vector<int32_t> offsets{0};
    std::vector<char> values;
    std::vector<uint8_t> valid;
    int64_t missing = 0;
    std::array<const void*, 3> buffers{};

    bool fits(std::string_view value) const {
        return value.size() <= static_cast<size_t>(std::numeric_limits<int32_t>::max()) -
            values.size();
    }

    void append(std::string_view value, bool is_valid = true) {
        const auto row = length();
        if (!is_valid) {
            ++missing;
            if (valid.empty()) valid.resize(row / 8 + 1, 0xff);
        }
        if (!valid.empty()) {
            if (static_cast<size_t>(row / 8) == valid.size()) valid.push_back(0xff);
            if (!is_valid) valid[row / 8] &= ~(1U << (row % 8));
        }
        values.insert(values.end(), value.begin(), value.end());
        offsets.push_back(static_cast<int32_t>(values.size()));
    }

    void prepare() {
        buffers = {valid.empty() ? nullptr : valid.data(), offsets.data(), values.data()};
    }

    int64_t length() const { return offsets.size() - 1; }
    int64_t null_count() const { return missing; }
};

template <typename T>
struct FixedColumn {
    std::vector<T> values;
    std::vector<uint8_t> valid;
    std::array<const void*, 2> buffers{};
    int64_t missing = 0;

    void append(T value, bool is_valid = true) {
        const auto row = values.size();
        if (!is_valid) {
            ++missing;
            if (valid.empty()) valid.resize(row / 8 + 1, 0xff);
        }
        if (!valid.empty()) {
            if (row / 8 == valid.size()) valid.push_back(0xff);
            if (!is_valid) valid[row / 8] &= ~(1U << (row % 8));
        }
        values.push_back(value);
    }

    void prepare() {
        buffers = {valid.empty() ? nullptr : valid.data(), values.data()};
    }

    int64_t length() const { return values.size(); }
    int64_t null_count() const { return missing; }
};

template <typename Column>
Owned<ArrowArray> export_column(Column&& source) {
    auto column = std::make_unique<Column>(std::move(source));
    column->prepare();
    auto data = Owned<ArrowArray>(
        new ArrowArray{column->length(), column->null_count(), 0,
                       static_cast<int64_t>(column->buffers.size()), 0,
                       column->buffers.data(), nullptr, nullptr,
                       release<ArrowArray, Column>, column.get()},
        destroy<ArrowArray>);
    column.release();
    return data;
}

struct Context {
    std::string analysis = "nominal";
    int step = 0;
    int indep = NA_INTEGER;
    std::string conditioning_snps;
};

class Rows {
    static constexpr std::array<const char*, 3> string_names{"pheno", "chromosome", "snp"};
    static constexpr std::array<const char*, 8> double_names{
        "beta", "se", "t_stat", "pvalue", "cor", "p_perm", "p_beta", "p_emp2"
    };

    std::array<StringColumn, 3> strings;
    std::array<FixedColumn<double>, 8> doubles;
    FixedColumn<int32_t> steps, independent;
    StringColumn analyses, conditioning;

    struct StructArray : Children<ArrowArray> {
        const void* validity = nullptr;
    };

public:
    using Statistics = std::array<double, double_names.size()>;

    size_t size() const { return steps.values.size(); }

    bool fits(std::string_view pheno, std::string_view chromosome, std::string_view snp,
              const Context& context, bool conditional) const {
        return strings[0].fits(pheno) && strings[1].fits(chromosome) && strings[2].fits(snp) &&
            (!conditional || (analyses.fits(context.analysis) &&
                              conditioning.fits(context.conditioning_snps)));
    }

    void append(std::string_view pheno, std::string_view chromosome, std::string_view snp,
                const Context& context, const Statistics& stats, bool permutation,
                bool conditional) {
        strings[0].append(pheno);
        strings[1].append(chromosome);
        strings[2].append(snp);
        steps.append(context.step);
        if (conditional) {
            analyses.append(context.analysis);
            independent.append(context.indep, context.indep != NA_INTEGER);
            conditioning.append(context.conditioning_snps, !context.conditioning_snps.empty());
        }
        const size_t n_stats = permutation ? doubles.size() : 4;
        for (size_t j = 0; j < n_stats; ++j) doubles[j].append(stats[j], !std::isnan(stats[j]));
    }

    Rcpp::List export_batch(bool permutation, bool conditional) {
        auto children = std::make_unique<StructArray>();
        auto fields = std::make_unique<Children<ArrowSchema>>();
        const auto add = [&](auto& column, const char* type, const char* name) {
            fields->add(schema(type, name));
            children->add(export_column(std::move(column)));
        };
        const auto length = static_cast<int64_t>(size());
        for (size_t j = 0; j < strings.size(); ++j) add(strings[j], "u", string_names[j]);
        const size_t n_stats = permutation ? doubles.size() : 4;
        for (size_t j = 0; j < n_stats; ++j) {
            if (j == 4) add(steps, "i", "step");
            add(doubles[j], "g", double_names[j]);
        }
        if (!permutation) add(steps, "i", "step");
        if (conditional) {
            add(analyses, "u", "analysis");
            add(independent, "i", "indep");
            add(conditioning, "u", "conditioning_snps");
        }

        auto array = Owned<ArrowArray>(
            new ArrowArray{length, 0, 0, 1, static_cast<int64_t>(children->pointers.size()),
                           &children->validity, children->pointers.data(), nullptr,
                           release<ArrowArray, StructArray>, children.get()},
            destroy<ArrowArray>);
        children.release();
        auto root = schema("+s", "");
        root->flags = 0;
        root->n_children = fields->pointers.size();
        root->children = fields->pointers.data();
        root->private_data = fields.release();

        Rcpp::XPtr<ArrowArray, Rcpp::PreserveStorage, destroy<ArrowArray>> array_ptr(array.get());
        array.release();
        Rcpp::XPtr<ArrowSchema, Rcpp::PreserveStorage, destroy<ArrowSchema>> schema_ptr(root.get());
        root.release();
        return Rcpp::List::create(Rcpp::_["array"] = array_ptr, Rcpp::_["schema"] = schema_ptr);
    }
};

class Output {
    const Rcpp::CharacterVector phenotypes;
    const Rcpp::CharacterVector chromosomes;
    const Rcpp::CharacterVector snps;
    Context context;
    const int max_rows;
    const bool permutation;
    const bool conditional;
    const Rcpp::RObject sink;
    std::vector<Rcpp::List> batches;
    Rows rows;

    void flush() {
        if (!rows.size()) return;
        auto batch = rows.export_batch(permutation, conditional);
        batch.push_back(context.analysis, "analysis");
        batch.push_back(context.step, "step");
        batch.push_back(context.indep, "indep");
        rows = Rows{};
        if (sink.isNULL()) {
            batches.push_back(batch);
        } else {
            const Rcpp::Function write(sink);
            write(batch);
        }
    }

    struct StringAccess {
        const void* watermark = vmaxget();
        ~StringAccess() { vmaxset(watermark); }

        static std::string_view utf8(SEXP value) {
            if (value == NA_STRING || Rf_getCharCE(value) == CE_BYTES) {
                Rcpp::stop("Arrow output identifiers must be valid UTF-8 strings.");
            }
            return Rf_translateCharUTF8(value);
        }
    };

public:
    Output(const Rcpp::List& options, size_t phenotypes_count, size_t snp_count,
           bool permutation, bool conditional)
        : phenotypes(options["phenotype_ids"]), chromosomes(options["chromosomes"]),
          snps(options["snp_ids"]),
          context{"nominal", Rcpp::as<int>(options["step"]), NA_INTEGER, {}},
          max_rows(Rcpp::as<int>(options["max_rows"])), permutation(permutation),
          conditional(conditional),
          sink(options["sink"]) {
        if (static_cast<size_t>(phenotypes.size()) != phenotypes_count ||
            static_cast<size_t>(chromosomes.size()) != phenotypes_count ||
            static_cast<size_t>(snps.size()) != snp_count || context.step < 0 || max_rows < 1 ||
            (!sink.isNULL() && !Rf_isFunction(sink))) {
            Rcpp::stop("Invalid Arrow output metadata.");
        }
    }

    const Context& current_context() const { return context; }

    void set_context(Context next) {
        if (context.step != next.step || context.analysis != next.analysis ||
            context.indep != next.indep || context.conditioning_snps != next.conditioning_snps) {
            flush();
            context = std::move(next);
        }
    }

    std::string conditioning_label(const std::vector<size_t>& indices) const {
        const StringAccess access;
        std::string label;
        for (const size_t index : indices) {
            if (!label.empty()) label += ';';
            label += access.utf8(STRING_ELT(snps, index));
        }
        return label;
    }

    std::string phenotype_label(size_t index) const {
        const StringAccess access;
        return std::string(access.utf8(STRING_ELT(phenotypes, index)));
    }

    void append(size_t phenotype, int snp, const Rows::Statistics& stats) {
        // Test the string offset limit before appending to any column.
        for (;;) {
            {
                const StringAccess access;
                const Rcpp::Shield<SEXP> pheno_id(STRING_ELT(phenotypes, phenotype));
                const Rcpp::Shield<SEXP> chromosome(STRING_ELT(chromosomes, phenotype));
                const Rcpp::Shield<SEXP> snp_id(STRING_ELT(snps, snp - 1));
                const auto pheno = access.utf8(pheno_id);
                const auto chr = access.utf8(chromosome);
                const auto variant = access.utf8(snp_id);
                if (rows.fits(pheno, chr, variant, context, conditional)) {
                    rows.append(pheno, chr, variant, context, stats, permutation, conditional);
                    break;
                }
            }
            if (!rows.size()) Rcpp::stop("An identifier exceeds Arrow's UTF-8 string limit.");
            flush();
        }
        if (rows.size() == static_cast<size_t>(max_rows)) flush();
    }

    Rcpp::List finish(const Rcpp::List& leads) {
        flush();
        Rcpp::List exports(batches.size());
        std::copy(batches.begin(), batches.end(), exports.begin());
        return Rcpp::List::create(Rcpp::_["leads"] = leads, Rcpp::_["batches"] = exports);
    }
};

} // namespace bigqtl_arrow

#endif
