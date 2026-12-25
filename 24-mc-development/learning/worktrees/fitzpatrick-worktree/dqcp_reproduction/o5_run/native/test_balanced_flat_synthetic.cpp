#include <algorithm>
#include <cmath>
#include <complex>
#include <cstdint>
#include <cstdio>
#include <cstdlib>
#include <cstring>
#include <dlfcn.h>
#include <limits>
#include <omp.h>
#include <signal.h>
#include <sys/resource.h>
#include <sys/wait.h>
#include <unistd.h>
#include <vector>

namespace {

using VecProd = void (*)(const std::int64_t*, const std::int64_t*,
                         const std::int64_t*, const std::int64_t*,
                         const std::int64_t*, const std::int64_t*,
                         const double*, const double*, double*,
                         const std::int64_t*);
using FallbackCount = std::uint64_t (*)();
using HotRowProfile = int (*)(const std::int64_t*, const std::int64_t*,
                              const std::int64_t*, const std::int64_t*,
                              const std::int64_t*, const std::int64_t*,
                              const std::int64_t*, const std::int64_t*,
                              const std::uint64_t*, const double*);

static_assert(std::numeric_limits<long double>::digits >
              std::numeric_limits<double>::digits,
              "synthetic accuracy gate needs an extended-precision reference");

std::vector<long double> reference(const std::int64_t dim_d,
                                   const std::int64_t dim_f,
                                   const std::int64_t sym_q,
                                   const std::vector<std::int64_t>& colptr,
                                   const std::vector<std::int64_t>& rowid,
                                   const std::vector<double>& elval,
                                   const std::vector<double>& input) {
    std::vector<long double> output(static_cast<std::size_t>(dim_f), 0.0L);
    for (std::int64_t col = 0; col < dim_d; ++col) {
        for (std::int64_t jj = colptr[col] - 1;
            jj < colptr[col + 1] - 1; ++jj) {
            const std::int64_t row = rowid[jj] - 1;
            const auto value = static_cast<long double>(elval[jj]);
            output[row] += value * static_cast<long double>(input[col]);
            if (sym_q != 0 && col != row) {
                output[col] += value * static_cast<long double>(input[row]);
            }
        }
    }
    return output;
}

void run_case(VecProd vecprod,
              const char* label,
              const char* kernel,
              const bool require_deterministic,
              const std::int64_t dim_d,
              const std::int64_t dim_f,
              const std::int64_t sym_q,
              const std::vector<std::int64_t>& colptr,
              const std::vector<std::int64_t>& rowid,
              const std::vector<double>& elval,
              const std::vector<double>& input,
              const std::int64_t threads) {
    const std::int64_t nel = static_cast<std::int64_t>(rowid.size());
    const auto expected =
        reference(dim_d, dim_f, sym_q, colptr, rowid, elval, input);
    std::vector<double> output(static_cast<std::size_t>(dim_f));
    std::vector<double> repeated(static_cast<std::size_t>(dim_f));
    setenv("FUZZIFIED_VEC_KERNEL", kernel, 1);
    setenv("FUZZIFIED_VEC_GROUP_SIZE", "2", 1);
    vecprod(&dim_d, &dim_f, &sym_q, &nel, colptr.data(), rowid.data(),
            elval.data(), input.data(), output.data(), &threads);
    vecprod(&dim_d, &dim_f, &sym_q, &nel, colptr.data(), rowid.data(),
            elval.data(), input.data(), repeated.data(), &threads);

    long double error2 = 0.0L;
    long double scale2 = 0.0L;
    for (std::int64_t row = 0; row < dim_f; ++row) {
        const long double delta =
            static_cast<long double>(output[row]) - expected[row];
        error2 += delta * delta;
        scale2 += expected[row] * expected[row];
    }
    const long double relative_error =
        std::sqrt(error2) / std::max(std::sqrt(scale2), 1.0e-300L);
    const bool deterministic =
        std::memcmp(output.data(), repeated.data(),
                    output.size() * sizeof(double)) == 0;
    std::printf("synthetic_case label=%s threads=%lld nel=%lld relative_l2=%.17g deterministic=%s\n",
                label, static_cast<long long>(threads),
                static_cast<long long>(nel), static_cast<double>(relative_error),
                deterministic ? "true" : "false");
    if (!(relative_error <= 1.0e-13L) ||
        (require_deterministic && !deterministic)) {
        std::exit(1);
    }
}

void run_concurrent_fallback_case(VecProd vecprod,
                                  FallbackCount fallback_count) {
    constexpr std::int64_t dim = 1024;
    constexpr std::int64_t entries_per_column = 1024;
    const std::int64_t nel = dim * entries_per_column;
    const std::int64_t sym_q = 0;
    const std::int64_t threads = 1;
    std::vector<std::int64_t> colptr(static_cast<std::size_t>(dim + 1));
    std::vector<std::int64_t> rowid(static_cast<std::size_t>(nel));
    std::vector<double> elval(static_cast<std::size_t>(nel));
    std::vector<double> input(static_cast<std::size_t>(dim));
    for (std::int64_t col = 0; col <= dim; ++col) {
        colptr[static_cast<std::size_t>(col)] =
            1 + col * entries_per_column;
    }
    for (std::int64_t col = 0; col < dim; ++col) {
        input[static_cast<std::size_t>(col)] =
            static_cast<double>((col % 19) - 9) / 17.0;
        for (std::int64_t item = 0; item < entries_per_column; ++item) {
            const auto jj = col * entries_per_column + item;
            rowid[static_cast<std::size_t>(jj)] =
                1 + (37 * item + 13 * col) % dim;
            elval[static_cast<std::size_t>(jj)] =
                static_cast<double>((jj % 23) - 11) / 29.0;
        }
    }
    const auto expected =
        reference(dim, dim, sym_q, colptr, rowid, elval, input);
    std::vector<std::vector<double>> output(
        2, std::vector<double>(static_cast<std::size_t>(dim)));
    setenv("FUZZIFIED_VEC_KERNEL", "grouped-reuse", 1);
    setenv("FUZZIFIED_VEC_GROUP_SIZE", "1", 1);

    const auto before = fallback_count();
    std::uint64_t after = before;
    for (int attempt = 0; attempt < 8 && after == before; ++attempt) {
#pragma omp parallel num_threads(2)
        {
            const int tid = omp_get_thread_num();
#pragma omp barrier
            vecprod(&dim, &dim, &sym_q, &nel, colptr.data(), rowid.data(),
                    elval.data(), input.data(), output[tid].data(), &threads);
        }
        after = fallback_count();
    }

    long double worst_relative_error = 0.0L;
    for (const auto& result : output) {
        long double error2 = 0.0L;
        long double scale2 = 0.0L;
        for (std::int64_t row = 0; row < dim; ++row) {
            const long double delta =
                static_cast<long double>(result[static_cast<std::size_t>(row)]) -
                expected[static_cast<std::size_t>(row)];
            error2 += delta * delta;
            scale2 += expected[static_cast<std::size_t>(row)] *
                      expected[static_cast<std::size_t>(row)];
        }
        worst_relative_error = std::max(
            worst_relative_error,
            std::sqrt(error2) / std::max(std::sqrt(scale2), 1.0e-300L));
    }
    std::printf("synthetic_case label=grouped-reuse-concurrent-fallback relative_l2=%.17g fallback_delta=%llu\n",
                static_cast<double>(worst_relative_error),
                static_cast<unsigned long long>(after - before));
    if (after == before || !(worst_relative_error <= 1.0e-13L)) {
        std::exit(1);
    }
}

void run_hot_row_profile_case(VecProd vecprod, HotRowProfile profile) {
    const std::int64_t dim = 4;
    const std::int64_t sym_q = 0;
    const std::int64_t nel = 8;
    const std::int64_t threads = 4;
    const std::int64_t group_size = 2;
    const std::vector<std::int64_t> colptr{1, 3, 5, 7, 9};
    const std::vector<std::int64_t> rowid(8, 1);
    const std::vector<double> elval(8, 1.0);
    const std::vector<double> input(4, 1.0);
    std::vector<double> output(4);
    const double threshold = 0.6;
    const std::uint64_t one_row_cap = 48;
    const std::uint64_t map_only_cap = 16;
    setenv("FUZZIFIED_VEC_KERNEL", "grouped-reuse", 1);
    setenv("FUZZIFIED_VEC_GROUP_SIZE", "2", 1);
    vecprod(&dim, &dim, &sym_q, &nel, colptr.data(), rowid.data(),
            elval.data(), input.data(), output.data(), &threads);
    const int accepted = profile(
        &dim, &dim, &sym_q, &nel, colptr.data(), rowid.data(), &threads,
        &group_size, &one_row_cap, &threshold);
    const int rejected = profile(
        &dim, &dim, &sym_q, &nel, colptr.data(), rowid.data(), &threads,
        &group_size, &map_only_cap, &threshold);
    std::printf("synthetic_hot_row_profile accepted=%d rejected=%d\n",
                accepted, rejected);
    if (accepted != 1 || rejected != 0) {
        std::exit(1);
    }
}

void run_generated_sparse_cases(VecProd vecprod) {
    constexpr std::int64_t dim = 37;
    std::vector<std::int64_t> colptr{1};
    std::vector<std::int64_t> rowid;
    std::vector<double> elval;
    std::vector<double> input(static_cast<std::size_t>(dim));
    for (std::int64_t col = 0; col < dim; ++col) {
        input[static_cast<std::size_t>(col)] =
            static_cast<double>((11 * col + 3) % 31 - 15) / 13.0;
        const std::int64_t count = col % 11 == 0 ? 0 : (7 * col + 5) % 13;
        for (std::int64_t item = 0; item < count; ++item) {
            std::int64_t row = (17 * item + 19 * col + 7) % dim;
            if (item == 0 && col % 3 == 0) {
                row = col;
            } else if (item == 1 && col % 6 == 0) {
                row = col;  // Duplicate a stored diagonal deliberately.
            }
            rowid.push_back(row + 1);
            const auto serial = static_cast<std::int64_t>(elval.size());
            elval.push_back(
                static_cast<double>((serial * 29 + col * 5) % 47 - 23) /
                41.0);
        }
        colptr.push_back(static_cast<std::int64_t>(rowid.size()) + 1);
    }
    for (const std::int64_t threads : {1, 2, 3, 4, 8, 16}) {
        run_case(vecprod, "grouped-reuse-generated-unsorted",
                 "grouped-reuse", false, dim, dim, 1,
                 colptr, rowid, elval, input, threads);
    }
}

void expect_invalid_csc_abort(
    VecProd vecprod,
    const char* label,
    const std::int64_t dim_d,
    const std::int64_t dim_f,
    const std::int64_t sym_q,
    const std::int64_t nel,
    const std::vector<std::int64_t>& colptr,
    const std::vector<std::int64_t>& rowid,
    const std::vector<double>& elval,
    const std::vector<double>& input) {
    const pid_t child = fork();
    if (child < 0) {
        std::perror("fork");
        std::exit(2);
    }
    if (child == 0) {
        const struct rlimit no_core = {0, 0};
        if (setrlimit(RLIMIT_CORE, &no_core) != 0) {
            _exit(2);
        }
        setenv("FUZZIFIED_VEC_KERNEL", "grouped-reuse", 1);
        setenv("FUZZIFIED_VEC_GROUP_SIZE", "2", 1);
        setenv("FUZZIFIED_VEC_VALIDATE_CSC", "1", 1);
        const std::int64_t threads = 1;
        std::vector<double> output(static_cast<std::size_t>(dim_f));
        vecprod(&dim_d, &dim_f, &sym_q, &nel, colptr.data(), rowid.data(),
                elval.data(), input.data(), output.data(), &threads);
        _exit(0);
    }
    int status = 0;
    if (waitpid(child, &status, 0) != child) {
        std::perror("waitpid");
        std::exit(2);
    }
    const bool rejected = WIFSIGNALED(status) && WTERMSIG(status) == SIGABRT;
    std::printf("synthetic_case label=%s rejected=%s\n",
                label, rejected ? "true" : "false");
    if (!rejected) {
        std::exit(1);
    }
}

}  // namespace

int main(int argc, char** argv) {
    if (argc != 2) {
        std::fprintf(stderr, "usage: %s LIBRARY\n", argv[0]);
        return 2;
    }
    void* handle = dlopen(argv[1], RTLD_NOW | RTLD_LOCAL);
    if (handle == nullptr) {
        std::fprintf(stderr, "dlopen failed: %s\n", dlerror());
        return 2;
    }
    auto vecprod = reinterpret_cast<VecProd>(
        dlsym(handle, "__diag_re_MOD_vec_prod_re"));
    if (vecprod == nullptr) {
        std::fprintf(stderr, "dlsym failed: %s\n", dlerror());
        return 2;
    }
    auto fallback_count = reinterpret_cast<FallbackCount>(
        dlsym(handle, "fuzzified_vecprod_grouped_reuse_fallback_count"));
    if (fallback_count == nullptr) {
        std::fprintf(stderr, "fallback counter dlsym failed: %s\n", dlerror());
        return 2;
    }
    auto hot_row_profile = reinterpret_cast<HotRowProfile>(
        dlsym(handle, "fuzzified_vecprod_profile_hot_rows"));
    if (hot_row_profile == nullptr) {
        std::fprintf(stderr, "hot-row profiler dlsym failed: %s\n", dlerror());
        return 2;
    }
    run_hot_row_profile_case(vecprod, hot_row_profile);

    expect_invalid_csc_abort(
        vecprod, "grouped-reuse-reject-nonmonotone-csc",
        2, 2, 0, 1, {1, 3, 2}, {1}, {0.5}, {0.25, -0.75});
    expect_invalid_csc_abort(
        vecprod, "grouped-reuse-reject-out-of-range-row",
        2, 2, 0, 1, {1, 2, 2}, {3}, {0.5}, {0.25, -0.75});
    expect_invalid_csc_abort(
        vecprod, "grouped-reuse-reject-rectangular-symmetric",
        2, 3, 1, 0, {1, 1, 1}, {}, {}, {0.25, -0.75});

    // Empty columns 0 and 3; column 2 has nine entries and crosses the
    // exact four-thread partition boundaries.
    const std::vector<std::int64_t> colptr{1, 1, 2, 11, 11, 13};
    const std::vector<std::int64_t> rowid{
        2, 1, 2, 3, 4, 5, 1, 3, 5, 2, 1, 5};
    const std::vector<double> elval{
        0.5, 1.0, -0.25, 0.75, 1.25, -1.5,
        0.125, 0.625, -0.875, 1.75, 0.375, -0.5};
    const std::vector<double> input{0.2, -0.4, 0.7, 1.1, -0.3};
    run_case(vecprod, "balanced-flat-rectangular-empty-long",
             "balanced-flat", true, 5, 6, 0,
             colptr, rowid, elval, input, 4);
    run_case(vecprod, "balanced-flat-symmetric-empty-long",
             "balanced-flat", true, 5, 5, 1,
             colptr, rowid, elval, input, 4);
    run_case(vecprod, "balanced-flat-threads-gt-nel",
             "balanced-flat", true, 5, 5, 1,
             colptr, rowid, elval, input, 16);
    run_case(vecprod, "grouped-atomic-rectangular-empty-long",
             "grouped-atomic", false, 5, 6, 0,
             colptr, rowid, elval, input, 4);
    run_case(vecprod, "grouped-atomic-symmetric-empty-long",
             "grouped-atomic", false, 5, 5, 1,
             colptr, rowid, elval, input, 4);
    run_case(vecprod, "grouped-atomic-threads-gt-nel",
             "grouped-atomic", false, 5, 5, 1,
             colptr, rowid, elval, input, 16);

    setenv("FUZZIFIED_VEC_VALIDATE_CSC", "1", 1);
    for (const std::int64_t threads : {1, 2, 4, 16}) {
        run_case(vecprod, "grouped-reuse-rectangular-empty-long",
                 "grouped-reuse", false, 5, 6, 0,
                 colptr, rowid, elval, input, threads);
        run_case(vecprod, "grouped-reuse-symmetric-empty-long",
                 "grouped-reuse", false, 5, 5, 1,
                 colptr, rowid, elval, input, threads);
    }

    // Diagonal-only CSC with duplicate stored diagonals.  Each stored value
    // must contribute once after the diagonal atomic-elision pivot.
    const std::vector<std::int64_t> diagonal_colptr{1, 3, 4, 6};
    const std::vector<std::int64_t> diagonal_rowid{1, 1, 2, 3, 3};
    const std::vector<double> diagonal_elval{0.5, -0.125, 1.25, -0.75, 0.2};
    const std::vector<double> diagonal_input{0.4, -1.2, 0.7};
    for (const std::int64_t threads : {1, 2, 4, 16}) {
        run_case(vecprod, "grouped-reuse-duplicate-diagonal",
                 "grouped-reuse", false, 3, 3, 1,
                 diagonal_colptr, diagonal_rowid, diagonal_elval,
                 diagonal_input, threads);
    }
    run_case(vecprod, "grouped-reuse-zero-nnz-trailing-empty",
             "grouped-reuse", false, 4, 4, 1,
             {1, 1, 1, 1, 1}, {}, {}, {0.1, -0.2, 0.3, -0.4}, 16);
    run_generated_sparse_cases(vecprod);
    run_concurrent_fallback_case(vecprod, fallback_count);
    dlclose(handle);
    void* still_loaded = dlopen(argv[1], RTLD_NOW | RTLD_NOLOAD);
    if (still_loaded != nullptr) {
        dlclose(still_loaded);
        std::fprintf(stderr, "synthetic library remained loaded after dlclose\n");
        return 1;
    }

    // Re-open after workspace destruction to exercise a complete
    // load-call-unload cycle rather than relying only on process teardown.
    handle = dlopen(argv[1], RTLD_NOW | RTLD_LOCAL);
    if (handle == nullptr) {
        std::fprintf(stderr, "second dlopen failed: %s\n", dlerror());
        return 2;
    }
    vecprod = reinterpret_cast<VecProd>(
        dlsym(handle, "__diag_re_MOD_vec_prod_re"));
    if (vecprod == nullptr) {
        std::fprintf(stderr, "second dlsym failed: %s\n", dlerror());
        return 2;
    }
    fallback_count = reinterpret_cast<FallbackCount>(
        dlsym(handle, "fuzzified_vecprod_grouped_reuse_fallback_count"));
    if (fallback_count == nullptr || fallback_count() != 0) {
        std::fprintf(stderr, "fallback counter did not reset after reload\n");
        return 1;
    }
    run_case(vecprod, "grouped-reuse-after-reload",
             "grouped-reuse", false, 3, 3, 1,
             diagonal_colptr, diagonal_rowid, diagonal_elval,
             diagonal_input, 2);
    dlclose(handle);
    return 0;
}
