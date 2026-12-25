#include <cstdint>
#include <cstring>
#include <cstdlib>
#include <cstdio>
#include <dlfcn.h>
#include <limits>
#include <vector>

using HotRowProfile = int (*)(const std::int64_t*, const std::int64_t*,
                              const std::int64_t*, const std::int64_t*,
                              const std::int64_t*, const std::int64_t*,
                              const std::int64_t*, const std::int64_t*,
                              const std::uint64_t*, const double*);
using VecProd = void (*)(const std::int64_t*, const std::int64_t*,
                         const std::int64_t*, const std::int64_t*,
                         const std::int64_t*, const std::int64_t*,
                         const double*, const double*, double*,
                         const std::int64_t*);

void warm_team(VecProd vecprod,
               const std::int64_t threads,
               const std::int64_t group_size) {
    const std::int64_t dim = 4;
    const std::int64_t sym_q = 0;
    const std::int64_t nel = 4;
    const std::vector<std::int64_t> colptr{1, 2, 3, 4, 5};
    const std::vector<std::int64_t> rowid{1, 1, 1, 1};
    const std::vector<double> values{1.0, 2.0, 3.0, 4.0};
    const std::vector<double> input{1.0, 1.0, 1.0, 1.0};
    std::vector<double> output(4);
    char group_text[32];
    std::snprintf(group_text, sizeof(group_text), "%lld",
                  static_cast<long long>(group_size));
    setenv("FUZZIFIED_VEC_KERNEL", "grouped-reuse", 1);
    setenv("FUZZIFIED_VEC_GROUP_SIZE", group_text, 1);
    vecprod(&dim, &dim, &sym_q, &nel, colptr.data(), rowid.data(),
            values.data(), input.data(), output.data(), &threads);
}

int main(int argc, char** argv) {
    if (argc < 2 || argc > 3) {
        std::fprintf(stderr,
                     "usage: %s LIBRARY [--team-mismatch|--huge-group|--single-thread-valgrind]\n",
                     argv[0]);
        return 2;
    }
    // The shim owns OpenMP worker/runtime state after warm_team().  Production
    // keeps it loaded for the Julia process lifetime, so prevent an explicit
    // dlclose below from unloading code while that runtime still references it.
    void* handle = dlopen(argv[1], RTLD_NOW | RTLD_LOCAL | RTLD_NODELETE);
    if (handle == nullptr) {
        std::fprintf(stderr, "dlopen failed: %s\n", dlerror());
        return 2;
    }
    auto profile = reinterpret_cast<HotRowProfile>(
        dlsym(handle, "fuzzified_vecprod_profile_hot_rows"));
    auto vecprod = reinterpret_cast<VecProd>(
        dlsym(handle, "__diag_re_MOD_vec_prod_re"));
    if (profile == nullptr || vecprod == nullptr) {
        std::fprintf(stderr, "dlsym failed: %s\n", dlerror());
        dlclose(handle);
        return 2;
    }

    const char* mode = argc == 3 ? argv[2] : "normal";
    if (std::strcmp(mode, "normal") != 0 &&
        std::strcmp(mode, "--team-mismatch") != 0 &&
        std::strcmp(mode, "--huge-group") != 0 &&
        std::strcmp(mode, "--single-thread-valgrind") != 0) {
        std::fprintf(stderr, "invalid mode: %s\n", mode);
        dlclose(handle);
        return 2;
    }

    const std::int64_t dim = 4;
    const std::int64_t sym_q = 0;
    const std::int64_t nel = 8;
    const std::int64_t threads = 4;
    const std::int64_t group_size = 2;
    const std::vector<std::int64_t> colptr{1, 3, 5, 7, 9};
    const std::vector<std::int64_t> rowid(8, 1);
    const double threshold = 0.6;
    const std::uint64_t one_row_cap = 48;
    const std::uint64_t map_only_cap = 16;
    if (std::strcmp(mode, "--single-thread-valgrind") == 0) {
        const std::int64_t one_thread = 1;
        const std::int64_t one_group = 1;
        warm_team(vecprod, one_thread, one_group);
        const int smoke = profile(
            &dim, &dim, &sym_q, &nel, colptr.data(), rowid.data(),
            &one_thread, &one_group, &one_row_cap, &threshold);
        std::printf("hot_row_profile_single_thread_valgrind result=%d\n",
                    smoke);
        dlclose(handle);
        return smoke == 0 ? 0 : 1;
    }
    if (std::strcmp(mode, "--team-mismatch") == 0) {
        warm_team(vecprod, threads, group_size);
        const int mismatch = profile(
            &dim, &dim, &sym_q, &nel, colptr.data(), rowid.data(), &threads,
            &group_size, &one_row_cap, &threshold);
        std::printf("hot_row_profile_team_mismatch result=%d\n", mismatch);
        dlclose(handle);
        return mismatch == 0 ? 0 : 1;
    }
    if (std::strcmp(mode, "--huge-group") == 0) {
        warm_team(vecprod, threads, group_size);
        const std::int64_t huge_group =
            static_cast<std::int64_t>(std::numeric_limits<int>::max()) + 1;
        profile(&dim, &dim, &sym_q, &nel, colptr.data(), rowid.data(),
                &threads, &huge_group, &one_row_cap, &threshold);
        dlclose(handle);
        return 1;
    }
    warm_team(vecprod, threads, group_size);
    const int aligned_accepted = profile(
        &dim, &dim, &sym_q, &nel, colptr.data(), rowid.data(), &threads,
        &group_size, &one_row_cap, &threshold);
    const int no_capacity_rejected = profile(
        &dim, &dim, &sym_q, &nel, colptr.data(), rowid.data(), &threads,
        &group_size, &map_only_cap, &threshold);

    const std::int64_t long_dim_d = 3;
    const std::vector<std::int64_t> long_colptr{1, 6, 8, 9};
    const std::vector<std::int64_t> long_rowid{1, 1, 1, 1, 1, 2, 2, 3};
    const int long_column_rejected = profile(
        &long_dim_d, &dim, &sym_q, &nel, long_colptr.data(),
        long_rowid.data(), &threads, &group_size, &one_row_cap, &threshold);

    const std::int64_t four_nel = 4;
    const std::vector<std::int64_t> one_per_col{1, 2, 3, 4, 5};
    const std::vector<std::int64_t> cross_group_rowid{1, 2, 1, 3};
    const int cross_group_rejected = profile(
        &dim, &dim, &sym_q, &four_nel, one_per_col.data(),
        cross_group_rowid.data(), &threads, &group_size, &one_row_cap,
        &threshold);

    const std::int64_t oversized_group = 8;
    const int group_gt_threads_accepted = profile(
        &dim, &dim, &sym_q, &nel, colptr.data(), rowid.data(), &threads,
        &oversized_group, &one_row_cap, &threshold);

    const std::int64_t bit64_dim_d = 64;
    const std::int64_t bit64_dim_f = 1;
    const std::int64_t bit64_nel = 64;
    const std::int64_t bit64_threads = 64;
    const std::int64_t bit64_group_size = 64;
    std::vector<std::int64_t> bit64_colptr(65);
    for (std::int64_t col = 0; col <= bit64_dim_d; ++col) {
        bit64_colptr[static_cast<std::size_t>(col)] = col + 1;
    }
    const std::vector<std::int64_t> bit64_rowid(64, 1);
    const std::uint64_t bit64_cap = 516;
    warm_team(vecprod, bit64_threads, bit64_group_size);
    const int bit64_accepted = profile(
        &bit64_dim_d, &bit64_dim_f, &sym_q, &bit64_nel,
        bit64_colptr.data(), bit64_rowid.data(), &bit64_threads,
        &bit64_group_size, &bit64_cap, &threshold);
    const std::int64_t partial_bit63_group_size = 10;
    const int partial_bit63_accepted = profile(
        &bit64_dim_d, &bit64_dim_f, &sym_q, &bit64_nel,
        bit64_colptr.data(), bit64_rowid.data(), &bit64_threads,
        &partial_bit63_group_size, &bit64_cap, &threshold);

    const std::int64_t symmetric = 1;
    warm_team(vecprod, threads, group_size);
    const std::vector<std::int64_t> diagonal_rowid{1, 2, 3, 4};
    const int diagonal_rejected = profile(
        &dim, &dim, &symmetric, &four_nel, one_per_col.data(),
        diagonal_rowid.data(), &threads, &group_size, &one_row_cap,
        &threshold);

    const std::int64_t zero_nel = 0;
    const std::vector<std::int64_t> empty_colptr{1, 1, 1, 1, 1};
    const int empty = profile(
        &dim, &dim, &sym_q, &zero_nel, empty_colptr.data(), nullptr, &threads,
        &group_size, &one_row_cap, &threshold);
    std::printf(
        "hot_row_profile_only aligned=%d no_capacity=%d long_column=%d "
        "cross_group=%d group_gt_threads=%d bit64=%d partial_bit63=%d "
        "diagonal=%d empty=%d\n",
        aligned_accepted, no_capacity_rejected, long_column_rejected,
        cross_group_rejected, group_gt_threads_accepted, bit64_accepted,
        partial_bit63_accepted, diagonal_rejected, empty);
    dlclose(handle);
    return aligned_accepted == 1 && no_capacity_rejected == 0 &&
            long_column_rejected == 0 && cross_group_rejected == 0 &&
            group_gt_threads_accepted == 1 && bit64_accepted == 1 &&
            partial_bit63_accepted == 1 && diagonal_rejected == 0 && empty == 0
        ? 0
        : 1;
}
