#include <algorithm>
#include <atomic>
#include <cmath>
#include <complex>
#include <cstdint>
#include <cstdio>
#include <cstdlib>
#include <cstring>
#include <limits>
#include <new>
#include <omp.h>
#include <stdexcept>
#include <string>
#include <vector>

namespace {

std::atomic<std::uint64_t> grouped_reuse_fallbacks{0};
std::atomic<int> grouped_reuse_last_team_size{0};

std::int64_t lower_bound_colptr(const std::int64_t* colptr,
                                std::int64_t count,
                                std::int64_t target) {
    const auto* first = colptr;
    const auto* last = colptr + count;
    return static_cast<std::int64_t>(std::lower_bound(first, last, target) - first);
}

std::int64_t upper_bound_colptr(const std::int64_t* colptr,
                                std::int64_t count,
                                std::int64_t target) {
    const auto* first = colptr;
    const auto* last = colptr + count;
    return static_cast<std::int64_t>(std::upper_bound(first, last, target) - first);
}

std::int64_t partition_point(const std::int64_t total,
                             const int part,
                             const int parts) {
    return static_cast<std::int64_t>(
        (static_cast<__int128>(total) * part) / parts);
}

[[noreturn]] void allocation_failure(std::uint64_t bytes) {
    std::fprintf(stderr,
                 "fuzzified_vecprod_balanced: unable to allocate %llu bytes\n",
                 static_cast<unsigned long long>(bytes));
    std::fflush(stderr);
    std::abort();
}

[[noreturn]] void invalid_input(const char* detail) {
    std::fprintf(stderr,
                 "fuzzified_vecprod_balanced: invalid input: %s\n",
                 detail);
    std::fflush(stderr);
    std::abort();
}

std::uint64_t checked_dense_entries(const std::int64_t length,
                                    const int copies) {
    if (length < 0 || copies < 1) {
        invalid_input("dense workspace dimensions must be positive");
    }
    const auto unsigned_length = static_cast<std::uint64_t>(length);
    const auto unsigned_copies = static_cast<std::uint64_t>(copies);
    if (unsigned_length >
        std::numeric_limits<std::uint64_t>::max() / unsigned_copies) {
        allocation_failure(std::numeric_limits<std::uint64_t>::max());
    }
    return unsigned_length * unsigned_copies;
}

std::size_t checked_dense_bytes(const std::uint64_t entries) {
    if (entries >
        static_cast<std::uint64_t>(
            std::numeric_limits<std::size_t>::max() / sizeof(double))) {
        allocation_failure(std::numeric_limits<std::uint64_t>::max());
    }
    return static_cast<std::size_t>(entries) * sizeof(double);
}

struct HotRowScore {
    std::uint64_t score;
    std::int64_t row;
};

std::string uint128_decimal(unsigned __int128 value) {
    if (value == 0) {
        return "0";
    }
    std::string digits;
    while (value != 0) {
        digits.push_back(static_cast<char>('0' + value % 10));
        value /= 10;
    }
    std::reverse(digits.begin(), digits.end());
    return digits;
}

void validate_grouped_reuse_csc(const std::int64_t dim_d,
                                const std::int64_t dim_f,
                                const std::int64_t sym_q,
                                const std::int64_t nel,
                                const std::int64_t* colptr,
                                const std::int64_t* rowid) {
    if (dim_d < 0 || dim_d == std::numeric_limits<std::int64_t>::max() ||
        dim_f <= 0 || nel < 0 ||
        nel == std::numeric_limits<std::int64_t>::max()) {
        invalid_input("negative dimension/nnz or empty output");
    }
    if (sym_q != 0 && dim_d != dim_f) {
        invalid_input("symmetric products require dim_d == dim_f");
    }
    if (colptr[0] != 1 || colptr[dim_d] != nel + 1) {
        invalid_input("CSC endpoints do not match 1-based nnz bounds");
    }

    const char* raw = std::getenv("FUZZIFIED_VEC_VALIDATE_CSC");
    if (raw == nullptr || std::strcmp(raw, "1") != 0) {
        return;
    }
    for (std::int64_t col = 0; col < dim_d; ++col) {
        if (colptr[col] < 1 || colptr[col] > colptr[col + 1] ||
            colptr[col + 1] > nel + 1) {
            invalid_input("CSC column pointers are not monotone and bounded");
        }
    }
    for (std::int64_t jj = 0; jj < nel; ++jj) {
        if (rowid[jj] < 1 || rowid[jj] > dim_f) {
            invalid_input("CSC row index is outside the output dimension");
        }
    }
}

class ReusableGroupedWorkspace {
  public:
    ReusableGroupedWorkspace() = default;
    ReusableGroupedWorkspace(const ReusableGroupedWorkspace&) = delete;
    ReusableGroupedWorkspace& operator=(const ReusableGroupedWorkspace&) = delete;

    ~ReusableGroupedWorkspace() {
        std::free(data_);
    }

    double* reserve(const std::uint64_t entries) {
        if (entries <= capacity_) {
            return data_;
        }
        if (entries >
            static_cast<std::uint64_t>(
                std::numeric_limits<std::size_t>::max() / sizeof(double))) {
            allocation_failure(std::numeric_limits<std::uint64_t>::max());
        }
        const auto bytes = static_cast<std::size_t>(entries) * sizeof(double);
        // Allocation failure is fatal in the existing ABI, so release the
        // smaller buffer before growing.  This avoids a transient old+new
        // workspace peak when a later matrix needs more storage.
        std::free(data_);
        data_ = nullptr;
        capacity_ = 0;
        double* replacement = nullptr;
        if (posix_memalign(reinterpret_cast<void**>(&replacement), 64, bytes) !=
            0) {
            allocation_failure(bytes);
        }
        data_ = replacement;
        capacity_ = entries;
        return data_;
    }

  private:
    double* data_ = nullptr;
    std::uint64_t capacity_ = 0;
};

class AtomicFlagGuard {
  public:
    explicit AtomicFlagGuard(std::atomic_flag& flag)
        : flag_(flag), acquired_(!flag_.test_and_set(std::memory_order_acquire)) {}
    AtomicFlagGuard(const AtomicFlagGuard&) = delete;
    AtomicFlagGuard& operator=(const AtomicFlagGuard&) = delete;

    ~AtomicFlagGuard() {
        if (acquired_) {
            flag_.clear(std::memory_order_release);
        }
    }

    bool acquired() const {
        return acquired_;
    }

  private:
    std::atomic_flag& flag_;
    bool acquired_;
};

void balanced_private(const std::int64_t dim_d,
                      const std::int64_t dim_f,
                      const std::int64_t sym_q,
                      const std::int64_t nel,
                      const std::int64_t* colptr,
                      const std::int64_t* rowid,
                      const double* elval,
                      const double* st_d,
                      double* st_f,
                      const int requested_threads,
                      const bool split_inside_columns) {
    const auto entries = static_cast<std::uint64_t>(dim_f) *
                         static_cast<std::uint64_t>(requested_threads);
    if (entries > std::numeric_limits<std::size_t>::max() / sizeof(double)) {
        allocation_failure(std::numeric_limits<std::uint64_t>::max());
    }
    double* scratch = nullptr;
    const auto bytes = static_cast<std::size_t>(entries) * sizeof(double);
    if (posix_memalign(reinterpret_cast<void**>(&scratch), 64, bytes) != 0) {
        allocation_failure(bytes);
    }

#pragma omp parallel shared(scratch, st_f)
    {
        const int tid = omp_get_thread_num();
        const int nth = omp_get_num_threads();
        double* mine = scratch + static_cast<std::uint64_t>(tid) * dim_f;
        std::fill(mine, mine + dim_f, 0.0);

        if (split_inside_columns) {
            // Divide the flattened CSC entry range exactly.  A boundary may
            // cut a long column; per-thread output remains private, so both
            // halves are race-free and meet again in the existing reduction.
            const std::int64_t first_entry = partition_point(nel, tid, nth);
            const std::int64_t next_entry = partition_point(nel, tid + 1, nth);
            std::int64_t first_col = dim_d;
            if (first_entry < next_entry) {
                first_col = upper_bound_colptr(
                    colptr, dim_d + 1, first_entry + 1) - 1;
            }
            for (std::int64_t col = first_col;
                 col < dim_d && colptr[col] - 1 < next_entry; ++col) {
                const std::int64_t first_jj =
                    std::max(first_entry, colptr[col] - 1);
                const std::int64_t next_jj =
                    std::min(next_entry, colptr[col + 1] - 1);
                for (std::int64_t jj = first_jj; jj < next_jj; ++jj) {
                    const std::int64_t row = rowid[jj] - 1;
                    const double value = elval[jj];
                    mine[row] += value * st_d[col];
                    if (sym_q != 0 && col != row) {
                        mine[col] += value * st_d[row];
                    }
                }
            }
        } else {
            const std::int64_t first_target =
                1 + partition_point(nel, tid, nth);
            const std::int64_t next_target =
                1 + partition_point(nel, tid + 1, nth);
            const std::int64_t first_col =
                lower_bound_colptr(colptr, dim_d + 1, first_target);
            const std::int64_t next_col =
                lower_bound_colptr(colptr, dim_d + 1, next_target);

            for (std::int64_t col = first_col; col < next_col; ++col) {
                for (std::int64_t jj = colptr[col] - 1;
                     jj < colptr[col + 1] - 1; ++jj) {
                    const std::int64_t row = rowid[jj] - 1;
                    const double value = elval[jj];
                    mine[row] += value * st_d[col];
                    if (sym_q != 0 && col != row) {
                        mine[col] += value * st_d[row];
                    }
                }
            }
        }

#pragma omp barrier
        const std::int64_t first_row =
            (dim_f * static_cast<std::int64_t>(tid)) / nth;
        const std::int64_t next_row =
            (dim_f * static_cast<std::int64_t>(tid + 1)) / nth;
        std::fill(st_f + first_row, st_f + next_row, 0.0);
        for (int source = 0; source < nth; ++source) {
            const double* source_data =
                scratch + static_cast<std::uint64_t>(source) * dim_f;
#pragma omp simd
            for (std::int64_t row = first_row; row < next_row; ++row) {
                st_f[row] += source_data[row];
            }
        }
    }
    std::free(scratch);
}

int grouped_atomic_group_size(const int requested_threads) {
    constexpr int default_group_size = 8;
    const char* raw = std::getenv("FUZZIFIED_VEC_GROUP_SIZE");
    if (raw == nullptr) {
        return std::min(default_group_size, requested_threads);
    }
    char* end = nullptr;
    const long parsed = std::strtol(raw, &end, 10);
    if (raw[0] == '\0' || end == nullptr || end[0] != '\0' || parsed < 1 ||
        parsed > std::numeric_limits<int>::max()) {
        std::fprintf(stderr,
                     "fuzzified_vecprod_balanced: invalid "
                     "FUZZIFIED_VEC_GROUP_SIZE=%s\n",
                     raw);
        std::fflush(stderr);
        std::abort();
    }
    return std::min(static_cast<int>(parsed), requested_threads);
}

void grouped_atomic(const std::int64_t dim_d,
                    const std::int64_t dim_f,
                    const std::int64_t sym_q,
                    const std::int64_t nel,
                    const std::int64_t* colptr,
                    const std::int64_t* rowid,
                    const double* elval,
                    const double* st_d,
                    double* st_f,
                    const int requested_threads,
                    const int group_size) {
    // One forward-scatter vector is shared by each small thread group.  This
    // bounds the dense scratch at ceil(T/group_size)*dim_f, while atomics only
    // contend among workers in the same group.  The symmetric reverse term is
    // column-owned and therefore needs just one additional dim_d vector.
    if (requested_threads <= 0 || group_size <= 0) {
        invalid_input("thread and group sizes must be positive");
    }
    const int groups = 1 + (requested_threads - 1) / group_size;
    const auto forward_entries = checked_dense_entries(dim_f, groups);
    const auto forward_bytes = checked_dense_bytes(forward_entries);
    double* forward = nullptr;
    if (posix_memalign(reinterpret_cast<void**>(&forward), 64,
                       forward_bytes) != 0) {
        allocation_failure(forward_bytes);
    }

    double* backward = nullptr;
    if (sym_q != 0) {
        const auto backward_entries = checked_dense_entries(dim_d, 1);
        const auto backward_bytes = checked_dense_bytes(backward_entries);
        if (posix_memalign(reinterpret_cast<void**>(&backward), 64,
                           backward_bytes) != 0) {
            std::free(forward);
            allocation_failure(backward_bytes);
        }
    }

#pragma omp parallel shared(forward, backward, st_f)
    {
        const int tid = omp_get_thread_num();
        const int nth = omp_get_num_threads();
        const int group = tid / group_size;
        double* group_forward =
            forward + static_cast<std::uint64_t>(group) * dim_f;

#pragma omp for schedule(static)
        for (std::uint64_t index = 0; index < forward_entries; ++index) {
            forward[index] = 0.0;
        }
        if (backward != nullptr) {
#pragma omp for schedule(static)
            for (std::int64_t index = 0; index < dim_d; ++index) {
                backward[index] = 0.0;
            }
        }

        const std::int64_t first_target =
            1 + partition_point(nel, tid, nth);
        const std::int64_t next_target =
            1 + partition_point(nel, tid + 1, nth);
        const std::int64_t first_col =
            lower_bound_colptr(colptr, dim_d + 1, first_target);
        const std::int64_t next_col =
            lower_bound_colptr(colptr, dim_d + 1, next_target);

        for (std::int64_t col = first_col; col < next_col; ++col) {
            double reverse_sum = 0.0;
            for (std::int64_t jj = colptr[col] - 1;
                 jj < colptr[col + 1] - 1; ++jj) {
                const std::int64_t row = rowid[jj] - 1;
                const double value = elval[jj];
                const double contribution = value * st_d[col];
#pragma omp atomic update
                group_forward[row] += contribution;
                if (sym_q != 0 && col != row) {
                    reverse_sum += value * st_d[row];
                }
            }
            if (backward != nullptr) {
                backward[col] = reverse_sum;
            }
        }

#pragma omp barrier
        const std::int64_t first_row = partition_point(dim_f, tid, nth);
        const std::int64_t next_row = partition_point(dim_f, tid + 1, nth);
        for (std::int64_t row = first_row; row < next_row; ++row) {
            double value =
                backward != nullptr && row < dim_d ? backward[row] : 0.0;
            for (int source = 0; source < groups; ++source) {
                value += forward[
                    static_cast<std::uint64_t>(source) * dim_f + row];
            }
            st_f[row] = value;
        }
    }
    std::free(backward);
    std::free(forward);
}

void grouped_reuse(const std::int64_t dim_d,
                   const std::int64_t dim_f,
                   const std::int64_t sym_q,
                   const std::int64_t nel,
                   const std::int64_t* colptr,
                   const std::int64_t* rowid,
                   const double* elval,
                   const double* st_d,
                   double* st_f,
                   const int requested_threads,
                   const int group_size) {
    // Keep grouped-atomic unchanged as both a comparison path and the
    // concurrent/reentrant fallback.  This workspace deliberately caches no
    // matrix address or derived sparse structure: only aligned dense storage
    // survives between calls.
    validate_grouped_reuse_csc(dim_d, dim_f, sym_q, nel, colptr, rowid);
    if (group_size <= 0 || requested_threads <= 0) {
        invalid_input("thread and group sizes must be positive");
    }
    const int reserved_groups =
        1 + (requested_threads - 1) / group_size;
    const auto forward_entries =
        checked_dense_entries(dim_f, reserved_groups);
    const auto backward_entries =
        sym_q != 0 ? checked_dense_entries(dim_d, 1) : std::uint64_t{0};
    if (backward_entries >
        std::numeric_limits<std::uint64_t>::max() - forward_entries) {
        allocation_failure(std::numeric_limits<std::uint64_t>::max());
    }
    const auto total_entries = forward_entries + backward_entries;
    static std::atomic_flag workspace_busy = ATOMIC_FLAG_INIT;
    static ReusableGroupedWorkspace workspace;
    AtomicFlagGuard guard(workspace_busy);
    if (!guard.acquired()) {
        grouped_reuse_fallbacks.fetch_add(1, std::memory_order_relaxed);
        grouped_atomic(dim_d, dim_f, sym_q, nel, colptr, rowid, elval,
                       st_d, st_f, requested_threads, group_size);
        return;
    }

    double* const forward = workspace.reserve(total_entries);
    double* const backward =
        sym_q != 0 ? forward + forward_entries : nullptr;
    int active_groups = 0;

#pragma omp parallel shared(forward, backward, st_f, active_groups)
    {
        const int tid = omp_get_thread_num();
        const int nth = omp_get_num_threads();
#pragma omp single
        {
            grouped_reuse_last_team_size.store(nth, std::memory_order_release);
            if (nth > requested_threads) {
                invalid_input("OpenMP team exceeds reserved thread count");
            }
            active_groups = 1 + (nth - 1) / group_size;
        }

        const int group = tid / group_size;
        const int group_begin = group * group_size;
        const int group_members = std::min(group_size, nth - group_begin);
        const int group_rank = tid - group_begin;
        double* const group_forward =
            forward + static_cast<std::uint64_t>(group) * dim_f;

        // Group-local first touch keeps each dense scatter vector on the NUMA
        // pages of the workers that will update it under fixed close binding.
        const std::int64_t first_group_row =
            partition_point(dim_f, group_rank, group_members);
        const std::int64_t next_group_row =
            partition_point(dim_f, group_rank + 1, group_members);
        std::fill(group_forward + first_group_row,
                  group_forward + next_group_row, 0.0);
        if (backward != nullptr) {
#pragma omp for schedule(static) nowait
            for (std::int64_t row = 0; row < dim_d; ++row) {
                backward[row] = 0.0;
            }
        }
#pragma omp barrier

        const std::int64_t first_target =
            1 + partition_point(nel, tid, nth);
        const std::int64_t next_target =
            1 + partition_point(nel, tid + 1, nth);
        const std::int64_t first_col =
            lower_bound_colptr(colptr, dim_d + 1, first_target);
        const std::int64_t next_col =
            lower_bound_colptr(colptr, dim_d + 1, next_target);

        for (std::int64_t col = first_col; col < next_col; ++col) {
            double reverse_sum = 0.0;
            for (std::int64_t jj = colptr[col] - 1;
                 jj < colptr[col + 1] - 1; ++jj) {
                const std::int64_t row = rowid[jj] - 1;
                const double value = elval[jj];
                const double contribution = value * st_d[col];
                if (sym_q != 0 && col == row) {
                    // A real diagonal term is column-owned.  Moving it to the
                    // backward vector removes an atomic without changing its
                    // single contribution, including duplicate diagonals.
                    reverse_sum += contribution;
                } else {
#pragma omp atomic update
                    group_forward[row] += contribution;
                    if (sym_q != 0) {
                        reverse_sum += value * st_d[row];
                    }
                }
            }
            if (backward != nullptr) {
                backward[col] = reverse_sum;
            }
        }

#pragma omp barrier
        const std::int64_t first_row = partition_point(dim_f, tid, nth);
        const std::int64_t next_row = partition_point(dim_f, tid + 1, nth);
        for (std::int64_t row = first_row; row < next_row; ++row) {
            double value =
                backward != nullptr && row < dim_d ? backward[row] : 0.0;
            for (int source = 0; source < active_groups; ++source) {
                value += forward[
                    static_cast<std::uint64_t>(source) * dim_f + row];
            }
            st_f[row] = value;
        }
    }
}

void atomic_split(const std::int64_t dim_d,
                  const std::int64_t dim_f,
                  const std::int64_t sym_q,
                  const std::int64_t nel,
                  const std::int64_t* colptr,
                  const std::int64_t* rowid,
                  const double* elval,
                  const double* st_d,
                  double* st_f) {
    double* backward = nullptr;
    if (sym_q != 0) {
        const auto bytes = static_cast<std::size_t>(dim_d) * sizeof(double);
        if (posix_memalign(reinterpret_cast<void**>(&backward), 64, bytes) != 0) {
            allocation_failure(bytes);
        }
    }

#pragma omp parallel shared(st_f, backward)
    {
        const int tid = omp_get_thread_num();
        const int nth = omp_get_num_threads();
        const std::int64_t first_row =
            (dim_f * static_cast<std::int64_t>(tid)) / nth;
        const std::int64_t next_row =
            (dim_f * static_cast<std::int64_t>(tid + 1)) / nth;
        std::fill(st_f + first_row, st_f + next_row, 0.0);
        if (backward != nullptr) {
            const std::int64_t first_back =
                (dim_d * static_cast<std::int64_t>(tid)) / nth;
            const std::int64_t next_back =
                (dim_d * static_cast<std::int64_t>(tid + 1)) / nth;
            std::fill(backward + first_back, backward + next_back, 0.0);
        }

#pragma omp barrier
        const std::int64_t first_target =
            1 + (nel * static_cast<std::int64_t>(tid)) / nth;
        const std::int64_t next_target =
            1 + (nel * static_cast<std::int64_t>(tid + 1)) / nth;
        const std::int64_t first_col =
            lower_bound_colptr(colptr, dim_d + 1, first_target);
        const std::int64_t next_col =
            lower_bound_colptr(colptr, dim_d + 1, next_target);

        for (std::int64_t col = first_col; col < next_col; ++col) {
            double reverse_sum = 0.0;
            for (std::int64_t jj = colptr[col] - 1;
                 jj < colptr[col + 1] - 1; ++jj) {
                const std::int64_t row = rowid[jj] - 1;
                const double value = elval[jj];
                const double contribution = value * st_d[col];
#pragma omp atomic update
                st_f[row] += contribution;
                if (sym_q != 0 && col != row) {
                    reverse_sum += value * st_d[row];
                }
            }
            if (backward != nullptr) {
                backward[col] = reverse_sum;
            }
        }

#pragma omp barrier
        if (backward != nullptr) {
#pragma omp simd
            for (std::int64_t row = first_row; row < next_row; ++row) {
                st_f[row] += backward[row];
            }
        }
    }
    std::free(backward);
}

std::int64_t transform_configuration(
    const std::int64_t source_id,
    const std::int64_t generator,
    const std::int64_t no,
    const std::int64_t nor,
    const std::int64_t* lid,
    const std::int64_t* rid,
    const std::int64_t* conf,
    const std::int64_t* perm_o,
    const std::int64_t* ph_o,
    const std::complex<double>* fac_o,
    std::complex<double>& phase) {
    std::uint64_t flipped = 0;
    for (std::int64_t orbital = 0; orbital < no; ++orbital) {
        if (ph_o[orbital + no * generator] == 1) {
            flipped |= std::uint64_t{1} << orbital;
        }
    }
    const auto source = static_cast<std::uint64_t>(conf[source_id - 1]);
    std::uint64_t transformed = flipped;
    std::uint64_t crossing_bits = 0;
    phase = std::complex<double>{1.0, 0.0};
    for (std::int64_t orbital = no - 1; orbital >= 0; --orbital) {
        if (((source >> orbital) & std::uint64_t{1}) == 0) {
            continue;
        }
        const std::int64_t target =
            perm_o[orbital + no * generator] - 1;
        phase *= fac_o[orbital + no * generator];
        transformed ^= std::uint64_t{1} << target;
        const std::uint64_t lower_mask = target == 0 ? 0 :
            ((std::uint64_t{1} << target) - 1);
        crossing_bits ^= transformed & lower_mask;
    }
    if ((__builtin_popcountll(crossing_bits) & 1) != 0) {
        phase = -phase;
    }
    const std::uint64_t right_mask = nor == 0 ? 0 :
        ((std::uint64_t{1} << nor) - 1);
    const std::uint64_t left = transformed >> nor;
    const std::uint64_t right = transformed & right_mask;
    return lid[left] + rid[right];
}

std::int64_t build_orbit(
    const std::int64_t source_id,
    const std::int64_t no,
    const std::int64_t nor,
    const std::int64_t nqnz,
    const std::int64_t szz,
    const std::int64_t* lid,
    const std::int64_t* rid,
    const std::int64_t* conf,
    const std::complex<double>* qnz_s,
    const std::int64_t* cyc,
    const std::int64_t* perm_o,
    const std::int64_t* ph_o,
    const std::complex<double>* fac_o,
    std::vector<std::int64_t>& ids,
    std::vector<std::complex<double>>& factors) {
    ids[0] = source_id;
    factors[0] = std::complex<double>{1.0, 0.0};
    std::int64_t size = 1;
    for (std::int64_t generator = 0; generator < nqnz; ++generator) {
        if (qnz_s[generator] == std::complex<double>{0.0, 0.0}) {
            continue;
        }
        const std::int64_t old_size = size;
        const std::int64_t additions = old_size * (cyc[generator] - 1);
        if (old_size + additions > szz) {
            std::fprintf(stderr,
                         "fuzzified_vecprod_balanced: basis orbit exceeds szz\n");
            std::fflush(stderr);
            std::abort();
        }
        for (std::int64_t offset = 0; offset < additions; ++offset) {
            std::complex<double> transform_phase;
            ids[old_size + offset] = transform_configuration(
                ids[offset], generator, no, nor, lid, rid, conf,
                perm_o, ph_o, fac_o, transform_phase);
            factors[old_size + offset] = factors[offset] * transform_phase *
                                         qnz_s[generator];
        }
        size *= cyc[generator];
    }
    return size;
}

bool cfs_sector_matches(const std::int64_t nqnu,
                        const std::int64_t* qnu,
                        const std::int64_t* modul) {
    bool matches = true;
    for (std::int64_t quantum = 0; quantum < nqnu; ++quantum) {
        const std::int64_t cycle = modul[quantum];
        if ((cycle == 1 && qnu[quantum] == 0) ||
            (cycle > 1 && qnu[quantum] % cycle == 0)) {
            continue;
        }
        matches = false;
        if (cycle == 1 && qnu[quantum] < 0) {
            return false;
        }
    }
    return matches;
}

void count_cfs_recursive(const std::int64_t no,
                         const std::int64_t nom,
                         const std::int64_t nqnu,
                         std::int64_t* qnu,
                         const std::int64_t* qnu_o,
                         const std::int64_t* modul,
                         std::int64_t& count) {
    if (cfs_sector_matches(nqnu, qnu, modul)) {
        ++count;
    } else {
        for (std::int64_t quantum = 0; quantum < nqnu; ++quantum) {
            if (modul[quantum] == 1 && qnu[quantum] < 0) {
                return;
            }
        }
    }
    for (std::int64_t orbital = 0; orbital < nom; ++orbital) {
        for (std::int64_t quantum = 0; quantum < nqnu; ++quantum) {
            qnu[quantum] -= qnu_o[orbital + no * quantum];
        }
        count_cfs_recursive(no, orbital, nqnu, qnu, qnu_o, modul, count);
        for (std::int64_t quantum = 0; quantum < nqnu; ++quantum) {
            qnu[quantum] += qnu_o[orbital + no * quantum];
        }
    }
}

void generate_cfs_recursive(const std::int64_t no,
                            const std::int64_t nom,
                            const std::int64_t nqnu,
                            std::int64_t* qnu,
                            const std::int64_t* qnu_o,
                            const std::int64_t* modul,
                            std::int64_t& count,
                            const std::uint64_t configuration,
                            std::int64_t* conf) {
    if (cfs_sector_matches(nqnu, qnu, modul)) {
        ++count;
        conf[count - 1] = static_cast<std::int64_t>(configuration);
    } else {
        for (std::int64_t quantum = 0; quantum < nqnu; ++quantum) {
            if (modul[quantum] == 1 && qnu[quantum] < 0) {
                return;
            }
        }
    }
    for (std::int64_t orbital = 0; orbital < nom; ++orbital) {
        for (std::int64_t quantum = 0; quantum < nqnu; ++quantum) {
            qnu[quantum] -= qnu_o[orbital + no * quantum];
        }
        generate_cfs_recursive(no, orbital, nqnu, qnu, qnu_o, modul,
                               count,
                               configuration |
                                   (std::uint64_t{1} << orbital),
                               conf);
        for (std::int64_t quantum = 0; quantum < nqnu; ++quantum) {
            qnu[quantum] += qnu_o[orbital + no * quantum];
        }
    }
}

}  // namespace

extern "C" int fuzzified_vecprod_profile_hot_rows(
    const std::int64_t* dim_d_ptr,
    const std::int64_t* dim_f_ptr,
    const std::int64_t* sym_q_ptr,
    const std::int64_t* nel_ptr,
    const std::int64_t* colptr,
    const std::int64_t* rowid,
    const std::int64_t* threads_ptr,
    const std::int64_t* group_size_ptr,
    const std::uint64_t* scratch_cap_bytes_ptr,
    const double* coverage_threshold_ptr) {
    if (dim_d_ptr == nullptr || dim_f_ptr == nullptr || sym_q_ptr == nullptr ||
        nel_ptr == nullptr || colptr == nullptr ||
        threads_ptr == nullptr || group_size_ptr == nullptr ||
        scratch_cap_bytes_ptr == nullptr || coverage_threshold_ptr == nullptr) {
        invalid_input("null hot-row profiler argument");
    }
    const std::int64_t dim_d = *dim_d_ptr;
    const std::int64_t dim_f = *dim_f_ptr;
    const std::int64_t sym_q = *sym_q_ptr;
    const std::int64_t nel = *nel_ptr;
    const std::int64_t threads64 = *threads_ptr;
    const std::int64_t group_size = *group_size_ptr;
    const std::uint64_t scratch_cap_bytes = *scratch_cap_bytes_ptr;
    const double coverage_threshold = *coverage_threshold_ptr;
    if (dim_d < 0 || dim_f <= 0 || nel < 0 ||
        dim_d == std::numeric_limits<std::int64_t>::max() ||
        nel == std::numeric_limits<std::int64_t>::max()) {
        invalid_input("invalid hot-row profiler dimensions");
    }
    if (nel > 0 && rowid == nullptr) {
        invalid_input("null hot-row profiler row index");
    }
    if (sym_q != 0 && dim_d != dim_f) {
        invalid_input("symmetric hot-row profile requires square CSC");
    }
    if (threads64 < 1 || threads64 > 64 || group_size < 1 ||
        group_size > std::numeric_limits<int>::max() ||
        !std::isfinite(coverage_threshold) || coverage_threshold <= 0.0 ||
        coverage_threshold > 1.0) {
        invalid_input("hot-row profiler thread/group/threshold bounds");
    }
    if (colptr[0] != 1 || colptr[dim_d] != nel + 1) {
        invalid_input("hot-row profiler CSC endpoints");
    }
    if (static_cast<std::uint64_t>(dim_f) >
        std::numeric_limits<std::size_t>::max() / sizeof(std::uint64_t)) {
        allocation_failure(std::numeric_limits<std::uint64_t>::max());
    }

    const int threads = static_cast<int>(threads64);
    const int actual_threads =
        grouped_reuse_last_team_size.load(std::memory_order_acquire);
    if (actual_threads != threads) {
        std::printf(
            "hot_row_profile kind=whole-column-group-aware-v2 "
            "requested_threads=%lld actual_threads=%d team_match=false "
            "gate_passed=false arithmetic_changed=false\n",
            static_cast<long long>(threads64), actual_threads);
        std::fflush(stdout);
        return 0;
    }
    const int effective_group_size = static_cast<int>(
        std::min<std::int64_t>(group_size, threads64));
    const int groups = 1 + (threads - 1) / effective_group_size;
    const auto group_entries = checked_dense_entries(dim_f, groups);
    if (group_entries >
        std::numeric_limits<std::size_t>::max() / sizeof(std::uint32_t)) {
        allocation_failure(std::numeric_limits<std::uint64_t>::max());
    }
    for (std::int64_t col = 0; col < dim_d; ++col) {
        if (colptr[col] < 1 || colptr[col] > colptr[col + 1] ||
            colptr[col + 1] > nel + 1) {
            invalid_input("hot-row profiler CSC pointers are not monotone");
        }
    }

    std::vector<std::uint32_t> group_updates;
    std::vector<std::uint64_t> writer_masks;
    std::vector<HotRowScore> ranked;
    try {
        group_updates.assign(static_cast<std::size_t>(group_entries), 0);
        writer_masks.assign(static_cast<std::size_t>(dim_f), 0);
        ranked.reserve(static_cast<std::size_t>(dim_f));
    } catch (const std::bad_alloc&) {
        allocation_failure(std::numeric_limits<std::uint64_t>::max());
    } catch (const std::length_error&) {
        allocation_failure(std::numeric_limits<std::uint64_t>::max());
    }

    std::uint64_t atomic_updates = 0;
    std::uint64_t diagonal_entries = 0;
    for (int writer = 0; writer < threads; ++writer) {
        const std::int64_t first_target =
            1 + partition_point(nel, writer, threads);
        const std::int64_t next_target =
            1 + partition_point(nel, writer + 1, threads);
        const std::int64_t first_col =
            lower_bound_colptr(colptr, dim_d + 1, first_target);
        const std::int64_t next_col =
            lower_bound_colptr(colptr, dim_d + 1, next_target);
        const int group = writer / effective_group_size;
        for (std::int64_t col = first_col; col < next_col; ++col) {
            for (std::int64_t jj = colptr[col] - 1;
                 jj < colptr[col + 1] - 1; ++jj) {
                const std::int64_t row = rowid[jj] - 1;
                if (row < 0 || row >= dim_f) {
                    invalid_input("hot-row profiler row is outside output");
                }
                if (sym_q != 0 && row == col) {
                    ++diagonal_entries;
                    continue;
                }
                auto& count = group_updates[
                    static_cast<std::uint64_t>(group) * dim_f + row];
                if (count == std::numeric_limits<std::uint32_t>::max()) {
                    invalid_input("hot-row group update count overflow");
                }
                ++count;
                writer_masks[static_cast<std::size_t>(row)] |=
                    std::uint64_t{1} << writer;
                ++atomic_updates;
            }
        }
    }

    unsigned __int128 total_score = 0;
    std::uint64_t max_updates = 0;
    int max_writers = 0;
    int max_global_writers = 0;
    for (std::int64_t row = 0; row < dim_f; ++row) {
        const int global_writers = __builtin_popcountll(
            writer_masks[static_cast<std::size_t>(row)]);
        max_global_writers = std::max(max_global_writers, global_writers);
        std::uint64_t count = 0;
        std::uint64_t score = 0;
        for (int group = 0; group < groups; ++group) {
            const auto group_count = static_cast<std::uint64_t>(group_updates[
                static_cast<std::uint64_t>(group) * dim_f + row]);
            count += group_count;
            const int first_writer = group * effective_group_size;
            const int group_members =
                std::min(effective_group_size, threads - first_writer);
            const std::uint64_t group_mask = group_members == 64
                ? std::numeric_limits<std::uint64_t>::max()
                : ((std::uint64_t{1} << group_members) - 1) << first_writer;
            const int group_writers = __builtin_popcountll(
                writer_masks[static_cast<std::size_t>(row)] & group_mask);
            max_writers = std::max(max_writers, group_writers);
            if (group_writers > 1) {
                const auto penalty =
                    static_cast<std::uint64_t>(group_writers - 1);
                if (group_count >
                    (std::numeric_limits<std::uint64_t>::max() - score) /
                        penalty) {
                    invalid_input("per-row group-aware score overflow");
                }
                score += group_count * penalty;
            }
        }
        max_updates = std::max(max_updates, count);
        if (score != 0) {
            ranked.push_back({score, row});
            total_score += score;
        }
    }
    std::sort(ranked.begin(), ranked.end(),
              [](const HotRowScore& left, const HotRowScore& right) {
                  return left.score != right.score ? left.score > right.score
                                                   : left.row < right.row;
              });

    const std::uint64_t row_map_entry_bytes =
        static_cast<std::uint64_t>(dim_f) <=
                std::numeric_limits<std::uint32_t>::max()
            ? sizeof(std::uint32_t)
            : sizeof(std::uint64_t);
    const unsigned __int128 row_map_bytes128 =
        static_cast<unsigned __int128>(dim_f) * row_map_entry_bytes;
    const std::uint64_t values_per_hot_row_bytes =
        static_cast<std::uint64_t>(threads) * sizeof(double);
    std::uint64_t selectable_rows = 0;
    if (row_map_bytes128 <= scratch_cap_bytes &&
        values_per_hot_row_bytes != 0) {
        selectable_rows = static_cast<std::uint64_t>(
            (scratch_cap_bytes - static_cast<std::uint64_t>(row_map_bytes128)) /
            values_per_hot_row_bytes);
    }
    selectable_rows = std::min<std::uint64_t>(
        selectable_rows, static_cast<std::uint64_t>(ranked.size()));

    unsigned __int128 selected_score = 0;
    unsigned __int128 selected_updates = 0;
    for (std::uint64_t index = 0; index < selectable_rows; ++index) {
        const auto& item = ranked[static_cast<std::size_t>(index)];
        selected_score += item.score;
        for (int group = 0; group < groups; ++group) {
            selected_updates += group_updates[
                static_cast<std::uint64_t>(group) * dim_f + item.row];
        }
    }
    const long double score_coverage = total_score == 0
        ? 0.0L
        : static_cast<long double>(selected_score) /
              static_cast<long double>(total_score);
    const long double update_coverage = atomic_updates == 0
        ? 0.0L
        : static_cast<long double>(selected_updates) /
              static_cast<long double>(atomic_updates);
    const unsigned __int128 projected_scratch =
        row_map_bytes128 + static_cast<unsigned __int128>(selectable_rows) *
                               values_per_hot_row_bytes;
    const unsigned __int128 profiler_metadata =
        static_cast<unsigned __int128>(group_entries) *
            sizeof(std::uint32_t) +
        static_cast<unsigned __int128>(dim_f) * sizeof(std::uint64_t) +
        static_cast<unsigned __int128>(ranked.capacity()) *
            sizeof(HotRowScore);
    const bool passed = total_score != 0 &&
        score_coverage >= static_cast<long double>(coverage_threshold);

    const std::string total_score_text = uint128_decimal(total_score);
    const std::string selected_score_text = uint128_decimal(selected_score);
    const std::string selected_updates_text = uint128_decimal(selected_updates);
    const std::string scratch_text = uint128_decimal(projected_scratch);
    const std::string metadata_text = uint128_decimal(profiler_metadata);
    std::printf(
        "hot_row_profile kind=whole-column-group-aware-v2 dim=%lld nel=%lld "
        "requested_threads=%lld threads=%d actual_threads=%d team_match=true "
        "group_size=%d groups=%d diagonal_entries=%llu "
        "atomic_updates=%llu contended_rows=%zu max_updates=%llu "
        "max_group_writers=%d max_global_writers=%d "
        "scratch_cap_bytes=%llu selected_rows=%llu projected_scratch_bytes=%s "
        "total_score=%s selected_score=%s score_coverage=%.12Lf "
        "selected_updates=%s update_coverage=%.12Lf threshold=%.12g "
        "gate_passed=%s profiler_metadata_bytes=%s arithmetic_changed=false\n",
        static_cast<long long>(dim_f), static_cast<long long>(nel),
        static_cast<long long>(threads64), threads, actual_threads,
        effective_group_size, groups,
        static_cast<unsigned long long>(diagonal_entries),
        static_cast<unsigned long long>(atomic_updates), ranked.size(),
        static_cast<unsigned long long>(max_updates), max_writers,
        max_global_writers,
        static_cast<unsigned long long>(scratch_cap_bytes),
        static_cast<unsigned long long>(selectable_rows), scratch_text.c_str(),
        total_score_text.c_str(), selected_score_text.c_str(), score_coverage,
        selected_updates_text.c_str(), update_coverage, coverage_threshold,
        passed ? "true" : "false", metadata_text.c_str());
    std::fflush(stdout);
    return passed ? 1 : 0;
}

extern "C" std::uint64_t fuzzified_vecprod_grouped_reuse_fallback_count() {
    return grouped_reuse_fallbacks.load(std::memory_order_relaxed);
}

extern "C" void __diag_re_MOD_vec_prod_re(
    const std::int64_t* dim_d,
    const std::int64_t* dim_f,
    const std::int64_t* sym_q,
    const std::int64_t* nel,
    const std::int64_t* colptr,
    const std::int64_t* rowid,
    const double* elval,
    const double* st_d,
    double* st_f,
    const std::int64_t* num_th) {
    if (*num_th > std::numeric_limits<int>::max()) {
        invalid_input("num_th exceeds the OpenMP int range");
    }
    const int threads = static_cast<int>(std::max<std::int64_t>(1, *num_th));
    omp_set_dynamic(0);
    omp_set_num_threads(threads);
    const char* mode = std::getenv("FUZZIFIED_VEC_KERNEL");
    if (mode != nullptr && std::strcmp(mode, "grouped-reuse") == 0) {
        grouped_reuse(*dim_d, *dim_f, *sym_q, *nel, colptr, rowid, elval,
                      st_d, st_f, threads,
                      grouped_atomic_group_size(threads));
        return;
    }
    if (mode != nullptr && std::strcmp(mode, "grouped-atomic") == 0) {
        grouped_atomic(*dim_d, *dim_f, *sym_q, *nel, colptr, rowid, elval,
                       st_d, st_f, threads,
                       grouped_atomic_group_size(threads));
        return;
    }
    if (mode != nullptr && std::strcmp(mode, "atomic-split") == 0) {
        atomic_split(*dim_d, *dim_f, *sym_q, *nel, colptr, rowid, elval,
                     st_d, st_f);
        return;
    }
    const bool split_inside_columns =
        mode != nullptr && std::strcmp(mode, "balanced-flat") == 0;
    balanced_private(*dim_d, *dim_f, *sym_q, *nel, colptr, rowid, elval,
                     st_d, st_f, threads, split_inside_columns);
}

extern "C" void __bs_MOD_generate_bs_grel(
    const std::int64_t* ncf,
    const std::int64_t* szz,
    const std::int64_t* dim,
    const std::int64_t* cfgr,
    std::int64_t* grel,
    std::int64_t* grsz,
    const std::int64_t* disp_std) {
    if (*disp_std == 1) {
        std::printf(" Generating basis grel, dimension : %lld\n",
                    static_cast<long long>(*dim));
    }
    std::fill(grsz, grsz + *dim, std::int64_t{0});
    const std::uint64_t grel_entries = static_cast<std::uint64_t>(*szz) *
                                       static_cast<std::uint64_t>(*dim);
    if (grel_entries > std::numeric_limits<std::size_t>::max() /
                           sizeof(std::int64_t)) {
        allocation_failure(std::numeric_limits<std::uint64_t>::max());
    }
    std::fill(grel, grel + grel_entries, std::int64_t{-1});

#pragma omp parallel for schedule(static)
    for (std::int64_t index = 0; index < *ncf; ++index) {
        const std::int64_t group = cfgr[index] - 1;
        if (group < 0) {
            continue;
        }
        std::int64_t slot = 0;
#pragma omp atomic capture
        slot = grsz[group]++;
        if (slot >= *szz) {
            std::fprintf(stderr,
                         "fuzzified_vecprod_balanced: basis orbit overflow\n");
            std::fflush(stderr);
            std::abort();
        }
        grel[static_cast<std::uint64_t>(group) * *szz + slot] = index + 1;
    }

    // Atomic slot assignment is intentionally followed by a per-orbit sort.
    // This restores the exact ascending-configuration order produced by the
    // original serial scan; each orbit has at most szz entries.
#pragma omp parallel for schedule(static)
    for (std::int64_t group = 0; group < *dim; ++group) {
        std::int64_t* first = grel + static_cast<std::uint64_t>(group) * *szz;
        std::sort(first, first + grsz[group]);
    }
    if (*disp_std == 1) {
        std::printf(" Generating basis finish\n");
    }
}

extern "C" void __bs_MOD_generate_bs_cfgr(
    const std::int64_t* no,
    const std::int64_t* nor,
    const std::int64_t* ncf,
    const std::int64_t* lid,
    const std::int64_t* rid,
    const std::int64_t* conf,
    const std::int64_t* nqnz,
    const std::complex<double>* qnz_s,
    const std::int64_t* cyc,
    const std::int64_t* perm_o,
    const std::int64_t* ph_o,
    const std::complex<double>* fac_o,
    const std::int64_t* szz,
    std::int64_t* dim,
    std::int64_t* cfgr,
    std::complex<double>* cffac,
    const std::int64_t* num_th,
    const std::int64_t* disp_std) {
    const int threads = static_cast<int>(std::max<std::int64_t>(1, *num_th));
    omp_set_dynamic(0);
    omp_set_num_threads(threads);
    if (*disp_std == 1) {
        std::printf(" Generating transformations\n");
        std::printf(" Generating basis cfgr\n");
    }

    // Pass 1 is embarrassingly parallel: identify the minimum configuration
    // in every orbit.  The original serial algorithm encounters exactly that
    // minimum first, so this preserves the representative convention.
#pragma omp parallel num_threads(threads)
    {
        std::vector<std::int64_t> ids(static_cast<std::size_t>(*szz));
        std::vector<std::complex<double>> factors(
            static_cast<std::size_t>(*szz));
#pragma omp for schedule(static)
        for (std::int64_t index = 0; index < *ncf; ++index) {
            const std::int64_t orbit_size = build_orbit(
                index + 1, *no, *nor, *nqnz, *szz, lid, rid, conf,
                qnz_s, cyc, perm_o, ph_o, fac_o, ids, factors);
            std::complex<double> weight{0.0, 0.0};
            std::int64_t representative = ids[0];
            for (std::int64_t member = 0; member < orbit_size; ++member) {
                representative = std::min(representative, ids[member]);
                if (ids[member] == ids[0]) {
                    weight += factors[member];
                }
            }
            cfgr[index] = representative == index + 1 &&
                          std::abs(weight) >= 1e-6 ? 1 : 0;
        }
    }

    // Count representatives by contiguous input blocks, then prefix the small
    // per-thread count vector.  This gives the exact global ascending IDs.
    std::vector<std::int64_t> offsets(static_cast<std::size_t>(threads + 1), 0);
#pragma omp parallel num_threads(threads)
    {
        const int tid = omp_get_thread_num();
        const int nth = omp_get_num_threads();
        const std::int64_t first = (*ncf * static_cast<std::int64_t>(tid)) / nth;
        const std::int64_t next =
            (*ncf * static_cast<std::int64_t>(tid + 1)) / nth;
        std::int64_t count = 0;
        for (std::int64_t index = first; index < next; ++index) {
            count += cfgr[index] == 1 ? 1 : 0;
        }
        offsets[static_cast<std::size_t>(tid + 1)] = count;
    }
    for (int thread = 0; thread < threads; ++thread) {
        offsets[static_cast<std::size_t>(thread + 1)] +=
            offsets[static_cast<std::size_t>(thread)];
    }
    *dim = offsets[static_cast<std::size_t>(threads)];
    std::vector<std::int64_t> representatives(static_cast<std::size_t>(*dim));
#pragma omp parallel num_threads(threads)
    {
        const int tid = omp_get_thread_num();
        const int nth = omp_get_num_threads();
        const std::int64_t first = (*ncf * static_cast<std::int64_t>(tid)) / nth;
        const std::int64_t next =
            (*ncf * static_cast<std::int64_t>(tid + 1)) / nth;
        std::int64_t group = offsets[static_cast<std::size_t>(tid)];
        for (std::int64_t index = first; index < next; ++index) {
            if (cfgr[index] == 1) {
                ++group;
                representatives[static_cast<std::size_t>(group - 1)] = index + 1;
                cfgr[index] = -group;
            } else {
                cfgr[index] = 0;
            }
        }
    }

    // Pass 2 recomputes only accepted representative orbits.  Distinct orbits
    // write disjoint output elements; no atomics or dimension-sized per-thread
    // buffers are required.
#pragma omp parallel num_threads(threads)
    {
        std::vector<std::int64_t> ids(static_cast<std::size_t>(*szz));
        std::vector<std::complex<double>> factors(
            static_cast<std::size_t>(*szz));
#pragma omp for schedule(static)
        for (std::int64_t group = 0; group < *dim; ++group) {
            const std::int64_t representative =
                representatives[static_cast<std::size_t>(group)];
            const std::int64_t orbit_size = build_orbit(
                representative, *no, *nor, *nqnz, *szz, lid, rid, conf,
                qnz_s, cyc, perm_o, ph_o, fac_o, ids, factors);
            std::complex<double> weight{0.0, 0.0};
            for (std::int64_t member = 0; member < orbit_size; ++member) {
                if (ids[member] == representative) {
                    weight += factors[member];
                }
            }
            const std::complex<double> normalization =
                std::sqrt(weight / static_cast<double>(orbit_size));
            for (std::int64_t member = 0; member < orbit_size; ++member) {
                const std::int64_t index = ids[member] - 1;
                cfgr[index] = group + 1;
                cffac[index] = factors[member] * normalization;
            }
        }
    }
#pragma omp parallel for schedule(static) num_threads(threads)
    for (std::int64_t index = 0; index < *ncf; ++index) {
        if (cfgr[index] == 0) {
            cfgr[index] = -1;
        }
    }
}

extern "C" void __cfs_MOD_count_cfs(
    const std::int64_t* no,
    const std::int64_t* nor,
    const std::int64_t* nqnu,
    const std::int64_t* qnu_s,
    const std::int64_t* qnu_o,
    const std::int64_t* modul,
    std::int64_t* ncf,
    std::int64_t* lid,
    const std::int64_t* num_th,
    const std::int64_t* disp_std) {
    const int threads = static_cast<int>(std::max<std::int64_t>(1, *num_th));
    const std::int64_t high_bits = *no - *nor;
    if (*no < 0 || *no > 63 || *nor < 0 || *nor > *no ||
        *nor >= 63 || high_bits < 0 || high_bits >= 63) {
        std::fprintf(stderr,
                     "fuzzified_vecprod_balanced: invalid Confs split\n");
        std::fflush(stderr);
        std::abort();
    }
    const std::int64_t high_count =
        static_cast<std::int64_t>(std::uint64_t{1} << high_bits);
    omp_set_dynamic(0);
    omp_set_num_threads(threads);
    if (*disp_std == 1) {
        std::printf(" Counting configurations start, number of threads : %d\n",
                    threads);
    }

#pragma omp parallel num_threads(threads)
    {
        std::vector<std::int64_t> qnu(static_cast<std::size_t>(*nqnu));
#pragma omp for schedule(dynamic, 256)
        for (std::int64_t prefix = 0; prefix < high_count; ++prefix) {
            std::copy(qnu_s, qnu_s + *nqnu, qnu.begin());
            for (std::int64_t orbital = *nor; orbital < *no; ++orbital) {
                if ((static_cast<std::uint64_t>(prefix) >>
                     (orbital - *nor) & std::uint64_t{1}) == 0) {
                    continue;
                }
                for (std::int64_t quantum = 0; quantum < *nqnu; ++quantum) {
                    qnu[static_cast<std::size_t>(quantum)] -=
                        qnu_o[orbital + *no * quantum];
                }
            }
            std::int64_t count = 0;
            count_cfs_recursive(*no, *nor, *nqnu, qnu.data(), qnu_o,
                                modul, count);
            lid[prefix + 1] = count;
        }
    }

    // Deterministic in-place parallel prefix.  Integer addition is exact, so
    // this produces the identical Lin table as the original serial scan.
    lid[0] = 0;
    std::vector<std::int64_t> totals(static_cast<std::size_t>(threads), 0);
    int actual_threads = 1;
#pragma omp parallel num_threads(threads) shared(actual_threads, totals, lid)
    {
        const int tid = omp_get_thread_num();
        const int nth = omp_get_num_threads();
#pragma omp single
        actual_threads = nth;
        const std::int64_t first =
            (high_count * static_cast<std::int64_t>(tid)) / nth;
        const std::int64_t next =
            (high_count * static_cast<std::int64_t>(tid + 1)) / nth;
        std::int64_t local = 0;
        for (std::int64_t prefix = first; prefix < next; ++prefix) {
            local += lid[prefix + 1];
            lid[prefix + 1] = local;
        }
        totals[static_cast<std::size_t>(tid)] = local;
    }
    std::vector<std::int64_t> offsets(
        static_cast<std::size_t>(actual_threads), 0);
    for (int thread = 1; thread < actual_threads; ++thread) {
        offsets[static_cast<std::size_t>(thread)] =
            offsets[static_cast<std::size_t>(thread - 1)] +
            totals[static_cast<std::size_t>(thread - 1)];
    }
#pragma omp parallel num_threads(actual_threads)
    {
        const int tid = omp_get_thread_num();
        const int nth = omp_get_num_threads();
        const std::int64_t first =
            (high_count * static_cast<std::int64_t>(tid)) / nth;
        const std::int64_t next =
            (high_count * static_cast<std::int64_t>(tid + 1)) / nth;
        const std::int64_t offset = offsets[static_cast<std::size_t>(tid)];
        for (std::int64_t prefix = first; prefix < next; ++prefix) {
            lid[prefix + 1] += offset;
        }
    }
    *ncf = lid[high_count];
    if (*disp_std == 1) {
        std::printf(" Counting configurations finish, total number : %lld\n",
                    static_cast<long long>(*ncf));
    }
}

extern "C" void __cfs_MOD_generate_cfs(
    const std::int64_t* no,
    const std::int64_t* nor,
    const std::int64_t* nqnu,
    const std::int64_t* qnu_s,
    const std::int64_t* qnu_o,
    const std::int64_t* modul,
    const std::int64_t* ncf,
    const std::int64_t* lid,
    std::int64_t* rid,
    std::int64_t* conf,
    const std::int64_t* num_th,
    const std::int64_t* disp_std) {
    const int threads = static_cast<int>(std::max<std::int64_t>(1, *num_th));
    const std::int64_t high_bits = *no - *nor;
    if (*no < 0 || *no > 63 || *nor < 0 || *nor > *no ||
        *nor >= 63 || high_bits < 0 || high_bits >= 63) {
        std::fprintf(stderr,
                     "fuzzified_vecprod_balanced: invalid Confs split\n");
        std::fflush(stderr);
        std::abort();
    }
    const std::int64_t high_count =
        static_cast<std::int64_t>(std::uint64_t{1} << high_bits);
    const std::int64_t right_count =
        static_cast<std::int64_t>(std::uint64_t{1} << *nor);
    omp_set_dynamic(0);
    omp_set_num_threads(threads);
    if (*disp_std == 1) {
        std::printf(" Generating configurations start\n");
    }

#pragma omp parallel num_threads(threads)
    {
        std::vector<std::int64_t> qnu(static_cast<std::size_t>(*nqnu));
#pragma omp for schedule(dynamic, 256)
        for (std::int64_t prefix = 0; prefix < high_count; ++prefix) {
            if (lid[prefix] == lid[prefix + 1]) {
                continue;
            }
            std::copy(qnu_s, qnu_s + *nqnu, qnu.begin());
            for (std::int64_t orbital = *nor; orbital < *no; ++orbital) {
                if ((static_cast<std::uint64_t>(prefix) >>
                     (orbital - *nor) & std::uint64_t{1}) == 0) {
                    continue;
                }
                for (std::int64_t quantum = 0; quantum < *nqnu; ++quantum) {
                    qnu[static_cast<std::size_t>(quantum)] -=
                        qnu_o[orbital + *no * quantum];
                }
            }
            std::int64_t count = lid[prefix];
            generate_cfs_recursive(
                *no, *nor, *nqnu, qnu.data(), qnu_o, modul, count,
                static_cast<std::uint64_t>(prefix) << *nor, conf);
            if (count != lid[prefix + 1]) {
                std::fprintf(stderr,
                             "fuzzified_vecprod_balanced: Confs count mismatch\n");
                std::fflush(stderr);
                std::abort();
            }
        }
    }

    // The original parallel generator writes rid with an implicit first-hit
    // dependency.  Rebuilding it from the completed, canonical conf order is
    // deterministic and avoids a schedule-dependent data race.
#pragma omp parallel for schedule(static) num_threads(threads)
    for (std::int64_t right = 0; right < right_count; ++right) {
        rid[right] = 0;
    }
    const std::uint64_t right_mask =
        right_count == 1 ? 0 : static_cast<std::uint64_t>(right_count - 1);
    for (std::int64_t index = 0; index < *ncf; ++index) {
        const auto configuration = static_cast<std::uint64_t>(conf[index]);
        const std::int64_t right =
            static_cast<std::int64_t>(configuration & right_mask);
        if (rid[right] != 0) {
            continue;
        }
        const std::int64_t left =
            static_cast<std::int64_t>(configuration >> *nor);
        rid[right] = index + 1 - lid[left];
    }
    if (*disp_std == 1) {
        std::printf(" Generating configurations finish\n");
    }
}
