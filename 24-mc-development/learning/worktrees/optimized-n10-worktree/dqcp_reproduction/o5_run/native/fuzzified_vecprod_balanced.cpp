#include <algorithm>
#include <complex>
#include <cstdint>
#include <cstdio>
#include <cstdlib>
#include <cstring>
#include <limits>
#include <omp.h>
#include <vector>

namespace {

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
    const int threads = static_cast<int>(std::max<std::int64_t>(1, *num_th));
    omp_set_dynamic(0);
    omp_set_num_threads(threads);
    const char* mode = std::getenv("FUZZIFIED_VEC_KERNEL");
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
