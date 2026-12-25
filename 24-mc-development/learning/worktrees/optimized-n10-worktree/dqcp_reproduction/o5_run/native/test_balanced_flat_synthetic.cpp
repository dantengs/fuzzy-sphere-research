#include <algorithm>
#include <cmath>
#include <complex>
#include <cstdint>
#include <cstdio>
#include <cstdlib>
#include <cstring>
#include <dlfcn.h>
#include <vector>

namespace {

using VecProd = void (*)(const std::int64_t*, const std::int64_t*,
                         const std::int64_t*, const std::int64_t*,
                         const std::int64_t*, const std::int64_t*,
                         const double*, const double*, double*,
                         const std::int64_t*);

std::vector<double> reference(const std::int64_t dim_d,
                              const std::int64_t dim_f,
                              const std::int64_t sym_q,
                              const std::vector<std::int64_t>& colptr,
                              const std::vector<std::int64_t>& rowid,
                              const std::vector<double>& elval,
                              const std::vector<double>& input) {
    std::vector<double> output(static_cast<std::size_t>(dim_f), 0.0);
    for (std::int64_t col = 0; col < dim_d; ++col) {
        for (std::int64_t jj = colptr[col] - 1;
             jj < colptr[col + 1] - 1; ++jj) {
            const std::int64_t row = rowid[jj] - 1;
            output[row] += elval[jj] * input[col];
            if (sym_q != 0 && col != row) {
                output[col] += elval[jj] * input[row];
            }
        }
    }
    return output;
}

void run_case(VecProd vecprod,
              const char* label,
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
    setenv("FUZZIFIED_VEC_KERNEL", "balanced-flat", 1);
    vecprod(&dim_d, &dim_f, &sym_q, &nel, colptr.data(), rowid.data(),
            elval.data(), input.data(), output.data(), &threads);
    vecprod(&dim_d, &dim_f, &sym_q, &nel, colptr.data(), rowid.data(),
            elval.data(), input.data(), repeated.data(), &threads);

    double error2 = 0.0;
    double scale2 = 0.0;
    for (std::int64_t row = 0; row < dim_f; ++row) {
        const double delta = output[row] - expected[row];
        error2 += delta * delta;
        scale2 += expected[row] * expected[row];
    }
    const double relative_error =
        std::sqrt(error2) / std::max(std::sqrt(scale2), 1.0e-300);
    const bool deterministic =
        std::memcmp(output.data(), repeated.data(),
                    output.size() * sizeof(double)) == 0;
    std::printf("synthetic_case label=%s threads=%lld nel=%lld relative_l2=%.17g deterministic=%s\n",
                label, static_cast<long long>(threads),
                static_cast<long long>(nel), relative_error,
                deterministic ? "true" : "false");
    if (!(relative_error <= 1.0e-13) || !deterministic) {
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

    // Empty columns 0 and 3; column 2 has nine entries and crosses the
    // exact four-thread partition boundaries.
    const std::vector<std::int64_t> colptr{1, 1, 2, 11, 11, 13};
    const std::vector<std::int64_t> rowid{
        2, 1, 2, 3, 4, 5, 1, 3, 5, 2, 1, 5};
    const std::vector<double> elval{
        0.5, 1.0, -0.25, 0.75, 1.25, -1.5,
        0.125, 0.625, -0.875, 1.75, 0.375, -0.5};
    const std::vector<double> input{0.2, -0.4, 0.7, 1.1, -0.3};
    run_case(vecprod, "rectangular-empty-long", 5, 6, 0,
             colptr, rowid, elval, input, 4);
    run_case(vecprod, "symmetric-empty-long", 5, 5, 1,
             colptr, rowid, elval, input, 4);
    run_case(vecprod, "threads-gt-nel", 5, 5, 1,
             colptr, rowid, elval, input, 16);
    dlclose(handle);
    return 0;
}
