#pragma once
#include "blas_lapack.hpp"
namespace dq {
struct ExpmWork {
    Mat scaled, sq, four, six, eight, odd, even, temp;
    explicit ExpmWork(int dim)
        : scaled(dim, dim), sq(dim, dim), four(dim, dim), six(dim, dim), eight(dim, dim),
          odd(dim, dim), even(dim, dim), temp(dim, dim) {}
    void apply(const Mat &input, Mat &out) {
        need(input.rows == scaled.rows && input.cols == scaled.cols && out.rows == input.rows &&
                 out.cols == input.cols && &input != &out,
             "invalid expm buffers");
        finite(input);
        double norm = one(input);
        need(std::isfinite(norm), "expm norm overflow");
        constexpr double theta13 = 5.371920351148152;
        int scale = norm > theta13 ? int(std::ceil(std::log2(norm / theta13))) : 0;
        const Mat *arg = &input;
        if (scale) {
            double factor = std::ldexp(1., -scale);
            for (size_t idx = 0; idx < input.data.size(); ++idx)
                scaled.data[idx] = factor * input.data[idx];
            arg = &scaled;
        }
        constexpr double b3[] = {120., 60., 12., 1.};
        constexpr double b5[] = {30240., 15120., 3360., 420., 30., 1.};
        constexpr double b7[] = {17297280., 8648640., 1995840., 277200., 25200., 1512., 56., 1.};
        constexpr double b9[] = {17643225600., 8821612800., 2075673600., 302702400., 30270240.,
                                 2162160.,     110880.,     3960.,       90.,        1.};
        constexpr double b13[] = {64764752532480000.,
                                  32382376266240000.,
                                  7771770303897600.,
                                  1187353796428800.,
                                  129060195264000.,
                                  10559470521600.,
                                  670442572800.,
                                  33522128640.,
                                  1323241920.,
                                  40840800.,
                                  960960.,
                                  16380.,
                                  182.,
                                  1.};
        int order = norm <= 1.495585217958292e-2   ? 3
                    : norm <= 2.539398330063230e-1 ? 5
                    : norm <= 9.504178996162932e-1 ? 7
                    : norm <= 2.097847961257068    ? 9
                                                   : 13;
        gemm(sq, *arg, *arg);
        if (order >= 5)
            gemm(four, sq, sq);
        if (order >= 7)
            gemm(six, four, sq);
        if (order == 9)
            gemm(eight, four, four);
        const double *coef = order == 3   ? b3
                             : order == 5 ? b5
                             : order == 7 ? b7
                             : order == 9 ? b9
                                          : b13;
        if (order == 13) {
            for (size_t idx = 0; idx < sq.data.size(); ++idx) {
                temp.data[idx] = six.data[idx] + coef[11] * four.data[idx] + coef[9] * sq.data[idx];
                out.data[idx] =
                    coef[12] * six.data[idx] + coef[10] * four.data[idx] + coef[8] * sq.data[idx];
            }
            gemm(odd, six, temp);
            gemm(even, six, out);
        } else {
            odd.zero();
            even.zero();
        }
        const Mat *powers[] = {&sq, &four, &six, &eight};
        for (int power = std::min((order - 1) / 2, order == 13 ? 3 : 4); power >= 1; --power) {
            const auto &values = powers[power - 1]->data;
            for (size_t idx = 0; idx < values.size(); ++idx) {
                odd.data[idx] += coef[2 * power + 1] * values[idx];
                even.data[idx] += coef[2 * power] * values[idx];
            }
        }
        for (int idx = 0; idx < input.rows; ++idx) {
            odd(idx, idx) += coef[1];
            even(idx, idx) += coef[0];
        }
        gemm(temp, *arg, odd);
        for (size_t idx = 0; idx < out.data.size(); ++idx) {
            out.data[idx] = even.data[idx] + temp.data[idx];
            even.data[idx] -= temp.data[idx];
        }
        factor_solve(even, &out);
        while (scale--) {
            gemm(temp, out, out);
            out.data.swap(temp.data);
        }
        finite(out);
    }
};
inline Mat expm(const Mat &input) {
    ExpmWork work(input.rows);
    Mat out(input.rows, input.cols);
    work.apply(input, out);
    return out;
}
}
