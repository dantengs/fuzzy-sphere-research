// Private FP64 block action. Use the block2 wheel's own LP64 MKL and libgomp.
#include <algorithm>
#include <cstddef>
#include <mkl_cblas.h>
#include <mkl_service.h>
#include <omp.h>

using std::size_t;
struct Batch {
    const double *left, *right;
    size_t src;
    int a, b, c, d, k, tile;  // positive: L first, negative: R first
};
struct Destination { size_t pos, size, first, end; };
struct Lane { size_t first, end, work; };
static_assert(sizeof(MKL_INT) == 4 && sizeof(Batch) == 48 &&
              sizeof(Destination) == 32 && sizeof(Lane) == 24);

static void contract(const Batch &p, const double *x, double *y, double *tmp) {
    const auto N = CblasNoTrans, T = CblasTrans;
    const auto [L, R, src, a, b, c, d, k, tile] = p;
    x += src;
    if (!L && !R) {
        for (size_t j = 0; j < size_t(a)*b; ++j) y[j] += x[j];
        return;
    }
    if (!L || !R) {
        for (int j = 0; j < k; ++j) {
            if (L)
                cblas_dgemm(CblasRowMajor,N,N,c,b,a,1.,L+size_t(j)*c*a,a,x,b,1.,y,b);
            else
                cblas_dgemm(CblasRowMajor,N,T,a,d,b,1.,x,b,R+size_t(j)*d*b,b,1.,y,d);
        }
        return;
    }
    // Fuse a bounded number of consecutive first products sharing X.
    // Right-first stores R X^T, so neither order needs explicit transposes.
    for (int j = 0, count; j < k; j += count) {
        count = std::min(k-j, tile > 0 ? tile : -tile);
        if (tile > 0) {
            cblas_dgemm(CblasRowMajor,N,N,count*c,b,a,
                        1.,L+size_t(j)*c*a,a,x,b,0.,tmp,b);
            for (int i = 0; i < count; ++i)
                cblas_dgemm(CblasRowMajor,N,T,c,d,b,1.,tmp+size_t(i)*c*b,b,
                            R+size_t(j+i)*d*b,b,1.,y,d);
        } else {
            cblas_dgemm(CblasRowMajor,N,T,count*d,a,b,
                        1.,R+size_t(j)*d*b,b,x,b,0.,tmp,a);
            for (int i = 0; i < count; ++i)
                cblas_dgemm(CblasRowMajor,N,T,c,d,a,1.,L+size_t(j+i)*c*a,a,
                            tmp+size_t(i)*d*a,a,1.,y,d);
        }
    }
}

extern "C" int native_apply(int threads, const Lane *lanes, const Destination *dst,
                            const Batch *batch, const double *x, double *y, double *work) {
    int used = 0, failed = 0;
    #pragma omp parallel num_threads(threads) reduction(|:failed)
    {
        const int previous = mkl_set_num_threads_local(1);
        failed |= mkl_get_max_threads() != 1;
        if (omp_get_thread_num() == 0) used = omp_get_num_threads();
        #pragma omp for schedule(static,1)
        for (int t = 0; t < threads; ++t) {
            const Lane &lane = lanes[t];
            for (size_t i = lane.first; i < lane.end; ++i) {
                const Destination &q = dst[i];
                double *out = y+q.pos;
                std::fill_n(out, q.size, 0.);
                for (size_t j = q.first; j < q.end; ++j)
                    contract(batch[j], x, out, work+lane.work);
            }
        }
        mkl_set_num_threads_local(previous);
    }
    return failed ? -1 : used;
}
