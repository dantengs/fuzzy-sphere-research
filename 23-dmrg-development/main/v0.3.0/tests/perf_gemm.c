/* Test process only. LP64 Fortran DGEMM in block2 0.5.4 has no trailing "_".
   Both providers are supplied explicitly by perf_kernel before the first call.
   Switching and reading counters occur only outside OpenMP parallel regions. */
#include <stdatomic.h>
#include <stddef.h>
#include <string.h>
#include <stdlib.h>
#ifdef PERF_XSMM
#include <libxsmm.h>
_Static_assert(sizeof(libxsmm_blasint) == sizeof(int), "LP64 required");
#endif

#define ARGS const char *ta, const char *tb, const int *m, const int *n, const int *k, \
             const double *alpha, const double *a, const int *lda, const double *b, \
             const int *ldb, const double *beta, double *c, const int *ldc
typedef void (*gemm_fn)(ARGS);
static gemm_fn provider;
static int trace;
static _Atomic unsigned slots;
static _Thread_local unsigned tid;
static unsigned long long counters[128][8];
static gemm_fn fallback, target;
static _Alignas(64) unsigned long long selected[128][8];

static unsigned worker(void) {
    if (!tid) tid = atomic_fetch_add(&slots, 1) + 1;
    if (tid > 128) abort();
    return tid - 1;
}

static int shortest(int m, int n, int k) {
    int small = m < n ? m : n;
    return k < small ? k : small;
}

/* Keep block2's Fortran operand order, strides, signs and accumulation. */
void perf_set_band(gemm_fn base, gemm_fn tuned) {
    if (!base || !tuned) abort();
    fallback = base;
    target = tuned;
    memset(selected, 0, sizeof selected);
}

const unsigned long long *perf_selected(void) { return &selected[0][0]; }

#ifdef PERF_REUSE
#include "perf_reuse.h"
#endif

#ifdef PERF_XSMM
/* Called only outside worker regions. LIBXSMM owns the code and its cache. */
size_t perf_registry(size_t *kernels) {
    libxsmm_registry_info info;
    if (libxsmm_get_registry_info(&info)) abort();
    *kernels = info.size;
    return info.nbytes;
}

void perf_xsmm(ARGS) {
    const int s = shortest(*m, *n, *k);
    if (s >= 17 && s <= 64 && *alpha == 1. && (*beta == 0. || *beta == 1.)
        && (*ta == 'n' || *ta == 'N')
        && (*tb == 'n' || *tb == 'N' || *tb == 't' || *tb == 'T')
        && (size_t)*m * *n <= 262144u / *k) {
        const libxsmm_datatype fp = LIBXSMM_DATATYPE_F64;
        libxsmm_gemm_shape shape = libxsmm_create_gemm_shape(
            *m, *n, *k, *lda, *ldb, *ldc, fp, fp, fp, fp);
        libxsmm_bitfield flags = *beta == 0. ? LIBXSMM_GEMM_FLAG_BETA_0 : 0;
        if (*tb == 't' || *tb == 'T') flags |= LIBXSMM_GEMM_FLAG_TRANS_B;
        libxsmm_gemmfunction fn = libxsmm_dispatch_gemm(shape, flags, LIBXSMM_GEMM_PREFETCH_NONE);
        if (fn) {
            libxsmm_gemm_param p = {0};
            p.a.primary = (void *)a;
            p.b.primary = (void *)b;
            p.c.primary = c;
            fn(&p);
            unsigned id = worker();
            selected[id][0]++;
            selected[id][1] += 2ULL * *m * *n * *k;
            return;
        }
    }
    /* Count disjoint fallback work only in the untimed, single-Hx trace. */
    if (trace && s >= 17 && s <= 64) {
        int why = (*alpha != 1.) ? 2 :
                  (*beta != 0. && *beta != 1.) ? 3 :
                  (*ta != 'n' && *ta != 'N') ? 4 :
                  (*tb != 'n' && *tb != 'N' && *tb != 't' && *tb != 'T') ? 5 :
                  (size_t)*m * *n > 262144u / *k ? 6 : 7;
        selected[worker()][why] += 2ULL * *m * *n * *k;
    }
    fallback(ta, tb, m, n, k, alpha, a, lda, b, ldb, beta, c, ldc);
}
#endif

void perf_band(ARGS) {
    const int s = shortest(*m, *n, *k);
    gemm_fn fn = fallback;
    if (s >= 17 && s <= 64) {
        unsigned id = worker();
        selected[id][0]++;
        selected[id][1] += 2ULL * *m * *n * *k;
        fn = target;
    }
    fn(ta, tb, m, n, k, alpha, a, lda, b, ldb, beta, c, ldc);
}

void perf_provider(gemm_fn fn, int track) {
    if (!fn) abort();
    provider = fn;
    if (track) memset(counters, 0, sizeof counters);
    trace = track;
}

const unsigned long long *perf_counts(void) { return &counters[0][0]; }

void dgemm(ARGS) {
    if (trace) {
        unsigned id = worker();
        int small = shortest(*m, *n, *k);
        int bin = (small > 4) + (small > 16) + (small > 64);
        counters[id][bin]++;
        counters[id][bin+4] += 2ULL * *m * *n * *k;
    }
    provider(ta, tb, m, n, k, alpha, a, lda, b, ldb, beta, c, ldc);
}
