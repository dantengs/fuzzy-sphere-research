/* Private live-Hx experiment, included by perf_gemm.c with -DPERF_REUSE.
   Matrix order is the Fortran order, after block2's row-major swap. */
#include <stdint.h>
#include <mkl_cblas.h>
#include <mkl_trans.h>

static __typeof__(&cblas_dgemm_pack_get_size) pack_bytes;
static __typeof__(&cblas_dgemm_pack) pack_one;
static __typeof__(&cblas_dgemm_compute) apply_pack;
static __typeof__(&mkl_domatcopy) compact;

void reuse_compact(__typeof__(compact) copy_fn) { compact = copy_fn; }

void reuse_mkl(gemm_fn base, __typeof__(pack_bytes) size_fn,
               __typeof__(pack_one) pack_fn, __typeof__(apply_pack) apply_fn) {
    fallback = base;
    pack_bytes = size_fn;
    pack_one = pack_fn;
    apply_pack = apply_fn;
}

/* Each record belongs to a single queue position. Only its first eight
   words identify an MKL pack. X offsets and packed storage are separate. */
typedef struct {
    uint64_t source, side, trans, ld, m, n, k, scale, xoff, bytes, packed;
} Item;
_Static_assert(sizeof(Item) == 11*sizeof(uint64_t), "unexpected record ABI");
typedef struct {
    uint64_t used, errors, pairs, hits, flops, smaller, saved, pair_flops;
    uintptr_t w, off;
    int m, n, k, ld, band, xld;
    const double *right, *x;
    int ldr;
    char tr;
} Cursor;
_Static_assert(sizeof(Cursor)==128, "avoid shared cache lines");
static _Alignas(64) Cursor cur[32];
/* The layout repeats for each new vector in one static Tasked queue. */
static unsigned char order[32][8192];
static uintptr_t input;
static size_t length, capacity;
static Item *items;
static int recording;

void reuse_begin(double *x, size_t len, Item *plan, size_t cap, int record) {
    memset(cur, 0, sizeof cur);
    if (record > 0) memset(order, 0, sizeof order);
    input = (uintptr_t)x;
    length = len;
    capacity = cap;
    items = plan;
    recording = record;
}

void reuse_end(uint64_t *stats) {
    for (int i=0; i<32; ++i) {
        cur[i].errors += cur[i].w != 0;
        memcpy(stats + 8*i, &cur[i], 8*sizeof(uint64_t));
    }
    items = NULL;
    input = 0;
}

void reuse_pack(Item *r, double *out) {
    double alpha;
    memcpy(&alpha, &r->scale, sizeof alpha);
    if (compact) {
        size_t rows = r->side == CblasAMatrix ? r->m : r->k;
        size_t cols = r->side == CblasAMatrix ? r->k : r->n;
        int t = r->trans == CblasTrans;
        compact('C', t ? 'T' : 'N', t ? cols : rows, t ? rows : cols,
                alpha, (const double *)(uintptr_t)r->source, r->ld, out, rows);
        return;
    }
    pack_one(CblasColMajor, r->side, r->trans, r->m, r->n, r->k,
             alpha, (const double *)(uintptr_t)r->source, r->ld, out);
}

/* Only after two complete paired traces. Hold the first call's operands
   until the immediately following use of its private W. No cached X data. */
void perf_order(ARGS) {
    unsigned id = worker();
    if (id >= 32 || !items) abort();
    Cursor *p = &cur[id];
    if (p->pairs >= sizeof order[0]) abort();
    int swap = order[id][p->pairs];
    if (!p->w) {
        if (*beta != 0 || *alpha != 1 || *tb != 'n') abort();
        p->w = (uintptr_t)c;
        if (swap) {
            p->right = a; p->tr = *ta; p->ldr = *lda;
            p->x = b; p->xld = *ldb;
            p->m = *m; p->n = *n; p->k = *k;
            return;
        }
    } else {
        if (p->w != (uintptr_t)a || *ta != 'n' || *beta != 1) abort();
        p->pairs++;
        p->w = 0;
        if (swap) {
            uint64_t old_size = (uint64_t)p->m*p->n, new_size = (uint64_t)p->k * *n;
            uint64_t old = 2*old_size*(p->k + *n), alt = 2*new_size*(p->m + p->n);
            if (*m != p->m || *k != p->n || new_size > old_size || alt >= old) abort();
            const double one = 1., zero = 0.;
            double *tmp = (double *)a;
            fallback("n",tb,&p->k,n,k,&one,p->x,&p->xld,b,ldb,&zero,tmp,&p->k);
            fallback(&p->tr,"n",m,n,&p->k,alpha,p->right,&p->ldr,tmp,&p->k,beta,c,ldc);
            p->smaller++;
            p->saved += old-alt;
            return;
        }
    }
    fallback(ta,tb,m,n,k,alpha,a,lda,b,ldb,beta,c,ldc);
}

void perf_reuse(ARGS) {
    int s = shortest(*m, *n, *k);
    int band = s >= 17 && s <= 64;
    /* Once both roots have verified the fixed queue, only look up the
       selected sizes. -2 is the same lookup without using its result. */
    if (recording < 0 && !band) goto original;
    unsigned id = worker();
    if (id >= 32 || !items) abort();
    Cursor *p = &cur[id];
    const int first = recording < 0 ? *beta == 0 : !p->w;
    /* Accept only X R -> W followed by L W -> V. No assumptions about
       grouping in other block2 modes. All products enter this check. */
    if (recording < 0) {
        if ((first && *tb != 'n') || (!first && (*beta != 1 || *ta != 'n')))
            p->errors++;
    } else if (first) {
        p->w = (uintptr_t)c;
        p->off = (uintptr_t)b - input;
        p->m = *m; p->n = *n; p->k = *k; p->ld = *ldc; p->band = band;
        p->xld = *ldb;
        if (*alpha != 1 || *beta != 0 || *tb != 'n' || p->off % 8 ||
            p->off/8 > length || (size_t)(*n-1)* *ldb + *k > length-p->off/8)
            p->errors++;
    } else {
        if (p->w != (uintptr_t)a || *ta != 'n' || *beta != 1 ||
            p->ld != *lda || p->m != *m || p->n != *k) p->errors++;
        p->w = 0;
        p->pairs++;
        if (p->pairs > sizeof order[0]) p->errors++;
        if (recording && (p->band || band)) {
            uint64_t work = (uint64_t)p->m * p->n, alt = (uint64_t)p->k * *n;
            uint64_t old = 2*work*(p->k + *n), other = 2*alt*(p->m + p->n);
            p->pair_flops += old;
            if (alt <= work && other < old && !p->errors) {
                order[id][p->pairs-1] = 1;
                p->smaller++;
                p->saved += old - other;
            }
        }
    }
    if (band) {
        if (p->used >= capacity) p->errors++;
        const double *src = first ? a : b;
        char t = first ? *ta : *tb;
        if ((t != 'n' && t != 't') || (uintptr_t)src-input < length*8 ||
            src == c || a == b || a == c || b == c) p->errors++;
        if (!p->errors) {
            Item key = {(uintptr_t)src, first ? CblasAMatrix : CblasBMatrix,
                        t == 'n' ? CblasNoTrans : CblasTrans, first ? *lda : *ldb,
                        *m, *n, *k, 0, ((p->off/8)<<32) | (uint32_t)p->xld, 0, 0};
            memcpy(&key.scale, alpha, sizeof *alpha);
            Item *it = &items[id*capacity + p->used++];
            if (recording > 0) {
                key.bytes = pack_bytes(key.side, *m, *n, *k);
                *it = key;
            } else if (memcmp(&key,it,recording < 0 ? offsetof(Item,xoff) : offsetof(Item,bytes))) {
                p->errors++;
            } else if (it->packed) {
                p->hits++;
                p->flops += 2ULL * *m * *n * *k;
                if (recording == -2) goto original;
                const double *buf = (double *)(uintptr_t)it->packed;
                if (compact) {
                    const double one = 1.;
                    fallback("n","n",m,n,k,&one,first ? buf : a,first ? m : lda,
                             first ? b : buf,first ? ldb : k,beta,c,ldc);
                } else {
                    apply_pack(CblasColMajor, first ? CblasPacked : CblasNoTrans,
                               first ? CblasNoTrans : CblasPacked, *m,*n,*k,
                               first ? buf : a, *lda, first ? b : buf, *ldb, *beta,c,*ldc);
                }
                return;
            }
        }
    }
original:
    fallback(ta,tb,m,n,k,alpha,a,lda,b,ldb,beta,c,ldc);
}
