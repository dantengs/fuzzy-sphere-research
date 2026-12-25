// Link this TU in place of backend/quadrature.cpp, with -Ibackend -ffp-contract=off.
// Retain the unmodified scalar path (including its channel factors and ABI).
#define dqcp_v2_layer pqham_reference_layer
#include "quadrature.cpp"
#undef dqcp_v2_layer

#if defined(__x86_64__) && defined(__GNUC__) && !defined(PQHAM_NO_SIMD)
#include <immintrin.h>
namespace {
constexpr int lanes=8;
struct alignas(64) Batch { __m512d r, i; };

// A lane is one independent time slice. No horizontal reductions: the
// orbital sum and the noncommuting forward/backward factors keep their order.
__attribute__((target("avx512f")))
int batch8(int n, int chains, const double* fields, std::size_t width,
           const double* u_hat, const double* rho, double g, double dt, double* out) {
    const int d=2*n;
    const std::size_t points=std::size_t(n)*(d-1), dd=std::size_t(d)*d;
    const double mag[4]={1-g/4,g/4,g/4,g/4};
    double scale[4]{};
    int active[4], count=0;
    for (int c=0;c<4;++c) if (mag[c]!=0) {
        scale[c]=std::sqrt(dt*mag[c]);
        active[count++]=c;
    }
    if (width!=2*points*count) return 1;
    std::vector<Batch> b(dd), p(2*d);
    for (int start=0;start<chains;start+=lanes) {
        const double* x=fields+std::size_t(start)*width;
        if (!std::all_of(x,x+lanes*width,[](double f){return std::isfinite(f);})) return 2;
        std::fill(b.begin(),b.end(),Batch{});
        for (int k=0;k<d;++k) b[k*(d+1)].r=_mm512_set1_pd(1.);
        for (std::size_t visit=0;visit<2*points;++visit) {
            const bool forward=visit<points;
            const std::size_t q=forward ? visit : 2*points-1-visit;
            const double* u=u_hat+q*d;
            Batch delta[2][2];
            for (int l=0;l<lanes;++l) {
                ValleyMatrix v{};
                v[0][0]=v[1][1]=1.;
                for (int j=0;j<count;++j) {
                    const int c=active[forward ? j : count-1-j];
                    append_field(v,c,scale[c]*rho[q]*x[l*width+visit*count+j]);
                }
                v[0][0]-=1.;
                v[1][1]-=1.;
                for (int i=0;i<2;++i) for (int j=0;j<2;++j) {
                    delta[i][j].r[l]=v[i][j].real();
                    delta[i][j].i[l]=v[i][j].imag();
                }
            }

            // U = u_q (x) I_2. B <- B + [(BU)(V-I_2)] U^dagger.
            std::fill(p.begin(),p.end(),Batch{});
            for (int a=0;a<n;++a) {
                const auto ur=_mm512_set1_pd(u[2*a]), ui=_mm512_set1_pd(u[2*a+1]);
                const Batch* col=b.data()+std::size_t(2*a)*d;
                for (int k=0;k<2*d;++k) {
                    p[k].r+=col[k].r*ur-col[k].i*ui;
                    p[k].i+=col[k].r*ui+col[k].i*ur;
                }
            }
            for (int r=0;r<d;++r) {
                const Batch a=p[r], h=p[d+r];
                for (int v=0;v<2;++v) {
                    const Batch l=delta[0][v], m=delta[1][v];
                    p[v*d+r]={(a.r*l.r-a.i*l.i)+(h.r*m.r-h.i*m.i),
                              (a.r*l.i+a.i*l.r)+(h.r*m.i+h.i*m.r)};
                }
            }
            for (int a=0;a<n;++a) {
                const auto ur=_mm512_set1_pd(u[2*a]), ui=_mm512_set1_pd(u[2*a+1]);
                Batch* col=b.data()+std::size_t(2*a)*d;
                for (int k=0;k<2*d;++k) {
                    col[k].r+=p[k].r*ur+p[k].i*ui;
                    col[k].i+=p[k].i*ur-p[k].r*ui;
                }
            }
        }
        for (int r=0;r<d;++r) for (int c=0;c<d;++c) {
            const Batch z=b[std::size_t(c)*d+r];
            for (int l=0;l<lanes;++l) {
                if (!std::isfinite(z.r[l]) || !std::isfinite(z.i[l])) return 3;
                double* dst=out+2*(std::size_t(start+l)*dd+std::size_t(r)*d+c);
                dst[0]=z.r[l];
                dst[1]=z.i[l];
            }
        }
    }
    return 0;
}
} // namespace
#endif

DQCP_EXPORT int pqham_simd_enabled() noexcept {
#if defined(__x86_64__) && defined(__GNUC__) && !defined(PQHAM_NO_SIMD)
    return __builtin_cpu_supports("avx512f") ? 1 : 0;
#else
    return 0;
#endif
}

DQCP_EXPORT int dqcp_v2_layer(int n, int chains, const double* fields, std::size_t width,
                             const double* u_hat, const double* rho, double g, double dt,
                             double* out) noexcept {
#if defined(__x86_64__) && defined(__GNUC__) && !defined(PQHAM_NO_SIMD)
    if (n>=1 && n<=16384 && chains>=lanes && fields && u_hat && rho && out &&
        g>=0 && g<=4 && std::isfinite(dt) && dt>0 && pqham_simd_enabled()) {
        const int done=chains-chains%lanes;
        try {
            int rc=batch8(n,done,fields,width,u_hat,rho,g,dt,out);
            if (rc || done==chains) return rc;
        } catch (const std::bad_alloc&) { return 4; }
          catch (const std::length_error&) { return 4; }
        fields+=std::size_t(done)*width;
        out+=std::size_t(done)*8*n*n;
        chains-=done;
    }
#endif
    return pqham_reference_layer(n,chains,fields,width,u_hat,rho,g,dt,out);
}
