// Checked QR histories and ordered slice-pCN updates. No RNG or sampler state
// lives here. All outputs are provisional until the caller checks 'near'.
#include "blas_lapack.hpp"
#include <cfenv>
#include <cstdio>

#if defined(_WIN32)
#define DQCP_EXPORT extern "C" __declspec(dllexport)
#else
#define DQCP_EXPORT extern "C" __attribute__((visibility("default")))
#endif

namespace {
using namespace transport;
constexpr double eps=std::numeric_limits<double>::epsilon();
thread_local char last_error[256];

template<class F> int run(F fn) noexcept {
    last_error[0]='\0';
    try {
        require(std::fegetround()==FE_TONEAREST,"round-to-nearest required");
        fn();
        return 0;
    } catch (const std::bad_alloc&) {
        return 4;
    } catch (const std::exception& e) {
        std::snprintf(last_error,sizeof(last_error),"%s",e.what());
        return 2;
    } catch (...) {
        return 3;
    }
}

bool valid_dimensions(int d, int n, int slices, int chains) {
    if (n<1 || n>d || slices<0 || chains<1) return false;
    const size_t max_elements=std::numeric_limits<std::ptrdiff_t>::max()/sizeof(Z);
    return (size_t(slices)+1)<=max_elements/chains/d/d;
}

template<class I> struct Transport {
    const int d;
    const double limit, tolerance;
    const bool sampling;
    double max_cond=1., max_res=0.;
    Lapack<I> lapack;
    Matrix raw, r, check, overlap;
    Transport(int dim, int n, double max_condition, double tol, bool sample)
        : d(dim), limit(max_condition), tolerance(tol), sampling(sample), lapack(d,n),
          raw(d,n), r(n,n), check(d,n), overlap(n,n) {}

    double advance(const Matrix& a, const Matrix& frame, Matrix& q, double volume,
                   bool history, Z* upper=nullptr) {
        lapack.multiply(raw,a,frame);
        q=raw;
        lapack.reduced_qr(q,r);
        if (sampling) lapack.sampling_condition(r,limit);
        else max_cond=std::max(max_cond,lapack.condition(r,0.,limit));
        lapack.multiply(check,q,r);
        double scale=0., error=0.;
        for (size_t i=0; i<raw.a.size(); ++i) {
            scale+=std::norm(raw.a[i]);
            error+=std::norm(check.a[i]-raw.a[i]);
        }
        // The history and local checks have distinct normalizations in Python.
        double denom=std::max(std::sqrt(scale),history ? std::numeric_limits<double>::min() : 1.);
        double rel=std::sqrt(error)/denom;
        require(std::isfinite(denom) && std::isfinite(rel) && rel<=tolerance,
                "QR residual gate failed");
        max_res=std::max(max_res,rel);
        if (upper) r.write(upper);
        double v=volume+(sampling ? lapack.sampling_log_abs_det(r) : lapack.log_abs_det(r));
        require(std::isfinite(v),"nonfinite log volume");
        return v;
    }

    double weight(const Matrix& left, const Matrix& q, double vol, double lv) {
        lapack.multiply(overlap,left,q,true);
        lapack.condition(overlap,64.*d*eps,limit);
        double value=2*(vol+lv+lapack.log_abs_det(overlap));
        require(std::isfinite(value),"nonfinite overlap log");
        return value;
    }
};

struct Mixture { double target, reweight; };
Mixture mix(const double* logs, int count, double delta) {
    if (count==1) return {logs[0],1.};
    double x=logs[1]+delta, y=logs[2]+delta, m=std::max({logs[0],x,y});
    double target=m+std::log(std::exp(logs[0]-m)+std::exp(x-m)+std::exp(y-m));
    double w=std::exp(logs[0]-target);
    require(std::isfinite(target) && w>0 && w<=1+1e-13,"unresolved importance weight");
    return {target,std::min(w,1.)};
}
} // namespace

DQCP_EXPORT const char* dqcp_v2_transport_error() noexcept { return last_error; }

DQCP_EXPORT int dqcp_v2_init_blas(const char* path) noexcept {
    return run([&] { transport::blas.init(path); });
}

// frames[0] and volumes[0] hold the initial frame and log volume. All buffers
// use C order (time, chain, ...). 'upper' is optional and only holds L entries.
static int history_impl(int d, int n, int slices, int chains, double cond, double tol,
        const transport::Z* layers, transport::Z* frames, double* volumes, transport::Z* upper,
        double* diagnostics, double* qr_residual=nullptr) noexcept {
    using namespace transport;
    if (!valid_dimensions(d,n,slices,chains) || !(cond>0) || !(tol>=0)
            || !layers || !frames || !volumes) return 1;
    return run([&] {
        blas.dispatch([&](auto tag) {
            Transport<decltype(tag)> op(d,n,cond,tol,!diagnostics);
            Matrix a(d,d), q(d,n), next(d,n);
            for (int c=0; c<chains; ++c) {
                q.read(frames+size_t(c)*d*n);
                for (int t=0; t<slices; ++t) {
                    size_t k=size_t(t)*chains+c;
                    a.read(layers+k*d*d);
                    volumes[k+chains]=op.advance(a,q,next,volumes[k],true,upper ? upper+k*n*n : nullptr);
                    next.write(frames+(k+chains)*d*n);
                    std::swap(q,next);
                }
            }
            if (diagnostics) {
                diagnostics[0]=op.max_cond;
                diagnostics[1]=op.max_res;
            }
            if (qr_residual) *qr_residual=op.max_res;
        });
    });
}

// Public histories and reference replay always compute the true SVD diagnostic.
DQCP_EXPORT int dqcp_v2_history(int d, int n, int slices, int chains, double cond, double tol,
        const transport::Z* layers, transport::Z* frames, double* volumes, transport::Z* upper,
        double* diagnostics) noexcept {
    if (!diagnostics) return 1;
    return history_impl(d,n,slices,chains,cond,tol,layers,frames,volumes,upper,diagnostics);
}

int sampling_history(int d,int n,int slices,double cond,double tol,
        const transport::Z* layers,transport::Z* frames,double* volumes) noexcept {
    return history_impl(d,n,slices,1,cond,tol,layers,frames,volumes,nullptr,nullptr);
}

// Only Greens::qr_residual is consumed. Use the existing conservative R
// certificate and triangular logdet, never substitute a bound for an SVD
// diagnostic. All per-cut overlap SVDs remain in greens.cpp.
int measurement_history(int d,int n,int slices,double cond,double tol,
        const transport::Z* layers,transport::Z* frames,double* volumes,
        transport::Z* upper,double* residual) noexcept {
    if (!residual) return 1;
    return history_impl(d,n,slices,1,cond,tol,layers,frames,volumes,upper,nullptr,residual);
}

// Backward histories are already QR-checked by the caller. In a shared sweep,
// both rotated branches have the bare forward frame until the insertion slice.
DQCP_EXPORT int dqcp_v2_local_pass(int n, int slices, int chains, int branches, int shared,
        double cond, double delta, const transport::Z* old, const transport::Z* proposed,
        const transport::Z* trial, const transport::Z* rotations, const transport::Z* b0,
        const transport::Z* b1, const transport::Z* b2, const double* l0, const double* l1,
        const double* l2, const double* logu, unsigned char* accept, double* targets,
        double* weights, unsigned char* near_mask) noexcept {
    using namespace transport;
    if (n<=0 || n>std::numeric_limits<int>::max()/2 || !valid_dimensions(2*n,n,slices,chains)
            || slices<2 || (branches!=1 && branches!=3) || !(cond>0)
            || !old || !proposed || !trial || !b0 || !l0 || !logu
            || !accept || !targets || !weights || !near_mask
            || (branches==3 && (!rotations || !b1 || !b2 || !l1 || !l2 || !std::isfinite(delta))))
        return 1;
    return run([&] {
        blas.dispatch([&](auto tag) {
            int d=2*n;
            Transport<decltype(tag)> op(d,n,cond,1e-11,true);
            Matrix a(d,d), an(d,d), ra(d,d), rn(d,d), u(d,d), left(d,n);
            std::vector<Matrix> q(branches,Matrix(d,n)), qo(q), qn(q);
            const Z* backs[]={b0,b1,b2};
            const double* logs[]={l0,l1,l2};
            for (int c=0; c<chains; ++c) {
                double v[3]={}, vo[3], vn[3], wo[3], wn[3];
                for (auto& frame:q) frame.read(trial+size_t(c)*d*n);
                for (int t=0; t<slices; ++t) {
                    size_t i=size_t(t)*chains+c, j=size_t(slices-1-t)*chains+c;
                    a.read(old+i*d*d);
                    an.read(proposed+i*d*d);
                    for (int k=0; k<branches; ++k) {
                        if (shared && k && t<slices/2-1) {
                            qo[k]=qo[0]; qn[k]=qn[0]; vo[k]=vo[0]; vn[k]=vn[0];
                        } else {
                            bool insert=k && t==slices/2-1;
                            if (insert) {
                                u.read(rotations+size_t(k-1)*d*d);
                                op.lapack.multiply(ra,u,a);
                                op.lapack.multiply(rn,u,an);
                            }
                            vo[k]=op.advance(insert ? ra : a,q[k],qo[k],v[k],false);
                            vn[k]=op.advance(insert ? rn : an,q[k],qn[k],v[k],false);
                        }
                        left.read(backs[k]+j*d*n);
                        wo[k]=op.weight(left,qo[k],vo[k],logs[k][j]);
                        wn[k]=op.weight(left,qn[k],vn[k],logs[k][j]);
                    }
                    const auto before=mix(wo,branches,delta), after=mix(wn,branches,delta);
                    double ratio=after.target-before.target;
                    require(logu[i]<=0 && std::isfinite(ratio),"invalid Metropolis inputs");
                    double tolerance=64*eps*slices*(1+std::abs(before.target)+std::abs(after.target));
                    near_mask[i]=std::abs(logu[i]-ratio)<=tolerance;
                    bool take=logu[i]<ratio;
                    accept[i]=take;
                    for (int k=0; k<branches; ++k) {
                        std::swap(q[k],take ? qn[k] : qo[k]);
                        v[k]=take ? vn[k] : vo[k];
                    }
                    targets[i]=take ? after.target : before.target;
                    weights[i]=take ? after.reweight : before.reweight;
                }
            }
        });
    });
}
