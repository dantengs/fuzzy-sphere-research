#include "sampler.hpp"
#include "layer_guard.hpp"
#include "profile.hpp"
#include <limits>
#include <numeric>

int sampling_history(int,int,int,double,double,const dqcp::Z*,dqcp::Z*,double*) noexcept;

extern "C" {
int dqcp_v2_layer(int, int, const double*, std::size_t, const double*, const double*,
                  double, double, double*) noexcept;
int dqcp_v2_history(int, int, int, int, double, double, const dqcp::Z*, dqcp::Z*,
                    double*, dqcp::Z*, double*) noexcept;
int dqcp_v2_local_pass(int, int, int, int, int, double, double,
                       const dqcp::Z*, const dqcp::Z*, const dqcp::Z*, const dqcp::Z*,
                       const dqcp::Z*, const dqcp::Z*, const dqcp::Z*, const double*,
                       const double*, const double*, const double*, unsigned char*,
                       double*, double*, unsigned char*) noexcept;
const char* dqcp_v2_transport_error() noexcept;
}

namespace dqcp {
namespace {
using transport::Matrix;
using Mask = std::vector<std::uint8_t>;
constexpr double eps = std::numeric_limits<double>::epsilon();
struct NearDecision {};
struct Weight { double target, fraction; bool midpoint=false; };

// The v2 collective bridge used C-order u @ Q and left.conj().T @ Q.
// Pass transposed operands to Fortran GEMM in the same order. An equivalent
// column-major product changes a few low bits before log-weight subtraction.
template<class I>
void bridge_product(Matrix& out,Matrix& left,Matrix& right,bool adjoint) {
    std::vector<Z> a(left.a.size()),b(right.a.size()),result(out.a.size());
    left.write(a.data()); right.write(b.data());
    if(adjoint)for(auto& z:a)z=std::conj(z);
    I h=out.cols,w=out.rows,k=right.rows,lda=right.cols,ldb=left.cols;
    char normal='N',trans=adjoint?'T':'N';
    Z one=1.,zero=0.;
    transport::blas.call<0>(&normal,&trans,&h,&w,&k,&one,b.data(),&lda,a.data(),&ldb,
                            &zero,result.data(),&h,size_t(1),size_t(1));
    out.read(result.data());
}

Pcg64::Words read_state(const Inputs& in) {
    const auto w = in.get<std::uint64_t>("rng_state", {4});
    return {w[0],w[1],w[2],w[3]};
}

void transport_status(int rc) {
    if (rc == 4) throw std::bad_alloc();
    if (rc == 1) throw std::invalid_argument("invalid sampler transport arguments");
    if (rc) throw std::runtime_error(std::string("sampler transport failed: ")+dqcp_v2_transport_error());
}

struct History {
    std::vector<Z> frames;
    std::vector<double> volumes;
};

struct Branches {
    const Config& c;
    const std::vector<Z>& rotations;
    const int n, d, length, mid, count;
    const size_t square, frame;
    const double delta;
    std::vector<Z> trial;
    const bool sampling;
#ifdef DQCP_TEST_BOUNDARY
    Sampler::LocalProbe* local_probe = nullptr;
#endif

    Branches(const Config& config, const std::vector<Z>& u, bool sample=false)
        : c(config), rotations(u), n(c.n), d(2*n), length(c.slices), mid(length/2),
          count(c.bridge_weight > 0 ? 3 : 1), square(size_t(d)*d), frame(size_t(d)*n),
          delta(count==1 ? 0. : std::log(c.bridge_weight/2.)), trial(frame), sampling(sample) {
        for (int j=0; j<n; ++j) trial[size_t(2*j)*n+j]=1.;
        check(std::isfinite(delta), "bridge weight underflow");
    }

    // log(det^2 + alpha/2 * (det_1^2 + det_2^2)), using squared moduli.
    Weight mix(std::array<double,3> logs) const {
        if (count==1) return {logs[0],1.};
        logs[1]+=delta;
        logs[2]+=delta;
        const double m=*std::max_element(logs.begin(),logs.end());
        double sum=0.;
        for (double value:logs) sum+=std::exp(value-m);
        const double t=m+std::log(sum), w=std::exp(logs[0]-t);
        check(std::isfinite(t) && w>0 && w<=1.+1e-13, "unresolved bridge mixture");
        return {t,std::min(w,1.)};
    }

    // Apply U to the layer ending at mid, before reversing the path.
    template<class I>
    void rotate(transport::Lapack<I>& lap, int k, const Z* src, Z* dst) const {
        Matrix u(d,d), a(d,d), rotated(d,d);
        u.read(rotations.data()+(k-1)*square);
        a.read(src);
        lap.multiply(rotated,u,a);
        rotated.write(dst);
    }

    void adjoint(const Z* src, Z* dst) const {
        for (int i=0; i<d; ++i)
            for (int j=0; j<d; ++j) dst[size_t(i)*d+j]=std::conj(src[size_t(j)*d+i]);
    }

    std::vector<Z> reverse(const std::vector<Z>& path, int steps) const {
        std::vector<Z> result(steps*square);
        for (int t=0; t<steps; ++t)
            adjoint(path.data()+(length-t-1)*square, result.data()+t*square);
        return result;
    }

    History history(const Z* layers, int steps, const History* prefix=nullptr, int split=0) const {
        PhaseTimer timer(&SamplingProfile::history_s);
        History h;
        h.frames.resize((size_t(steps)+1)*frame);
        h.volumes.resize(size_t(steps)+1);
        if (prefix) {
            std::copy_n(prefix->frames.data(),(split+1)*frame,h.frames.data());
            std::copy_n(prefix->volumes.data(),split+1,h.volumes.data());
        } else {
            std::copy(trial.begin(),trial.end(),h.frames.begin());
        }
        double diagnostics[2];
        auto a=layers+split*square;
        auto q=h.frames.data()+split*frame;
        auto v=h.volumes.data()+split;
        transport_status(sampling ?
            sampling_history(d,n,steps-split,c.max_condition,c.max_residual,a,q,v) :
            dqcp_v2_history(d,n,steps-split,1,c.max_condition,c.max_residual,a,q,v,nullptr,diagnostics));
        return h;
    }

    std::array<History,3> backward(const std::vector<Z>& path, bool reference) const {
        auto rev=reverse(path,length);
        std::array<History,3> back;
        back[0]=history(rev.data(),length);
        if (count==1) return back;
        const int split=length-mid;
        auto work=[&](auto tag) {
            transport::Lapack<decltype(tag)> lap(d,n);
            std::vector<Z> rotated(square);
            for (int k=1; k<count; ++k) {
                rotate(lap,k,path.data()+(mid-1)*square,rotated.data());
                adjoint(rotated.data(),rev.data()+split*square);
                back[k]=reference ? history(rev.data(),length) : history(rev.data(),length,&back[0],split);
            }
        };
        transport::blas.dispatch(work);
        return back;
    }

    template<class I>
    double overlap(transport::Lapack<I>& lap, const Matrix& left, const Matrix& right,
                   double volume) const {
        Matrix a(n,n);
        lap.multiply(a,left,right,true);
        lap.condition(a,64*d*eps,c.max_condition);
        const double value=2*(volume+lap.log_abs_det(a));
        check(std::isfinite(value),"nonfinite log weight");
        return value;
    }

    // Two-sided evaluation shares both half products. The one-sided evaluation
    // also serves as the independent fallback for a marginal collective jump.
    Weight evaluate(const std::vector<Z>& path, bool one_sided) const {
        std::array<double,3> logs{};
        transport::blas.dispatch([&](auto tag) {
            transport::Lapack<decltype(tag)> lap(d,n);
            Matrix left(d,n),right(d,n);
            if (one_sided || count==1) {
                auto branch=path;
                left.read(trial.data());
                for (int k=0; k<count; ++k) {
                    if (k) rotate(lap,k,path.data()+(mid-1)*square,branch.data()+(mid-1)*square);
                    const auto h=history(branch.data(),length);
                    right.read(h.frames.data()+length*frame);
                    logs[k]=overlap(lap,left,right,h.volumes.back());
                }
            } else {
                const auto r=history(path.data(),mid);
                const auto rev=reverse(path,length-mid);
                const auto l=history(rev.data(),length-mid);
                left.read(l.frames.data()+(length-mid)*frame);
                right.read(r.frames.data()+mid*frame);
                Matrix u(d,d), rotated(d,n);
                for (int k=0; k<count; ++k) {
                    if (k) {
                        u.read(rotations.data()+(k-1)*square);
                        bridge_product<decltype(tag)>(rotated,u,right,false);
                    }
                    Matrix gram(n,n);
                    bridge_product<decltype(tag)>(gram,left,k ? rotated : right,true);
                    lap.condition(gram,64*d*eps,c.max_condition);
                    logs[k]=2*(r.volumes.back()+l.volumes.back()+lap.log_abs_det(gram));
                    check(std::isfinite(logs[k]),"nonfinite bridge component");
                }
            }
        });
        Weight value=mix(logs);
        value.midpoint=!one_sided && count>1;
        return value;
    }

    Weight path_weight(const std::vector<Z>& path, bool reference) const {
        try {
            return evaluate(path,false);
        } catch (const std::runtime_error&) {
            if (!reference || count==1) throw;
            return evaluate(path,true);
        }
    }

    Weight local(const std::vector<Z>& old, const std::vector<Z>& proposed,
                 const std::vector<double>& logu, Mask& accepted, bool reference) const {
        PhaseTimer timer(&SamplingProfile::local_s);
        const auto back=backward(old,reference);
        if (reference) return local_reference(old,proposed,logu,accepted,back);
        std::vector<double> targets(length), weights(length);
        Mask near(length);
        transport_status(dqcp_v2_local_pass(n,length,1,count,1,c.max_condition,delta,
            old.data(),proposed.data(),trial.data(),rotations.data(),
            back[0].frames.data(),back[1].frames.data(),back[2].frames.data(),
            back[0].volumes.data(),back[1].volumes.data(),back[2].volumes.data(),
            logu.data(),accepted.data(),targets.data(),weights.data(),near.data()));
#ifdef DQCP_TEST_BOUNDARY
        if (local_probe) local_probe->near_mask=near;
#endif
        if (std::find(near.begin(),near.end(),1)!=near.end()) throw NearDecision{};
        return {targets.back(),weights.back()};
    }

    // Independent scalar replay in the original slice/branch order. Rebuild
    // both candidate frames before making each decision. No C local-pass call.
    Weight local_reference(const std::vector<Z>& old, const std::vector<Z>& proposed,
                           const std::vector<double>& logu, Mask& accepted,
                           const std::array<History,3>& back) const {
        Weight result{};
        transport::blas.dispatch([&](auto tag) {
            transport::Lapack<decltype(tag)> lap(d,n);
            Matrix q0(d,n),left(d,n),layer(d,d),raw(d,n),r(n,n),product(d,n);
            q0.read(trial.data());
            std::vector<Matrix> q(count,q0), q_old(q), q_new(q);
            std::array<double,3> v{},v_old{},v_new{},log_old{},log_new{};
            std::vector<Z> rotated(square);
            for (int t=0; t<length; ++t) {
                const int j=length-t-1;
                for (int k=0; k<count; ++k) {
                    left.read(back[k].frames.data()+j*frame);
                    auto advance=[&](const std::vector<Z>& path, Matrix& next, double& vol) {
                        const Z* a=path.data()+t*square;
                        if (k && t==mid-1) {
                            rotate(lap,k,a,rotated.data());
                            a=rotated.data();
                        }
                        layer.read(a);
                        lap.multiply(raw,layer,q[k]);
                        next=raw;
                        lap.reduced_qr(next,r);
                        lap.condition(r,0.,c.max_condition);
                        lap.multiply(product,next,r);
                        double sum=0,err=0;
                        for (size_t i=0; i<frame; ++i) {
                            sum+=std::norm(raw.a[i]);
                            err+=std::norm(raw.a[i]-product.a[i]);
                        }
                        check(std::isfinite(sum) && std::isfinite(err) &&
                            std::sqrt(err)<=c.max_residual*std::max(1.,std::sqrt(sum)),
                            "unresolved replay QR residual");
                        vol=v[k]+lap.log_abs_det(r);
                        return overlap(lap,left,next,vol+back[k].volumes[j]);
                    };
                    log_old[k]=advance(old,q_old[k],v_old[k]);
                    log_new[k]=advance(proposed,q_new[k],v_new[k]);
                }
                const Weight before=mix(log_old), after=mix(log_new);
                const bool take=logu[t] < after.target-before.target;
                accepted[t]=take;
                q=take ? q_new : q_old;
                v=take ? v_new : v_old;
                result=take ? after : before;
            }
        });
        return result;
    }
};

double adapted(double old, double gain, double difference) {
    const double logit=std::log(old/(1-old))+gain*difference;
    const double adjusted=1/(1+std::exp(-logit));
    check(0.<adjusted && adjusted<1., "adaptive step outside support");
    return adjusted;
}
} // namespace

Sampler::Sampler(const Config& c, const Inputs& in)
    : step(c.step), collective_step(c.collective_step), config_(c), rng_(read_state(in)) {
    check(c.n>=2 && c.n<=16384 && c.slices>=2 && c.width>0 &&
          0.<step && step<1. && collective_step>=0. && collective_step<1. &&
          std::isfinite(c.bridge_weight) && c.bridge_weight>=0. &&
          c.warmup>=0 && c.target>0. && c.target<1., "invalid pCN configuration");
    const size_t n=c.n, points=n*(2*n-1);
    const int active=(c.g==0. ? 1 : (c.g==4. ? 3 : 4));
    check(c.g>=0. && c.g<=4. && std::isfinite(c.dt) && c.dt>0. &&
          size_t(c.width)==2*points*active, "field dimension inconsistent with quadrature");
    orbitals_=in.get<Z>("u_hat",{points,n});
    rho_=in.get<double>("rho",{points});
    rotations_=in.get<Z>("bridges",{2,2*n,2*n});
    for (size_t i=0; i<points; ++i) {
        double norm=0.;
        for (size_t j=0; j<n; ++j) norm+=std::norm(orbitals_[i*n+j]);
        check(std::abs(norm-1)<=c.max_residual && std::isfinite(rho_[i]) && rho_[i]>0.,
              "invalid quadrature spinor or density");
    }
    for (int k=0; k<2; ++k) {
        const Z* u=rotations_.data()+k*4*n*n;
        for (size_t i=0; i<2*n; ++i) {
            for (size_t j=0; j<2*n; ++j) {
                Z inner{};
                for (size_t a=0; a<2*n; ++a) inner+=std::conj(u[a*2*n+i])*u[a*2*n+j];
                check(std::abs(inner-double(i==j))<=c.max_residual, "invalid unitary bridge");
            }
        }
    }
    fields.resize(elements({size_t(c.slices),size_t(c.width)}));
    if (!c.zeros) for (auto& x:fields) x=rng_.normal();
    layers=propagate(fields);
    const auto initial=Branches(c,rotations_).path_weight(layers,true);
    log_target=initial.target;
    reweight=initial.fraction;
}

std::vector<Z> Sampler::propagate(const std::vector<double>& x) const {
    std::vector<Z> b;
    propagate_into(x,b);
    return b;
}

void Sampler::propagate_into(const std::vector<double>& x,std::vector<Z>& b) const {
    PhaseTimer timer(&SamplingProfile::propagation_s);
    const auto& c=config_;
    check(x.size()==size_t(c.slices)*c.width, "invalid field dimensions");
    const size_t d=2*c.n;
    b.resize(elements({size_t(c.slices),d,d}));
    int rc=dqcp_v2_layer(c.n,c.slices,x.data(),c.width,
        reinterpret_cast<const double*>(orbitals_.data()),rho_.data(),c.g,c.dt,
        reinterpret_cast<double*>(b.data()));
    if (rc==4) throw std::bad_alloc();
    if (rc!=0) throw std::runtime_error("quadrature layer failed, status "+std::to_string(rc));
    {
        PhaseTimer guard(&SamplingProfile::layer_guard_s);
        layer::verify(c,b);
    }
}

std::pair<double,double> Sampler::evaluate_field(const std::vector<double>& x) const {
    const auto w=Branches(config_,rotations_).path_weight(propagate(x),false);
    return {w.target,w.fraction};
}

void Sampler::restore(const Pcg64::Words& state) {
    const Pcg64 restored(state);
    check(sweeps>=0 && sweeps<=config_.total() &&
          reference_replays>=near_replays && near_replays>=0 && reference_replays<=sweeps &&
          std::isfinite(log_target) && reweight>0. && reweight<=1. &&
          step>0. && step<1. && collective_step>=0. && collective_step<1. &&
          (config_.collective_step==0.)==(collective_step==0.), "invalid checkpoint state");
    layers=propagate(fields);
    rng_=restored;
}

std::vector<std::uint8_t> Sampler::sweep() {
    bool near=false;
    try {
        return attempt(false);
    } catch (const NearDecision&) {
        near=true;
    } catch (const std::runtime_error&) {
        // A failed numerical gate may be resolved by the independent path.
        // Allocation and configuration errors propagate directly.
    }
    auto accepted=attempt(true);
    ++reference_replays;
    if (near) ++near_replays;
    return accepted;
}

std::vector<std::uint8_t> Sampler::attempt(bool reference) {
    // Keep tentative state private. On either local or collective failure,
    // even a subsequent failed replay leaves the last committed state intact.
    const auto& c=config_;
    const int length=c.slices, width=c.width;
    Branches branches(c,rotations_,!reference);
#ifdef DQCP_TEST_BOUNDARY
    branches.local_probe=local_probe;
#endif
    auto stream=rng_;
    auto& next=next_;
    auto& logu=logu_;
    next.resize(fields.size());
    logu.resize(length);
    const double retained=std::sqrt(1-step*step);
    {
        PhaseTimer timer(&SamplingProfile::rng_s);
        for (int t=0; t<length; ++t) {
            for (int f=0; f<width; ++f) {
                const size_t j=size_t(t)*width+f;
                next[j]=retained*fields[j]+step*stream.normal();
            }
            logu[t]=std::log(stream.uniform());  // a zero draw corresponds to -inf
        }
    }
#ifdef DQCP_TEST_BOUNDARY
    if (local_probe)
        logu.back()=local_probe->last_log_uniform(*this,reference,logu.back(),stream.words());
#endif
    auto& effective=effective_;
    propagate_into(next,effective);
    Mask accepted(length);
    Weight weight=branches.local(layers,effective,logu,accepted,reference);
    if (!reference && sweeps==force_local) throw NearDecision{};
    for (int t=0; t<length; ++t) {
        if (accepted[t]) continue;
        const size_t f=size_t(t)*width, b=t*branches.square;
        std::copy_n(fields.data()+f,width,next.data()+f);
        std::copy_n(layers.data()+b,branches.square,effective.data()+b);
    }

    bool jumped=false;
    if (collective_step>0.) {
        PhaseTimer timer(&SamplingProfile::collective_s);
        const double inv=1/std::sqrt(double(length));
        const double retained_zero=std::sqrt(1-collective_step*collective_step);
        auto& shift=shift_;
        shift.assign(width,0.);
        for (int t=0; t<length; ++t)
            for (int f=0; f<width; ++f) shift[f]+=next[size_t(t)*width+f];
        double log_uniform;
        {
            PhaseTimer random(&SamplingProfile::rng_s);
            for (double& value:shift) {
                const double old=value*inv;
                const double proposed=retained_zero*old+collective_step*stream.normal();
                value=(proposed-old)*inv;
            }
            log_uniform=std::log(stream.uniform());
        }
        auto& moved=moved_;
        moved=next;
        for (int t=0; t<length; ++t)
            for (int f=0; f<width; ++f) moved[size_t(t)*width+f]+=shift[f];
        auto& candidate=candidate_;
        propagate_into(moved,candidate);
        Weight proposal=branches.path_weight(candidate,reference);
        const double ratio=proposal.target-weight.target;
        const double tolerance=64*eps*length*(1+std::abs(proposal.target)+std::abs(weight.target));
#ifdef DQCP_TEST_BOUNDARY
        if (boundary_probe)
            log_uniform=boundary_probe->log_uniform(*this,reference,log_uniform,ratio,tolerance,stream.words());
#endif
        const bool marginal=std::abs(log_uniform-ratio)<=tolerance;
        if (!reference && (marginal || sweeps==force_collective)) throw NearDecision{};
        if (reference && marginal && branches.count>1) {
            proposal=branches.evaluate(candidate,true);
#ifdef DQCP_TEST_BOUNDARY
            if (boundary_probe) ++boundary_probe->one_sided;
#endif
        }
        jumped=log_uniform<proposal.target-weight.target;
        if (jumped) {
            effective.swap(candidate);
            next.swap(moved);
            weight=proposal;
        }
    }

    double local_next=step, collective_next=collective_step;
    if (sweeps<c.warmup) {
        const double gain=std::pow(sweeps+10.,-.6);
        const double rate=std::accumulate(accepted.begin(),accepted.end(),0.)/length;
        local_next=adapted(step,gain,rate-c.target);
        if (collective_step>0.)
            collective_next=std::clamp(adapted(collective_step,gain,double(jumped)-.40),.03,.92);
    }
    check(std::isfinite(weight.target) && weight.fraction>0. && weight.fraction<=1.,
          "invalid committed weight");
    fields.swap(next);
    layers.swap(effective);
    rng_=stream;
    step=local_next;
    collective_step=collective_next;
    collective_accepted=jumped;
    weight_midpoint=weight.midpoint;
    log_target=weight.target;
    reweight=weight.fraction;
    ++sweeps;
    return accepted;
}
} // namespace dqcp
