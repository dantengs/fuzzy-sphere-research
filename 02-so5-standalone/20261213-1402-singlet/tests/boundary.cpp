// Place log(u) at a measured local or collective threshold after consuming
// the real draw. All layers, QR evaluations, gates and decisions run normally.
#ifndef DQCP_TEST_BOUNDARY
#error Compile this test and sampler.cpp together with -DDQCP_TEST_BOUNDARY
#endif
#include "sampler.hpp"
#include "blas_lapack.hpp"
#include "io.hpp"
#include <cfenv>
#include <cstdlib>
#include <iomanip>
#include <iostream>
#include <limits>
#include <sstream>

namespace {
using namespace dqcp;
using transport::Matrix;
using Mask=std::vector<std::uint8_t>;

template<class T>
bool same(const std::vector<T>& a,const std::vector<T>& b) {
    return a.size()==b.size() && !std::memcmp(a.data(),b.data(),a.size()*sizeof(T));
}

// Synthetic R factors. Compare against the actual LAPACK gate (including
// its rounding at the configured limit), and require fallback at the gate.
void triangular_checks(double limit) {
    transport::blas.dispatch([&](auto tag) {
        transport::Lapack<decltype(tag)> lap(6,3);
        Matrix r(3,3);
        r(0,0)=-1.; r(1,1)=2.; r(2,2)=-3.;
        r(0,1)={.25,-.5}; r(1,2)={.125,.25};
        Matrix original=r;
        SamplingProfile p;
        {
            SamplingScope scope(p);
            lap.sampling_condition(r,limit);
            auto value=lap.sampling_log_abs_det(r);
            check(value==lap.log_abs_det(original),"triangular logdet differs from LU");
        }
        check(p.r_screen_pass==(DQCP_R_SCREEN!=0) && p.r_logdet_calls==DQCP_R_LOGDET &&
              p.r_shadow_checks==(DQCP_R_SCREEN==2) && !p.r_shadow_mismatches &&
              p.svd_calls==(DQCP_R_SCREEN!=1),"R screen counter mismatch");
        r=Matrix(3,3);
        r(1,1)=r(2,2)=1.;
        for (double x:{std::nextafter(limit,0.),limit,std::nextafter(limit,INFINITY),0.,0x1p500}) {
            r(0,0)=x;
            bool expected=true, actual=true;
            try { lap.condition(r,0.,limit); } catch (const std::runtime_error&) { expected=false; }
            SamplingProfile gate;
            try {
                SamplingScope scope(gate);
                lap.sampling_condition(r,limit);
            } catch (const std::runtime_error&) { actual=false; }
            check(expected==actual && gate.svd_calls==1 && !gate.r_screen_pass &&
                  gate.r_screen_fallback==(DQCP_R_SCREEN!=0),"unsafe R screen near gate");
            if (!x || x>2.*limit) check(!actual,"singular or ill-conditioned R passed");
        }
    });
}

// Direct forward QR, independent of the sampler's cut and branch cache.
// Rotate the layer entering the midpoint, then form the final trial overlap.
void forward(const Config& c,const Inputs& in,Sampler& path) {
    const int n=c.n,d=2*n;
    auto bridges=in.get<Z>("bridges",{2,size_t(d),size_t(d)});
    double logs[3]{};
    transport::blas.dispatch([&](auto tag){
        transport::Lapack<decltype(tag)> lap(d,n);
        Matrix trial(d,n),layer(d,d),u(d,d),rotated(d,d),next(d,n),r(n,n);
        for(int i=0;i<n;++i)trial(2*i,i)=1.;
        for(int k=0;k<3;++k) {
            Matrix frame=trial;
            double volume=0.;
            for(int t=0;t<c.slices;++t) {
                layer.read(path.layers.data()+t*d*d);
                bool insert=k && t==c.slices/2-1;
                if(insert) {
                    u.read(bridges.data()+(k-1)*d*d);
                    lap.multiply(rotated,u,layer);
                }
                lap.multiply(next,insert?rotated:layer,frame);
                lap.reduced_qr(next,r);
                volume+=lap.log_abs_det(r);
                frame=next;
            }
            lap.multiply(r,trial,frame,true);
            logs[k]=2*(volume+lap.log_abs_det(r));
            if(k)logs[k]+=std::log(c.bridge_weight/2.);
        }
    });
    double m=std::max({logs[0],logs[1],logs[2]});
    path.log_target=m+std::log(std::exp(logs[0]-m)+std::exp(logs[1]-m)+std::exp(logs[2]-m));
    path.reweight=std::exp(logs[0]-path.log_target);
}

// Replay only the proposal algebra using the clean sweep's observed local mask.
// Rebuild both paths from their fields so an incorrect layer swap cannot pass.
struct Proposals {
    Sampler local,moved;
    double draw,midpoint,threshold;
    Proposals(const Config& c,const Inputs& in,const Sampler& start,const Mask& mask)
        :local(start),moved(start) {
        Pcg64 stream(start.rng_state());
        double s=start.step,cs=start.collective_step;
        for(int t=0;t<c.slices;++t) {
            for(int f=0;f<c.width;++f) {
                double noise=stream.normal();
                auto& x=local.fields[t*c.width+f];
                if(mask[t])x=std::sqrt(1.-s*s)*x+s*noise;
            }
            stream.uniform();
        }
        double inv=1./std::sqrt(double(c.slices));
        for(int f=0;f<c.width;++f) {
            double sum=0.;
            for(int t=0;t<c.slices;++t)sum+=local.fields[t*c.width+f];
            double old=sum*inv;
            double delta=(std::sqrt(1.-cs*cs)*old+cs*stream.normal()-old)*inv;
            for(int t=0;t<c.slices;++t) {
                int j=t*c.width+f;
                moved.fields[j]=local.fields[j]+delta;
            }
        }
        draw=std::log(stream.uniform());
        for(auto* path:{&local,&moved}) {
            path->restore(stream.words());
            forward(c,in,*path);
        }
        threshold=moved.log_target-local.log_target;
        midpoint=start.evaluate_field(moved.fields).first-local.log_target;
    }
};

bool unchanged(const Sampler& s,const Sampler& start) {
    return s.rng_state()==start.rng_state() && s.sweeps==start.sweeps &&
           s.near_replays==start.near_replays && s.reference_replays==start.reference_replays &&
           s.step==start.step && s.collective_step==start.collective_step &&
           s.log_target==start.log_target && s.reweight==start.reweight &&
           s.collective_accepted==start.collective_accepted &&
           s.weight_midpoint==start.weight_midpoint &&
           same(s.fields,start.fields) && same(s.layers,start.layers);
}

struct LocalProbe final : Sampler::LocalProbe {
    const Sampler& start;
    double draw,injected;
    Pcg64::Words stream;
    int visits=0;
    bool fail=false;
    LocalProbe(const Sampler& s,double u,double replacement,Pcg64::Words rng)
        :start(s),draw(u),injected(replacement),stream(rng) {}

    double last_log_uniform(const Sampler& s,bool reference,double u,
                            const Pcg64::Words& consumed) override {
        if (visits!=int(reference) || !unchanged(s,start) || u!=draw || consumed!=stream)
            throw std::logic_error("incorrect local rollback or RNG consumption");
        ++visits;
        if (reference && fail) throw std::logic_error("injected replay failure");
        return injected;
    }
};

// Isolate the last local decision by disabling the subsequent collective move.
// At this cut the left frame is the trial, so a full forward QR independently
// supplies both log weights with exactly the replay's accumulation order.
std::string local_boundary(Config c,const Inputs& in) {
    c.collective_step=0.;
    Sampler start(c,in);
    for (int sweep=0;sweep<c.total();++sweep) {
        Sampler ordinary=start, before=start, after=start;
        auto mask=ordinary.sweep();
        check(ordinary.reference_replays==0,"unexpected clean local replay");
        Pcg64 rng(start.rng_state());
        double draw=0.;
        for (int t=0;t<c.slices;++t) {
            for (int j=t*c.width;j<(t+1)*c.width;++j) {
                double x=std::sqrt(1.-start.step*start.step)*start.fields[j]+start.step*rng.normal();
                if (t==c.slices-1) after.fields[j]=x;
                else if (mask[t]) before.fields[j]=after.fields[j]=x;
            }
            draw=std::log(rng.uniform());
        }
        for (auto* path:{&before,&after}) {
            path->restore(rng.words());
            forward(c,in,*path);
        }
        double ratio=after.log_target-before.log_target;
        if (!(ratio<0.)) {
            start=std::move(ordinary);
            continue;
        }
        std::ostringstream out;
        out<<std::setprecision(17)<<std::boolalpha<<"{\"sweep_index\":"<<sweep
           <<",\"slice\":"<<c.slices-1<<",\"original_log_uniform\":"<<draw
           <<",\"ratio\":"<<ratio<<",\"cases\":[";
        Mask near(c.slices);
        near.back()=1;
        double u[]={std::nextafter(ratio,-INFINITY),ratio,std::nextafter(ratio,0.)};
        for (int i=0;i<3;++i) {
            LocalProbe probe(start,draw,u[i],rng.words());
            Sampler s=start;
            s.local_probe=&probe;
            bool take=i==0;
            mask.back()=take;
            auto accepted=s.sweep();
            check(probe.visits==2 && probe.near_mask==near && s.near_replays==1 &&
                  s.reference_replays==1,"local near_mask or replay count");
            const auto& path=take?after:before;
            check(accepted==mask && s.sweeps==sweep+1 && !s.collective_accepted &&
                  s.rng_state()==rng.words() && s.rng_state()==ordinary.rng_state() &&
                  same(s.fields,path.fields) && same(s.layers,path.layers) &&
                  s.log_target==path.log_target && s.reweight==path.reweight,"local commit");
            double expected=start.step;
            if (sweep<c.warmup) {
                double rate=double(std::count(mask.begin(),mask.end(),1))/c.slices;
                double z=std::log(expected/(1.-expected))+std::pow(sweep+10.,-.6)*(rate-c.target);
                expected=1./(1.+std::exp(-z));
            }
            check(s.step==expected && s.collective_step==0.,"incorrect local adaptation");
            if (i) out<<',';
            out<<"{\"log_uniform\":"<<u[i]<<",\"accepted\":"<<take
               <<",\"attempts\":2,\"near_mask_exact\":true,\"near_replays\":1,\"reference_replays\":1"
               <<",\"rng_exact\":true,\"fields_exact\":true,\"layers_exact\":true}";
        }
        LocalProbe probe(start,draw,ratio,rng.words());
        probe.fail=true;
        Sampler failed=start;
        failed.local_probe=&probe;
        try { failed.sweep(); }
        catch (const std::logic_error& e) {
            if (std::string(e.what())!="injected replay failure") throw;
            check(probe.visits==2 && probe.near_mask==near && unchanged(failed,start),
                  "failed replay committed state");
            return out.str()+"],\"rollback_exact\":true}";
        }
        throw std::logic_error("failed replay did not stop");
    }
    throw std::runtime_error("tiny fixture lacks a negative final local threshold");
}

struct Probe final : Sampler::BoundaryProbe {
    const Sampler& start;
    const Proposals& p;
    const double injected;
    double tolerance=0.;
    int visits=0;
    Probe(const Sampler& s,const Proposals& paths,double u):start(s),p(paths),injected(u) {}

    double log_uniform(const Sampler& s,bool reference,double draw,double ratio,
                       double tol,const Pcg64::Words& consumed) override {
        // Logic errors must escape the solver's catch for recoverable numerical errors.
        if(visits!=int(reference) || draw!=p.draw || consumed!=p.local.rng_state() ||
           !unchanged(s,start))
            throw std::logic_error("attempt order, consumed RNG or uncommitted state changed");
        if(ratio!=p.midpoint || std::abs(injected-ratio)>tol || !(injected<0.))
            throw std::logic_error("collective boundary not inside both midpoint gates");
        tolerance=tol;
        ++visits;
        return injected;
    }
};

void exercise(const Config& c,const Sampler& start,const Sampler& ordinary,
              const Mask& mask,const Proposals& p,const char* file,const std::string& local) {
    const double r=p.threshold;
    const double logu[]={std::nextafter(r,-std::numeric_limits<double>::infinity()),r,
                         std::nextafter(r,0.)};
    std::ostringstream out;
    out<<std::setprecision(17)<<std::boolalpha
       <<"{\"passed\":true,\"input_sha256\":\""<<hash_file(file)
       <<"\",\"sweep_index\":"<<start.sweeps<<",\"original_log_uniform\":"<<p.draw
       <<",\"midpoint_ratio\":"<<p.midpoint<<",\"one_sided_ratio\":"<<r
       <<",\"fields_per_check\":"<<start.fields.size()<<",\"layer_entries_per_check\":"
       <<start.layers.size()<<",\"cases\":[";
    for(int i=0;i<3;++i) {
        Probe probe(start,p,logu[i]);
        Sampler s=start;
        s.boundary_probe=&probe;
        auto accepted=s.sweep();
        const bool take=i==0;  // exact equality must reject
        const Sampler& expected=take?p.moved:p.local;
        check(probe.visits==2 && probe.one_sided==1 && s.near_replays==start.near_replays+1 &&
              s.reference_replays==start.reference_replays+1,"incorrect collective replay count");
        check(s.sweeps==start.sweeps+1 && s.collective_accepted==take && accepted==mask,
              "strict collective acceptance or local mask changed");
        check(!s.weight_midpoint,"one-sided replay recorded as midpoint");
        check(s.rng_state()==expected.rng_state() && s.rng_state()==ordinary.rng_state(),
              "replay consumed a different random stream");
        check(s.log_target==expected.log_target && s.reweight==expected.reweight &&
              same(s.fields,expected.fields) && same(s.layers,expected.layers),
              "incorrect field, layer, log target or weight commit");
        double cs=start.collective_step;
        if(start.sweeps<c.warmup) {
            double gain=std::pow(start.sweeps+10.,-.6);
            double z=std::log(cs/(1.-cs))+gain*(double(take)-.4);
            cs=std::clamp(1./(1.+std::exp(-z)),.03,.92);
        }
        check(s.step==ordinary.step && s.collective_step==cs,"incorrect adaptation after replay");
        if(i)out<<',';
        out<<"{\"log_uniform\":"<<logu[i]<<",\"tolerance\":"<<probe.tolerance
           <<",\"accepted\":"<<take<<",\"target\":"<<s.log_target<<",\"weight\":"<<s.reweight
           <<",\"attempts\":"<<probe.visits<<",\"one_sided_calls\":"<<probe.one_sided
           <<",\"near_replays\":"<<s.near_replays-start.near_replays
           <<",\"reference_replays\":"<<s.reference_replays-start.reference_replays
           <<",\"rng_exact\":true,\"fields_exact\":true,\"layers_exact\":true}";
    }
    std::cout<<out.str()<<"],\"local\":"<<local<<"}\n";
}

void run(const char* input,const char* blas) {
    check(std::fesetround(FE_TONEAREST)==0,"rounding mode");
    check(setenv("OPENBLAS_NUM_THREADS","1",1)==0 && setenv("OMP_NUM_THREADS","1",1)==0,
          "thread count");
    transport::blas.init(blas);
    const auto in=read_arrays(input);
    const auto c=configuration(in);
    check(c.n==3 && c.slices==8 && c.g==1. && c.bridge_weight>0. && c.collective_step>0.,
          "expected configs/tiny.json");
    triangular_checks(c.max_condition);
    Sampler start(c,in);
    for(int i=0;i<c.total();++i) {
        Sampler ordinary=start;
        auto mask=ordinary.sweep();
        check(ordinary.reference_replays==0,"unexpected replay during clean probe");
        Proposals p(c,in,start,mask);
        // Distinct thresholds make a mistaken midpoint decision observable.
        if(p.threshold<0. && p.threshold!=p.midpoint) {
            exercise(c,start,ordinary,mask,p,input,local_boundary(c,in));
            return;
        }
        start=std::move(ordinary);
    }
    throw std::runtime_error("tiny fixture lacks a distinct negative collective threshold");
}
} // namespace

int main(int argc,char** argv) {
    try {
        dqcp::check(argc==3,"usage: boundary INPUT.bin OPENBLAS");
        run(argv[1],argv[2]);
        return 0;
    } catch(const std::exception& e) {
        std::cerr<<e.what()<<'\n';
        return 1;
    }
}
