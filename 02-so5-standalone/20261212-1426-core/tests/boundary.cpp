// Deliberately place log(u) at a measured collective threshold, leaving the
// draw, the local decisions and both QR evaluations on the real sweep path.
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
           s.rng_state()!=start.rng_state() || s.sweeps!=start.sweeps ||
           s.near_replays!=start.near_replays || s.reference_replays!=start.reference_replays ||
           s.step!=start.step || s.collective_step!=start.collective_step ||
           s.log_target!=start.log_target || s.reweight!=start.reweight ||
           s.collective_accepted!=start.collective_accepted ||
           !same(s.fields,start.fields) || !same(s.layers,start.layers))
            throw std::logic_error("attempt order, consumed RNG or uncommitted state changed");
        if(ratio!=p.midpoint || std::abs(injected-ratio)>tol || !(injected<0.))
            throw std::logic_error("collective boundary not inside both midpoint gates");
        tolerance=tol;
        ++visits;
        return injected;
    }
};

void exercise(const Config& c,const Sampler& start,const Sampler& ordinary,
              const Mask& mask,const Proposals& p,const char* file) {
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
    std::cout<<out.str()<<"]}\n";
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
    Sampler start(c,in);
    for(int i=0;i<c.total();++i) {
        Sampler ordinary=start;
        auto mask=ordinary.sweep();
        check(ordinary.reference_replays==0,"unexpected replay during clean probe");
        Proposals p(c,in,start,mask);
        // Distinct thresholds make a mistaken midpoint decision observable.
        if(p.threshold<0. && p.threshold!=p.midpoint) {
            exercise(c,start,ordinary,mask,p,input);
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
