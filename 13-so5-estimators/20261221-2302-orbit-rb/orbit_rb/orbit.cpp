// Fixed inputs only. Include the unmodified sampler TU for its private
// three-bridge QR evaluator. No Sampler construction or update occurs.
#include "sampler.cpp"
#include "observables.hpp"
#include "io.hpp"
#include <cfenv>
#include <cstdio>
#include <iostream>

namespace {
using namespace dqcp;
using Path=std::vector<Z>;
using Wide=std::complex<long double>;
constexpr int N=5,D=10,L=200;

template<class T> void send(const T* a,size_t count) {
    check(std::fwrite(a,sizeof(T),count,stdout)==count,"failed output");
}

void flip(Path& layers) {
    for(int l=0;l<L/2;++l) for(int i=0;i<D;++i) for(int j=0;j<D;++j)
        if((i^j)&1) layers[(l*D+i)*D+j]=-layers[(l*D+i)*D+j];
}

struct Raw {
    double logW,ratio;
    Path A;
};

struct Model {
    const Config c;
    const Path bridges,u;
    const std::vector<double> rho;
    const Branches all;
    const Observables observables;
    explicit Model(const Inputs& in)
        : c(configuration(in)),bridges(in.get<Z>("bridges",{2,D,D})),
          u(in.get<Z>("u_hat",{45,5})),rho(in.get<double>("rho",{45})),
          all(c,bridges),observables(c,in) {
        check(c.n==N && c.g==1. && c.dt==.04 && c.slices==L && c.width==360 &&
              c.bridge_weight==.25 && c.bridge_theta0==.9 && c.max_residual==1e-11 &&
              c.max_condition==1e10 && c.dd_threshold==400 &&
              c.relatives==std::vector<int>{0,2,4} && c.pairs.size()==12,"unexpected setup");
        for(int j=0;j<12;++j) check(c.pairs[j]==std::make_pair(100-j,100+j),"wrong cut");
    }
    Raw evaluate(const Path& layers,bool full) const {
        layer::verify(c,layers);
        const auto g=greens(c,layers);
        const auto m=observables.measure(g);
        const auto w=all.path_weight(layers,true);
        check(std::isfinite(w.target) && w.fraction>0 && w.fraction<=1,"bridge weight");
        Raw y{w.target,w.fraction,{}};
        auto copy=[&](const Path& x,int i,int k){y.A.insert(y.A.end(),x.begin()+i,x.begin()+i+k);};
        for(int p=0;p<12;++p) copy(m.singlet_one,3*(11-p),3);
        for(int p=0;p<12;++p) copy(m.singlet_one,3*(11+p),3);
        copy(m.singlet_two,0,108);
        for(int p=0;p<12;++p) copy(m.components,22*p+9,3);
        for(int p=0;p<12;++p) y.A.push_back(m.spin[8*p+3]);
        y.A.push_back(m.energy);
        check(y.A.size()==229,"observable layout");
        double header[]={y.logW,y.ratio,y.logW+std::log(y.ratio),g.condition,g.spread,
                         g.qr_residual,g.projector_residual,double(g.promoted),double(m.refined)};
        send(header,9);send(y.A.data(),y.A.size());
        if(full) {
            send(layers.data(),layers.size());
            send(g.packed.data(),g.packed.size());
        }
        return y;
    }
    void pair(Path& x,bool full) const {
        Raw a=evaluate(x,full);
        flip(x);
        Raw b=evaluate(x,full);
        flip(x);
        // F preserves the Gaussian measure. Given its orbit the two masses
        // are proportional to W and W', including the two bridge components.
        const long double m=std::max(a.logW,b.logW);
        const long double p=std::exp(a.logW-m),q=std::exp(b.logW-m);
        const long double u0=p*a.ratio/(p+q),u1=q*b.ratio/(p+q);
        double factors[]={double(u0),double(u1),double(u0+u1)};
        check(factors[2]>0 && factors[2]<=1,"orbit mass");
        send(factors,3);
        for(size_t i=0;i<a.A.size();++i)
            a.A[i]=Z(u0*Wide(a.A[i])+u1*Wide(b.A[i]));
        send(a.A.data(),a.A.size());
    }
    void run(bool fields) const {
        Path layers(L*D*D);
        std::vector<double> x(L*c.width);
        const size_t bytes=fields ? x.size()*sizeof(double) : layers.size()*sizeof(Z);
        void* raw=fields ? static_cast<void*>(x.data()) : static_cast<void*>(layers.data());
        size_t count=0;
        while(true) {
            const size_t n=std::fread(raw,1,bytes,stdin);
            if(!n && std::feof(stdin)) break;
            check(n==bytes,"truncated input");
            if(fields) check(!dqcp_v2_layer(N,L,x.data(),c.width,
                    reinterpret_cast<const double*>(u.data()),rho.data(),1.,.04,
                    reinterpret_cast<double*>(layers.data())),"field reconstruction");
            pair(layers,fields);
            ++count;
        }
        check(count && std::fflush(stdout)==0,"empty stream or output error");
    }
};
}

int main(int argc,char** argv) try {
    if(argc!=4)throw std::runtime_error("usage: orbit INPUT.bin BLAS fields|layers");
    dqcp::check(std::fesetround(FE_TONEAREST)==0,"rounding mode");
    transport::blas.init(argv[2]);
    const std::string mode=argv[3];
    dqcp::check(mode=="fields" || mode=="layers","invalid mode");
    Model model(dqcp::read_arrays(argv[1]));
    model.run(mode=="fields");
    return 0;
} catch(const std::exception& e) {
    std::cerr<<e.what()<<'\n';return 1;
}
