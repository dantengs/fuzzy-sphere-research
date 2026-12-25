// Re-evaluate one archived field. No proposal, RNG or stochastic averaging.
#include "blas_lapack.hpp"
#include "io.hpp"
#include "observables.hpp"
#include <cfenv>
#include <iostream>
#include <set>

extern "C" int dqcp_v2_layer(int,int,const double*,size_t,const double*,const double*,
                             double,double,double*) noexcept;

namespace {
using namespace dqcp;
using transport::Matrix;

// A marginal or failed midpoint evaluation can commit a forward QR weight
// even on an accepted collective move. Older inputs lack this diagnostic.
template<class I>
void weights(const Config& c,const Inputs& in,const std::vector<Z>& layers,Inputs& out) {
    const int n=c.n, d=2*n, mid=c.slices/2;
    auto bridges=in.get<Z>("bridges",{2,size_t(d),size_t(d)});
    auto jumped=in.get<uint8_t>("collective_accept",{1})[0];
    auto midpoint=in.arrays.count("weight_midpoint") ?
        in.get<uint8_t>("weight_midpoint",{1})[0] : jumped;
    check(midpoint<=jumped && jumped<=1,"inconsistent bridge order");
    transport::Lapack<I> lap(d,n);
    Matrix trial(d,n), b(d,d), u(d,d), rotated(d,d), q(d,n), a(n,n);
    for (int j=0;j<n;++j) trial(2*j,j)=1.;
    double logs[3]{};
    for (int k=0;k<3;++k) {
        if (k) u.read(bridges.data()+(k-1)*d*d);
        Matrix left=trial,right=trial;
        double lv=0,rv=0;
        auto advance=[&](int t,Matrix& frame,bool reverse) {
            b.read(layers.data()+t*d*d);
            bool insert=!midpoint && k && t==mid-1;
            if (insert) lap.multiply(rotated,u,b);
            lap.multiply(q,insert?rotated:b,frame,reverse);
            lap.reduced_qr(q,a);
            frame=q;
            return lap.log_abs_det(a);
        };
        for (int t=0;t<(midpoint?mid:c.slices);++t) rv+=advance(t,right,false);
        if (midpoint) {
            for (int t=c.slices-1;t>=mid;--t) lv+=advance(t,left,true);
            if (k) {lap.multiply(q,u,right); right=q;}
        }
        lap.multiply(a,left,right,true);
        logs[k]=2*(rv+lv+lap.log_abs_det(a));
        if (k) logs[k]+=std::log(c.bridge_weight/2);
    }
    double m=std::max({logs[0],logs[1],logs[2]});
    double target=m+std::log(std::exp(logs[0]-m)+std::exp(logs[1]-m)+std::exp(logs[2]-m));
    out.sample("target",target);
    out.sample("weight",std::exp(logs[0]-target));
}

void replay(const char* input,const char* folder,const char* blas,bool promote,bool matrices) {
    check(std::fesetround(FE_TONEAREST)==0,"rounding mode");
    transport::blas.init(blas);
    auto in=read_arrays(input);
    auto c=configuration(in);
    if(promote)c.dd_threshold=0.;
    if (matrices) {
        check(c.n>=3 && c.bridge_weight>0.,"expected a bridged field with N >= 3");
    } else {
        check((c.n==8 || c.n==12) && c.g==1. && c.bridge_weight>0.,
              "expected N=8 or N=12 field with g=1 and a bridge");
    }
    const size_t n=c.n,d=2*n,L=c.slices,p=c.pairs.size(),r=c.relatives.size(),points=n*(2*n-1);
    auto fields=in.get<double>("fields",{L,size_t(c.width)});
    auto u=in.get<Z>("u_hat",{points,n});
    auto rho=in.get<double>("rho",{points});
    std::vector<Z> layers(L*d*d);
    check(dqcp_v2_layer(c.n,c.slices,fields.data(),c.width,reinterpret_cast<const double*>(u.data()),
                        rho.data(),c.g,c.dt,reinterpret_cast<double*>(layers.data()))==0,"layer failure");
    auto f=greens(c,layers);
    auto y=Observables(c,in).measure(f);
    Inputs out;
    transport::blas.dispatch([&](auto tag) {weights<decltype(tag)>(c,in,layers,out);});
    out.sample("condition",f.condition);
    out.sample("dd",uint8_t(f.promoted));
    out.sample("spread",f.spread);
    out.sample("projector_residual",f.projector_residual);
    out.sample("qr_residual",f.qr_residual);
    out.sample("refined",int32_t(y.refined));
    out.sample("energy",y.energy);
    out.sample("m2",y.m2);
    std::set<int> times;
    for (auto [a,b]:c.pairs) {times.insert(a); times.insert(b);}
    out.put("singlet_one",y.singlet_one,{times.size(),r});
    out.put("singlet_two",y.singlet_two,{p,r,r});
    out.put("spin",y.spin,{p,8});
    out.put("components",y.components,{p,22});
    if (matrices) {
        out.put("spin_one",y.spin_one,{times.size(),8});
        out.put("structure",y.structure,{3});
        out.put("greens",f.packed,{p,4,d,d});
    }
    for (size_t j=0;j<p;++j) {
        double norm2=0;
        for (size_t k=0;k<d*d;++k) norm2+=std::norm(f.packed[(4*j+2)*d*d+k]);
        out.sample("tensor_scale",norm2*norm2);
    }
    Journal tmp(folder,in,hash_file(input),blas,promote?"forced-quad":"fixed-field","spot");
    tmp.publish(out,0,1);
}
} // namespace

int main(int argc,char** argv) {
    try {
        const bool matrices=argc>=5 && std::string(argv[4])=="--matrices";
        const int next=matrices ? 5 : 4;
        const bool promote=argc==next+1 && std::string(argv[next])=="--promote";
        if (argc!=next && !promote)
            throw std::runtime_error("usage: spot INPUT.bin SCRATCH BLAS [--matrices] [--promote]");
        replay(argv[1],argv[2],argv[3],promote,matrices);
        return 0;
    } catch (const std::exception& e) {
        std::cerr << e.what() << '\n';
        return 1;
    }
}
