// Replay one original 200-slice field at its original origin. No new random
// numbers, orbit averaging, endpoint compression or modified time evolution.
#include "io.hpp"
#include "observables.hpp"
#include "layer_guard.hpp"
#include <cfenv>
#include <cstdio>
#include <iostream>
#include <set>

extern "C" int dqcp_v2_layer(int,int,const double*,size_t,const double*,
                             const double*,double,double,double*) noexcept;
using namespace dqcp;
using transport::Matrix;
using Path = std::vector<Z>;

template<class I>
std::pair<double,double> bridge_logs(const Config& c, const Inputs& in, const Path& layers) {
    const int n=c.n, d=2*n, dd=d*d;
    const auto bridges=in.get<Z>("bridges",{2,size_t(d),size_t(d)});
    transport::Lapack<I> lap(d,n);
    Matrix b(d,d), x(d,n), r(n,n), l(d,n), q(d,n), ov(n,n);
    for (int j=0; j<n; ++j) l(2*j,j)=q(2*j,j)=1.;
    double volume=0.;
    auto advance=[&](int i, Matrix& frame, bool reverse) {
        b.read(layers.data()+size_t(i)*dd);
        lap.multiply(x,b,frame,reverse);
        lap.reduced_qr(x,r);
        frame=x;
        volume+=lap.log_abs_det(r);
    };
    for (int i=0; i<c.slices/2; ++i) {
        advance(i,q,false);
        advance(c.slices-1-i,l,true);
    }
    double logs[3];
    for (int h=0; h<3; ++h) {
        if (h) {
            b.read(bridges.data()+size_t(h-1)*dd);
            lap.multiply(x,b,q);
        }
        lap.multiply(ov,l,h ? x : q,true);
        logs[h]=2*(volume+lap.log_abs_det(ov)) + (h ? std::log(c.bridge_weight/2.) : 0.);
    }
    const double peak=*std::max_element(logs,logs+3);
    double sum=0.;
    for (double a : logs) sum+=std::exp(a-peak);
    check(std::isfinite(peak+sum) && sum>=1.,"invalid bridge weight");
    return {peak+std::log(sum),logs[0]};
}

template<class T>
void write_buffer(const T* data, size_t count) {
    check(std::fwrite(data,sizeof(T),count,stdout)==count,"output stream failure");
}

int main(int argc, char** argv) try {
    check(argc==3,"usage: fixed_driver INPUT BLAS");
    check(std::fesetround(FE_TONEAREST)==0,"rounding mode");
    transport::blas.init(argv[2]);
    const auto in=read_arrays(argv[1]);
    Config c=configuration(in);
    check(c.n==5 && c.slices==200 && c.dt==0.04 && c.g==1. &&
          c.relatives==std::vector<int>({0,2,4}) && c.bridge_weight==.25,
          "unexpected chain geometry");
    check(c.pairs.size()==12,"unexpected original pair count");
    std::set<std::pair<int,int>> pairs;
    for (int j=0; j<12; ++j) {
        auto [a,b]=c.pairs[j];
        check(a==100-j && b==100+j,"wrong original insertion order");
        for (int u : {0,8})
            for (int v : {0,8}) pairs.emplace(a-v,b+u);
    }
    check(pairs.size()==44,"pair deduplication failed");
    for (auto [a,b] : pairs)
        check(pairs.count({c.slices-b,c.slices-a})==1,"unpaired time reflection");
    c.pairs.assign(pairs.begin(),pairs.end());
    const size_t points=c.n*(2*c.n-1);
    const auto orbital=in.get<Z>("u_hat",{points,size_t(c.n)});
    const auto rho=in.get<double>("rho",{points});
    std::vector<double> fields(c.slices*c.width);
    check(std::fread(fields.data(),sizeof(double),fields.size(),stdin)==fields.size()
          && std::fgetc(stdin)==EOF,"expected exactly one path");
    Path layers(size_t(c.slices)*4*c.n*c.n);
    check(dqcp_v2_layer(c.n,c.slices,fields.data(),c.width,
                        reinterpret_cast<const double*>(orbital.data()),rho.data(),c.g,c.dt,
                        reinterpret_cast<double*>(layers.data()))==0,"propagator failure");
    layer::verify(c,layers);
    std::pair<double,double> logs;
    transport::blas.dispatch([&](auto tag) { logs=bridge_logs<decltype(tag)>(c,in,layers); });
    const auto g=greens(c,layers);
    const auto z=Observables(c,in).measure(g);
    const double meta[]={logs.first,logs.second,g.condition,g.spread,double(g.promoted)};
    write_buffer(meta,5);
    for (const auto* item : {&z.singlet_one,&z.singlet_two,&z.spin})
        write_buffer(item->data(),item->size());
    check(std::fflush(stdout)==0,"output flush failed");
    return 0;
} catch (const std::exception& e) {
    std::cerr << e.what() << "\n";
    return 1;
}
