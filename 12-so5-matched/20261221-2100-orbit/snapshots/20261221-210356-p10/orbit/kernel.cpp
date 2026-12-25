// Exact conditional reweighting over the cyclic group of complete auxiliary-field slices.
// No time translation assumption about the physical projected correlator is made.
#include "io.hpp"
#include "observables.hpp"
#include "layer_guard.hpp"
#include <cstdio>
#include <iostream>
#include <cfenv>
#include <numeric>

extern "C" int dqcp_v2_layer(int,int,const double*,size_t,const double*,const double*,double,double,double*) noexcept;
using namespace dqcp;
using transport::Matrix;
using Path=std::vector<Z>;
using Pair=std::pair<double,double>;

template<class I> struct Worker {
    Config c,small;
    int d,n,dd,L,m,edge,stride,outer;
    transport::Lapack<I> lap;
    Matrix b,x,r,trial,u,ov;
    Path bridges,y;
    Observables measure;
    Worker(Config C,const Inputs &in,int stride_):c(C),small(c),d(2*c.n),n(c.n),dd(d*d),L(c.slices),m(L/2),
        edge(c.pairs.back().first),stride(stride_),outer((edge+stride-1)/stride),
        lap(d,n),b(d,d),x(d,n),r(n,n),trial(d,n),u(d,d),ov(n,n),
        bridges(in.get<Z>("bridges",{2,size_t(d),size_t(d)})),measure(c,in) {
        check(L%2==0 && edge>0 && c.bridge_weight>0,"expected centered geometry and bridge");
        for (int j=0;j<n;++j)trial(2*j,j)=1.;
        small.slices-=2*(edge-outer);
        for(auto& p:small.pairs) {
            check(p.first+p.second==L && p.first>=edge,"wrong pair order");
            p.first-=edge-outer;p.second-=edge-outer;
        }
        y.resize(size_t(small.slices)*dd);
    }
    // QR with one common pair of endpoint frames. Each branch is inserted at its own physical midpoint.
    Pair weight(const Path& v,int steps) {
        Matrix left=trial,right=trial;
        double sum=0.;
        auto forward=[&](int i,Matrix& q,bool reverse) {
            b.read(v.data()+size_t(i)*dd);
            lap.multiply(x,b,q,reverse);
            lap.reduced_qr(x,r);q=x;
            sum+=lap.log_abs_det(r);
        };
        for(int i=0;i<steps/2;++i) {
            forward(i,right,false);
            forward(steps-1-i,left,true);
        }
        double logw[3];
        for(int i=0;i<3;++i) {
            if (i) {
                u.read(bridges.data()+size_t(i-1)*dd);
                lap.multiply(x,u,right);
            }
            lap.multiply(ov,left,i?x:right,true);
            logw[i]=2.*(sum+lap.log_abs_det(ov))+(i?std::log(c.bridge_weight/2.):0.);
        }
        const double max=*std::max_element(logw,logw+3);
        double z=0.;
        for(double a:logw)z+=std::exp(a-max);
        check(std::isfinite(max+z)&&z>=1.,"bad weight");
        return {max+std::log(z),logw[0]};
    }
    Path precompute(const Path& v) {
        if(stride==1)return v;
        Path out(v.size()),tmp(dd);
        for(int i=0;i<L;++i){
            Z* dst=out.data()+size_t(i)*dd;
            std::copy_n(v.data()+size_t(i)*dd,dd,dst);
            for(int j=1;j<stride;++j) {
                layer::gemm(I(d),I(d),I(d),v.data()+size_t((i+j)%L)*dd,dst,tmp.data());
                std::copy_n(tmp.data(),dd,dst);
            }
        }
        return out;
    }
    // Block only outside the outermost insertions. Reverse the blocking pattern on the far side.
    void rotate(const Path& v,const Path& coarse,int off) {
        Path tmp(dd);
        int j=0,k=0;
        while(j<L) {
            int width=(j<edge?std::min(stride,edge-j):
                      (j<L-edge?1:((j==L-edge && edge%stride)?edge%stride:stride)));
            int loc=(j+off)%L;
            Z* dst=y.data()+size_t(k)*dd;
            if(width==stride)std::copy_n(coarse.data()+size_t(loc)*dd,dd,dst);
            else {
                std::copy_n(v.data()+size_t(loc)*dd,dd,dst);
                for(int h=1;h<width;++h){
                    layer::gemm(I(d),I(d),I(d),v.data()+size_t((loc+h)%L)*dd,dst,tmp.data());
                    std::copy_n(tmp.data(),dd,dst);
                }
            }
            ++k;j+=width;
        }
        check(k==small.slices&&j==L,"shift mismatch");
    }
    static void send(const void* p,size_t bytes){
        if(std::fwrite(p,1,bytes,stdout)!=bytes)throw std::runtime_error("output stream failed");
    }
    void evaluate(const Path& v,int shifts){
        layer::verify(c,v);
        Path compressed=precompute(v);
        check(shifts>0 && L%shifts==0,"not a subgroup");
        for(int j=0;j<shifts;++j){
            rotate(v,compressed,j*(L/shifts));
            auto w=weight(y,small.slices);
            auto g=greens(small,y);
            auto z=measure.measure(g);
            double prefix[]={w.first,w.second,g.condition,g.spread,double(g.promoted)};
            send(prefix,sizeof(prefix));send(&z.energy,sizeof(Z));
            for(const Path* p:{&z.singlet_one,&z.singlet_two,&z.spin})send(p->data(),p->size()*sizeof(Z));
        }
    }
};

int main(int argc,char**argv) try {
    if(argc!=6)throw std::runtime_error("usage: orbit INPUT BLAS NSHIFT BLOCK N");
    check(std::fesetround(FE_TONEAREST)==0,"rounding mode");
    transport::blas.init(argv[2]);
    auto in=read_arrays(argv[1]);
    Config c=configuration(in);
    int shifts=std::stoi(argv[3]),stride=std::stoi(argv[4]),samples=std::stoi(argv[5]);
    check(stride>0 && stride<=16 && c.n>=3 && samples>=1,"unsupported controls");
    const size_t points=c.n*(2*c.n-1);
    auto u=in.get<Z>("u_hat",{points,size_t(c.n)});
    auto rho=in.get<double>("rho",{points});
    std::vector<double> fields(c.slices*c.width);
    Path v(size_t(c.slices)*4*c.n*c.n);
    transport::blas.dispatch([&](auto tag) {
        Worker<decltype(tag)> worker(c,in,stride);
        for(int j=0;j<samples;++j){
            check(std::fread(fields.data(),sizeof(double),fields.size(),stdin)==fields.size(),"short input");
            check(dqcp_v2_layer(c.n,c.slices,fields.data(),c.width,reinterpret_cast<const double*>(u.data()),
                rho.data(),c.g,c.dt,reinterpret_cast<double*>(v.data()))==0,"layer computation failed");
            worker.evaluate(v,shifts);
        }
    });
    check(std::fgetc(stdin)==EOF && std::fflush(stdout)==0,"unexpected input length or output error");
    return 0;
} catch (const std::exception& e) {
    std::cerr<<e.what()<<"\n";return 1;
}
