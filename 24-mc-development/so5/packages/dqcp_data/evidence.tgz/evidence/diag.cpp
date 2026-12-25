#include "sampler.cpp"
#include "io.hpp"
#include <iostream>
using namespace dqcp;

template<class I> void multiply(transport::Matrix& result,transport::Matrix& a,transport::Matrix& b,bool adjoint){
    I h=result.cols,w=result.rows,k=b.rows,lda=b.cols,ldb=a.cols;
    std::vector<Z> aa(a.a.size()),bb(b.a.size()),cc(result.a.size());
    a.write(aa.data());b.write(bb.data());
    if(adjoint)for(auto& z:aa)z=std::conj(z);
    char t=adjoint?'T':'N',no='N'; Z one=1.,zero=0.;
    transport::blas.call<0>(&no,&t,&h,&w,&k,&one,bb.data(),&lda,aa.data(),&ldb,&zero,cc.data(),&h,size_t(1),size_t(1));
    result.read(cc.data());
}
template<class I>void replay(const Inputs& in,const Config& c) {
    const size_t M=in.arrays.at("sweeps").shape[0],n=c.n,d=2*n,L=c.slices,mid=L/2;
    auto fields=in.get<double>("fields",{M,L,size_t(c.width)});
    auto u=in.get<Z>("u_hat",{n*(2*n-1),n});auto rho=in.get<double>("rho",{n*(2*n-1)});
    auto bridges=in.get<Z>("bridges",{2,d,d});
    auto logs=in.get<double>("log_components",{M,3});
    auto target=in.get<double>("target",{M});auto weights=in.get<double>("weight",{M});
    auto sweeps=in.get<int>("sweeps",{M});
    Branches b(c,bridges);
    std::vector<Z> a(L*d*d);
    transport::Lapack<I> lap(d,n);
    transport::Matrix r(d,n),l(d,n),ur(d,n),v(d,d),ov(n,n);
    for(size_t i=0;i<M;++i) {
        int rc=dqcp_v2_layer(n,L,fields.data()+i*L*c.width,c.width,reinterpret_cast<const double*>(u.data()),rho.data(),c.g,c.dt,reinterpret_cast<double*>(a.data()));
        check(!rc,"layer");
        auto fr=b.history(a.data(),mid),fl=b.history(b.reverse(a,L-mid).data(),L-mid);
        r.read(fr.frames.data()+mid*d*n);l.read(fl.frames.data()+(L-mid)*d*n);
        std::array<double,3> saved{logs[3*i],logs[3*i+1],logs[3*i+2]};
        auto x=b.mix(saved);
        std::cout<<sweeps[i]<<" saved "<<(x.target==target[i])<<(x.fraction==weights[i]);
        for(int mode=0;mode<4;++mode){
            std::array<double,3> t{};
            std::cout<<" "<<mode<<" ";
            for(size_t k=0;k<3;++k){
                if(k==0)ur=r;
                else{
                    v.read(bridges.data()+(k-1)*d*d);
                    if(mode&1)multiply<I>(ur,v,r,false);else lap.multiply(ur,v,r);
                }
                if(mode&2)multiply<I>(ov,l,ur,true);else lap.multiply(ov,l,ur,true);
                t[k]=2*(fr.volumes.back()+fl.volumes.back()+lap.log_abs_det(ov));
                std::cout<<(t[k]==saved[k]);
            }
            auto y=b.mix(t);
            std::cout<<":"<<(y.target==target[i])<<(y.fraction==weights[i]);
        }
        std::cout<<std::endl;
    }
}
int main(int,char** argv){
    auto in=read_arrays(argv[1]);auto c=configuration(in);
    transport::blas.init(argv[2]);
    transport::blas.dispatch([&](auto x){replay<decltype(x)>(in,c);});
}
