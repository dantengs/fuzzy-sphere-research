#pragma once
#include "engine.h"
#include "expm.hpp"
#include "measure.hpp"
namespace dq {
// Independent Gaussian fields for each active factor. Only N x N exponentials.
struct StrangWork {
    int n;
    const dq_extended_config *config;
    const double *bands;
    double coupling;
    Mat orbital, plus, minus, factor, temp;
    ExpmWork exp;
    StrangWork(int n, const double *bands, double g, const dq_extended_config *cfg)
        : n(n), config(cfg), bands(bands), coupling(g), orbital(n,n), plus(n,n), minus(n,n),
          factor(2*n,2*n), temp(2*n,2*n), exp(n) {
        need(cfg && cfg->propagator==1 && cfg->stage_channels && cfg->stages>0 && cfg->stages<=7 &&
             std::isfinite(cfg->dt) && cfg->dt>0 && std::isfinite(g) && g>=0 && g<=4,
             "invalid Strang configuration");
        const int order[]={0,1,2,3,2,1,0};
        const double couplings[]={1-g/4,-g/4,-g/4,g/4};
        int k=0;
        for(int c:order) if(couplings[c]!=0) {
            need(k<cfg->stages && cfg->stage_channels[k]==c,"invalid Strang stage order"); ++k;
        }
        need(k==cfg->stages,"invalid Strang stage count");
    }
    void apply(const double *fields, Mat &out) {
        out.identity();
        const double couplings[] = {1-coupling/4, -coupling/4, -coupling/4, coupling/4};
        for (int stage=0; stage<config->stages; ++stage) {
            const int channel=config->stage_channels[stage];
            need(channel>=0 && channel<4 && couplings[channel]!=0, "invalid Strang stage");
            const Z scale=std::sqrt(Z(-2*config->dt*(channel==3?1.:.5)*couplings[channel]));
            orbital.zero();
            int offset=0;
            const double *x=fields+size_t(stage)*n*n;
            for(int d=0;d<n;++d) {
                int width=n-d, parts=d?2:1;
                for(int j=0;j<width;++j) {
                    Z value=0;
                    for(int r=0;r<width;++r)
                        value += bands[(d*n+r)*n+j]*Z(x[offset+r*parts],d?x[offset+r*parts+1]:0.);
                    value *= d ? 1/std::sqrt(2.) : 1.;
                    orbital(j+d,j)=scale*value;
                    if(d) orbital(j,j+d)=scale*std::conj(value);
                }
                offset+=parts*width;
            }
            exp.apply(orbital,plus);
            if(channel==3) {
                for(int i=0;i<n;++i) for(int j=0;j<n;++j) minus(i,j)=std::conj(plus(j,i));
            } else if(channel) {
                for(auto &z:orbital.data) z=-z;
                exp.apply(orbital,minus);
            }
            factor.zero();
            for(int i=0;i<n;++i) for(int j=0;j<n;++j) {
                const Z p=plus(i,j), m=channel?minus(i,j):p;
                const Z a=(p+m)*.5, b=(p-m)*.5;
                factor(2*i,2*j)=channel==3?p:a;
                factor(2*i+1,2*j+1)=channel==3?m:a;
                if(channel==1) factor(2*i,2*j+1)=factor(2*i+1,2*j)=b;
                if(channel==2) { factor(2*i,2*j+1)=Z(0,-1)*b; factor(2*i+1,2*j)=Z(0,1)*b; }
            }
            gemm(temp,out,factor);
            out.data.swap(temp.data);
        }
    }
};
struct FssWork {
    int n, lmax;
    const double *bands;
    bool avg;
    Mat down, hu, hd, ju, jd, diff, a,b,c,d, ar, ar2, ar3, rr;
    FssWork(int n,const dq_extended_config &cfg,bool avg)
        : n(n),lmax(cfg.fss_lmax),bands(cfg.fss_bands),avg(avg), down(2*n,2*n),hu(down),hd(down),
          ju(down),jd(down),diff(down),a(down),b(down),c(down),d(down),ar(down),ar2(down),ar3(down),rr(down) {
        need(lmax>=0 && lmax<n && bands,"invalid FSS bands");
    }
    void band(Mat &out,const Mat &in,int ell,int m,bool trans) {
        out.zero(); const double *v=bands+(ell*(lmax+1)+m)*n;
        for(int j=0;j<n-m;++j) for(int s=0;s<2;++s) for(int col=0;col<2*n;++col)
            out(2*(trans?j:j+m)+s,col)=v[j]*in(2*(trans?j+m:j)+s,col);
    }
    Z bt(const Mat &in,int ell,int m,bool trans) {
        const double *v=bands+(ell*(lmax+1)+m)*n; Z z=0;
        for(int j=0;j<n-m;++j)for(int s=0;s<2;++s)
            z+=v[j]*in(2*(trans?j+m:j)+s,2*(trans?j:j+m)+s);
        return z;
    }
    void cumulants(const Mat &rho,double sign,std::array<Z,4>&k) {
        for(int i=0;i<2*n;++i)for(int j=0;j<2*n;++j) ar(i,j)=sign*signj(i)*rho(i,j);
        gemm(ar2,ar,ar); gemm(ar3,ar2,ar); gemm(rr,rho,rho);
        const Z t=trace(ar), r=trace(rho), t2=trace(ar2);
        k[0]+=t;
        k[1]+=r-t2;
        k[2]+=t-3.*trace2(ar,rho)+2.*trace(ar3);
        k[3]+=r-4.*t2-3.*trace(rr)+12.*trace2(ar2,rho)-6.*trace2(ar2,ar2);
    }
    void measure(const Mat &up,double *out) {
        for(int i=0;i<2*n;++i) for(int j=0;j<2*n;++j) {
            const double id=i==j?1.:0., sg=signj(i)*signj(j);
            down(i,j)=id-sg*std::conj(up(j,i));
            hu(i,j)=id-up(i,j); hd(i,j)=id-down(i,j);
            ju(i,j)=sg*hu(i,j); jd(i,j)=sg*hd(i,j);
            diff(i,j)=double(signj(i))*(up(i,j)-down(i,j));
        }
        int width=lmax+1;
        for(int ell=0;ell<=lmax;++ell) {
            double para=0,perp=0,curr=0;
            for(int m=0;m<=(avg?ell:0);++m) for(int tr=0;tr<=(m!=0);++tr) {
                band(a,ju,ell,m,!tr); band(b,jd,ell,m,!tr);
                band(c,up,ell,m,tr); band(d,down,ell,m,tr);
                para+=(bt(diff,ell,m,tr)*bt(diff,ell,m,!tr)+trace2(a,c)+trace2(b,d)).real();
                perp+=(trace2(b,c)+trace2(a,d)).real();
                band(a,hu,ell,m,!tr); band(b,hd,ell,m,!tr);
                curr+=(trace2(b,c)+trace2(a,d)).real();
            }
            const double norm=double(n)*n*(avg?2*ell+1:1);
            out[ell]=para/norm; out[width+ell]=perp/norm; out[2*width+ell]=curr/norm;
        }
        std::array<Z,4> k{}; cumulants(up,1.,k); cumulants(down,-1.,k);
        out[3*width]=(k[0]*k[0]*k[0]*k[0]+6.*k[0]*k[0]*k[1]+3.*k[1]*k[1]+4.*k[0]*k[2]+k[3]).real()/std::pow(double(n),4);
        for(int i=0;i<3*width+1;++i) need(std::isfinite(out[i]),"nonfinite FSS observable");
    }
};
}
