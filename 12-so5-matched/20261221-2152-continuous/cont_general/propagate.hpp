#pragma once
#include "basis.hpp"

// Store unit vectors and log amplitudes. Reductions use a fixed partition
// irrespective of thread count. All real bra-ket products conjugate the bra.
inline double dot(const Vec &u,const Vec &v) {
    insist(u.size()==v.size(),"dot extent");
    constexpr int block=2048;
    int n=int(u.size()),m=(n+block-1)/block;
    Vec part(m);
    #pragma omp parallel for schedule(static)
    for (int k=0;k<m;k++) {
        double s=0;
        #pragma omp simd reduction(+:s)
        for (int i=k*block;i<min((k+1)*block,n);i++) s+=u[i]*v[i];
        part[k]=s;
    }
    long double sum=0;
    for (double t:part) sum+=t;
    insist(isfinite(sum),"invalid dot product");
    return double(sum);
}
inline double norm2(const Vec &x) {return sqrt(dot(x,x));}
inline void mul(Vec &x,double a) {
    #pragma omp parallel for simd schedule(static)
    for (int i=0;i<int(x.size());i++) x[i]*=a;
}
inline void axpy(Vec &y,double a,const Vec &x) {
    insist(y.size()==x.size(),"axpy extent");
    #pragma omp parallel for simd schedule(static)
    for (int i=0;i<int(x.size());i++) y[i]+=a*x[i];
}
struct Ket {
    Vec x;
    long double logamp=0;
    void normalize() {
        double r=norm2(x);
        insist(r>0 && isfinite(r),"invalid ket");
        mul(x,1/r);
        logamp+=logl(r);
    }
};
struct Stats {
    int actions=0,mv=0,worst_m=0;
    double worst_rel=0;
};
struct Policy {
    int stride;
    double tol;
    int ticks;
    bool split_short;
    Stats stats{};
};
inline constexpr double step=.04;

struct ExpProjection { Vec coeff; long double logamp; double err; };
// D alternates signs.  A = [-D T D,0; e_m^t,0] + cI has no negative
// entries.  The last element of exp(tA)e1 divided by exp(tc) is exactly
// the integral from 0 to t of |(exp(-sT)e1)_m|. No Ritz labels or shifts
// from spectrum data are computed. The uniform shift cancels in err.
inline ExpProjection tridiagonal(const Vec &a,const Vec &b,long double t) {
    int m=int(a.size());
    using L=long double;
    L c=max(0.,*max_element(a.begin(),a.end()));
    L bound=t*(c+1);
    for (int i=0;i<m;i++)
        bound=max(bound,t*(c-a[i]+(i?b[i-1]:0)+(i+1<m?b[i]:0)));
    vector<L> w(m+1),sum(m+1),u(m+1);
    w[0]=sum[0]=1;
    for (int k=1;;k++) {
        insist(k<2048,"positive Taylor series did not converge");
        for (int i=0;i<m;i++)
            u[i]=t*((c-a[i])*w[i]+(i?b[i-1]*w[i-1]:0)+(i+1<m?b[i]*w[i+1]:0))/k;
        u[m]=t*(w[m-1]+c*w[m])/k;
        L tm=0;
        for (int i=0;i<=m;i++) { sum[i]+=u[i]; tm=max(tm,u[i]); }
        w.swap(u);
        // Geometric upper estimate from ||tA||_infty, first component >=1.
        if (k>=m && k+1>bound && tm*bound/(k+1-bound)<1e-27L) break;
    }
    L s=0;
    for (int i=0;i<m;i++) s+=sum[i]*sum[i];
    s=sqrtl(s);
    insist(isfinite(s) && s>=1 && isfinite(sum[m]),"projected exponential");
    Vec x(m);
    for (int i=0;i<m;i++) x[i]=(i%2?-1:1)*double(sum[i]/s);
    return {move(x),logl(s)-t*c,double(b.back()*sum[m]/s)};
}

// Hermitian Lanczos residual for H >= 0 bounds absolute truncation by
// beta_m * integral(last component). Test relative to propagated norm.
// This controls truncation in exact arithmetic, not floating point drift.
inline void segment(Ket &v,const CSR &h,double t,Policy &p) {
    vector<Vec> q;
    q.push_back(move(v.x));
    Vec a,b;
    for (int j=0;j<128;j++) {
        auto w=h(q[j]); p.stats.mv++;
        if (j) axpy(w,-b[j-1],q[j-1]);
        double d=dot(q[j],w);
        axpy(w,-d,q[j]);
        double beta=norm2(w);
        a.push_back(d); b.push_back(beta);
        int m=j+1;
        if (m%p.stride==0 || beta<1e-13 || m==128) {
            auto z=tridiagonal(a,b,t);
            if (z.err<=p.tol) {
                Vec y(q[0].size());
                for (int l=0;l<m;l++) axpy(y,z.coeff[l],q[l]);
                double scale=norm2(y);
                insist(abs(scale-1)<5e-11 && z.err<=p.tol*scale,"Krylov norm mismatch");
                mul(y,1/scale);
                v.x=move(y); v.logamp+=z.logamp+logl(scale);
                insist(isfinite(v.logamp),"invalid propagation scale");
                p.stats.actions++; p.stats.worst_m=max(p.stats.worst_m,m);
                p.stats.worst_rel=max(p.stats.worst_rel,z.err/scale);
                return;
            }
        }
        insist(beta>0 && isfinite(beta),"Lanczos breakdown");
        mul(w,1/beta); q.push_back(move(w));
    }
    throw runtime_error("Lanczos truncation limit");
}
inline void propagate(Ket &v,const CSR &h,int ticks,Policy &p) {
    if (!ticks) return;
    int pieces=max(p.split_short?2:1,(ticks+p.ticks-1)/p.ticks);
    double dt=step*ticks/pieces;
    for (int j=0;j<pieces;j++) segment(v,h,dt,p);
}
