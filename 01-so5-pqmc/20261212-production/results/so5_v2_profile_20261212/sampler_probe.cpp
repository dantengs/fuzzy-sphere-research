// Isolated cost and reproducibility probe for the Stage-1 Gaussian sampler.
// No RNG here. Caller builds proposals from the original NumPy generators.
#include "blas_lapack.hpp"
#include <cstdio>
using namespace dq;
using std::vector;
extern "C" int start_probe(const char *lib) {
    try { blas.init(lib); return 0; }
    catch(const std::exception &e) { std::fprintf(stderr,"%s\n",e.what()); return 1; }
}
namespace {
// The input and output arrays use NumPy's row-major layout; internal QR uses LAPACK.
void read_matrix(Mat &dst, const Z *x) {
    for(int j=0;j<dst.cols;++j) for(int i=0;i<dst.rows;++i)
        dst(i,j)=x[i*dst.cols+j];
}
void write_matrix(Z *x, const Mat &src) {
    for(int i=0;i<src.rows;++i) for(int j=0;j<src.cols;++j)
        x[i*src.cols+j]=src(i,j);
}
void reduced_qr(Mat &q,Mat &r) {
    finite(q);
    blas.dispatch([&](auto tag){
        using I=decltype(tag);
        I m=q.rows, n=q.cols, info=0;
        auto &ws=scratch<I>;
        auto &t=ws.tau;
        auto &w=ws.complex;
        t.resize(n);
        if(ws.qr_rows!=m || ws.qr_cols!=n) {
            I query=-1;
            Z a,b;
            blas.call(1,&m,&n,q.ptr(),&m,t.data(),&a,&query,&info);
            need(info==0,"QR workspace");
            blas.call(2,&m,&n,&n,q.ptr(),&m,t.data(),&b,&query,&info);
            need(info==0,"Q workspace");
            ws.qr_rows=m; ws.qr_cols=n;
            ws.qr_work=static_cast<I>(std::max(a.real(),b.real()));
        }
        I len=ws.qr_work;
        if(w.size()<size_t(len)) w.resize(len);
        blas.call(1,&m,&n,q.ptr(),&m,t.data(),w.data(),&len,&info);
        need(info==0,"QR failed");
        r.zero();
        for(int j=0;j<n;++j) for(int i=0;i<=j;++i) r(i,j)=q(i,j);
        blas.call(2,&m,&n,&n,q.ptr(),&m,t.data(),w.data(),&len,&info);
        need(info==0,"Q failed");
    });
}
struct Transport {
    int n,d;
    double limit, tol;
    Mat raw, r, check, overlap, test;
    vector<double> s;
    double worst=1.,res=0.;
    Transport(int n_,double max_cond,double residual):n(n_),d(2*n),limit(max_cond),tol(residual),
        raw(d,n),r(n,n),check(d,n),overlap(n,n),test(n,n),s(n){}
    void gate(const Mat &a,double floor) {
        test=a;
        spectrum_into(test,s);
        need(s.back()>floor,"overlap or QR singular");
        double c=s.front()/s.back();
        need(std::isfinite(c) && c<=limit,"condition");
        worst=std::max(worst,c);
    }
    double advance(const Mat &a,const Mat &q,Mat &out,double vol,bool history,Z *upper=nullptr) {
        gemm(raw,a,q);
        out=raw;
        reduced_qr(out,r);
        gate(r,0.);
        gemm(check,out,r);
        for(size_t j=0;j<check.data.size();j++) check.data[j]-=raw.data[j];
        double scale=std::max(frob(raw),history?std::numeric_limits<double>::min():1.);
        double relative=frob(check)/scale;
        need(std::isfinite(scale) && std::isfinite(relative) && relative<=tol,"residual");
        res=std::max(res,relative);
        if(upper) write_matrix(upper,r);
        double v=vol+factor_solve(r,nullptr);
        need(std::isfinite(v),"volume");
        return v;
    }
    double weight(const Mat &left,const Mat &q,double v,double lv) {
        gemm(overlap,left,q,'C');
        gate(overlap,64*d*eps);
        double value=2*(v+lv+factor_solve(overlap,nullptr));
        need(std::isfinite(value),"overlap log");
        return value;
    }
};
struct Mixture { double target, reweight; };
Mixture mix(double bare,double x,double y,double delta) {
    x+=delta; y+=delta;
    double M=std::max({bare,x,y});
    double t=M+std::log(std::exp(bare-M)+std::exp(x-M)+std::exp(y-M));
    double w=std::exp(bare-t);
    need(std::isfinite(t) && w>0 && w<=1+1e-13,"mixture");
    return {t,std::min(w,1.)};
}
}
extern "C" int history(int n,int L,int B,double cond,double tol,const Z *layers,Z *frames,
                        double *vols,Z *upper,double *diag) {
    try {
        Transport op(n,cond,tol);
        int d=2*n;
        Mat a(d,d),q(d,n),next(d,n);
        for(int c=0;c<B;++c) {
            read_matrix(q,frames+c*d*n);
            for(int t=0;t<L;++t) {
                int k=t*B+c;
                read_matrix(a,layers+k*d*d);
                vols[k+B]=op.advance(a,q,next,vols[k],true,upper?upper+k*n*n:nullptr);
                write_matrix(frames+(k+B)*d*n,next);
                std::swap(q,next);
            }
        }
        diag[0]=op.worst; diag[1]=op.res;
        return 0;
    } catch(const std::exception &e) { std::fprintf(stderr,"history: %s\n",e.what()); return 1; }
}
extern "C" int local_pass(int n,int L,int B,double cond,double delta,
          const Z *old,const Z *proposal,const Z *trial,const Z *rotations,
          const Z *b0,const Z *b1,const Z *b2,const double *l0,const double *l1,const double *l2,
          const double *logu,unsigned char *accept,double *targets,double *weights,double *margin) {
    try {
        int d=2*n;
        Transport op(n,cond,1e-11);
        Mat a(d,d),an(d,d),ra(d,d),rn(d,d),u(d,d),left(d,n);
        vector<Mat> q(3,Mat(d,n)),qo(q),qn(q);
        const Z *backs[3]={b0,b1,b2};
        const double *logs[3]={l0,l1,l2};
        for(int c=0;c<B;++c) {
            double v[3]={},vo[3],vn[3],wo[3],wn[3];
            for(auto &frame:q) read_matrix(frame,trial+c*d*n);
            for(int t=0;t<L;++t) {
                int i=t*B+c,j=(L-1-t)*B+c;
                read_matrix(a,old+i*d*d);
                read_matrix(an,proposal+i*d*d);
                for(int k=0;k<3;++k) {
                    if(k && t<L/2-1) {
                        qo[k]=qo[0]; qn[k]=qn[0]; vo[k]=vo[0]; vn[k]=vn[0];
                    } else {
                        bool special=k && t==L/2-1;
                        if(special) {
                            read_matrix(u,rotations+(k-1)*d*d);
                            gemm(ra,u,a); gemm(rn,u,an);
                        }
                        vo[k]=op.advance(special?ra:a,q[k],qo[k],v[k],false);
                        vn[k]=op.advance(special?rn:an,q[k],qn[k],v[k],false);
                    }
                    read_matrix(left,backs[k]+j*d*n);
                    wo[k]=op.weight(left,qo[k],vo[k],logs[k][j]);
                    wn[k]=op.weight(left,qn[k],vn[k],logs[k][j]);
                }
                auto o=mix(wo[0],wo[1],wo[2],delta), p=mix(wn[0],wn[1],wn[2],delta);
                double ratio=p.target-o.target;
                margin[i]=std::abs(logu[i]-ratio);
                // Stop the experiment on an ambiguous decision, never skip a move.
                need(margin[i]>64*eps*L*(1.+std::abs(o.target)+std::abs(p.target)),"near MH threshold");
                bool take=logu[i]<ratio;
                accept[i]=take;
                for(int k=0;k<3;++k){
                    std::swap(q[k],take?qn[k]:qo[k]);
                    v[k]=take?vn[k]:vo[k];
                }
                targets[i]=take?p.target:o.target;
                weights[i]=take?p.reweight:o.reweight;
            }
        }
        return 0;
    } catch(const std::exception &e) { std::fprintf(stderr,"sweep: %s\n",e.what()); return 1; }
}
