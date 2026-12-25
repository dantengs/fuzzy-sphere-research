// Half-filled J-pseudo-unitary projector Green functions. The ordinary route
// follows v2's shared QR histories and LAPACK triangular solves. Ill-conditioned
// paths get a second, independent transport on the supplied binary64 layers.
#include "greens.hpp"
#include "layer_guard.hpp"
#include <quadmath.h>
#include <utility>

extern "C" int dqcp_v2_history(int,int,int,int,double,double,const transport::Z*,
                              transport::Z*,double*,transport::Z*,double*) noexcept;
extern "C" const char* dqcp_v2_transport_error() noexcept;

namespace dqcp {
namespace {
using transport::require;
using transport::blas;
using transport::Matrix;
using Dense = std::vector<Z>;
constexpr double eps = std::numeric_limits<double>::epsilon();

using layer::sign;
using layer::norm;
using layer::gemm;

// Store pair indices grouped by end and descending start. The output always
// follows the original input order, including repeated queries.
using Schedule = std::vector<std::vector<std::pair<int,size_t>>>;

struct Path {
    const Config& cfg;
    int n,d,L;
    size_t dd,dn;
    Schedule ends;
    Dense density;
    Greens result;
    explicit Path(const Config& c)
        : cfg(c), n(c.n), d(2*n), L(c.slices), dd(size_t(d)*d), dn(size_t(d)*n),
          ends(L+1), density((L+1)*dd) {
        for (size_t p=0; p<c.pairs.size(); ++p) {
            auto [a,b]=c.pairs[p];
            require(0<=a && a<=b && b<=L,"invalid Green endpoint");
            ends[b].emplace_back(a,p);
        }
        for (auto& v:ends) std::sort(v.rbegin(), v.rend());
        result.packed.resize(c.pairs.size()*4*dd);
    }
    Z* cut(int t) { return density.data()+t*dd; }
    Z* output(size_t p,int slot) { return result.packed.data()+(4*p+slot)*dd; }

    void scatter() {
        for (size_t p=0; p<cfg.pairs.size(); ++p) {
            auto [a,b]=cfg.pairs[p];
            std::copy_n(cut(b),dd,output(p,0));
            std::copy_n(cut(a),dd,output(p,1));
        }
        result.middle.assign(cut(L/2),cut(L/2)+dd);
    }
};

struct History {
    Dense frames, upper;
    std::vector<double> vol;
    History(Path& p,const Dense& layers,const Dense& trial,bool forward)
        : frames((p.L+1)*p.dn), upper(forward?size_t(p.L)*p.n*p.n:0), vol(p.L+1) {
        std::copy(trial.begin(),trial.end(),frames.begin());
        double diag[2]{};
        int status=dqcp_v2_history(p.d,p.n,p.L,1,p.cfg.max_condition,p.cfg.max_residual,
                                   layers.data(),frames.data(),vol.data(),forward?upper.data():nullptr,diag);
        if (status) throw std::runtime_error(std::string("Green QR history: ")+dqcp_v2_transport_error());
        p.result.qr_residual=std::max(p.result.qr_residual,diag[1]);
    }
};

// Use the same complete QR and column ordering as np.linalg.qr(T, mode='complete').
// In particular the resulting complementary columns need not be sorted.
template<class I>
Dense dual_trial(const Dense& trial,I d,I n) {
    Matrix q(d,d);
    for (I i=0;i<d;++i)
        for (I j=0;j<n;++j) q(i,j)=trial[i*n+j];
    Dense tau(n),work(d),out(trial.size());
    I info=0;
    blas.call<1>(&d,&n,q.data(),&d,tau.data(),work.data(),&d,&info);
    require(info==0,"complete trial QR failed");
    blas.call<2>(&d,&d,&n,q.data(),&d,tau.data(),work.data(),&d,&info);
    require(info==0,"complete complementary basis failed");
    for (I i=0;i<d;++i)
        for (I j=0;j<n;++j) out[i*n+j]=sign(i)*q(i,n+j);
    return out;
}

// For endpoint b, solve (L_b^H Q_b) X_b = L_b^H.  Since B_a Q_a = Q_{a+1} R_a,
// H(a,b) = Q_a R_a^{-1} ... R_{b-1}^{-1} X_b.  D(b) = Q_b X_b.
// The second pass gives G(b,a) = J H_dual(a,b)^H J.
template<class I>
void ordinary(Path& p,const Dense& layers) {
    const auto& c=p.cfg;
    I d=p.d, n=p.n, info=0;
    Dense trial(p.dn), reversed(layers.size()), temp(p.dd), check(p.dd);
    for (I j=0;j<n;++j) trial[2*j*n+j]=1.;
    for (int s=0;s<p.L;++s) {
        const Z* b=layers.data()+s*p.dd;
        Z* bh=reversed.data()+(p.L-s-1)*p.dd;
        for (I i=0;i<d;++i)
            for (I j=0;j<d;++j) bh[j*d+i]=std::conj(b[i*d+j]);
    }

    transport::Lapack<I> lapack(d,n);
    Matrix ov(n,n), rhs(n,d), r(n,n);
    Dense x(p.dn);
    std::vector<I> piv(n);
    double low=std::numeric_limits<double>::infinity(), high=-low;
    for (bool dual : {false,true}) {
        if (dual) trial=dual_trial(trial,d,n);
        History right(p,layers,trial,true), left(p,reversed,trial,false);
        for (int b=0;b<=p.L;++b) {
            if (dual && p.ends[b].empty()) continue;
            const Z* l=left.frames.data()+(p.L-b)*p.dn;
            const Z* q=right.frames.data()+b*p.dn;
            gemm(n,d,n,l,q,temp.data(),true);
            ov.read(temp.data());
            double cond=lapack.condition(ov,64*d*eps,c.max_condition);
            p.result.condition=std::max(p.result.condition,cond);
            for (I j=0;j<d;++j)
                for (I i=0;i<n;++i) rhs(i,j)=std::conj(l[j*n+i]);
            blas.call<5>(&n,&d,ov.data(),&n,piv.data(),rhs.data(),&n,&info);
            require(info==0,"Green endpoint solve failed");
            rhs.check();
            if (!dual) {
                double logdet=0;
                for (I i=0;i<n;++i) logdet+=std::log(std::abs(ov(i,i)));
                double volume=right.vol[b]+left.vol[p.L-b]+logdet;
                require(std::isfinite(volume),"nonfinite cut log volume");
                low=std::min(low,volume);
                high=std::max(high,volume);
                rhs.write(x.data());
                Z* rho=p.cut(b);
                gemm(d,n,d,q,x.data(),rho);
                gemm(d,d,d,rho,rho,check.data());
                for (size_t j=0;j<p.dd;++j) check[j]-=rho[j];
                double residual=norm(check.data(),p.dd)/std::max(1.,norm(rho,p.dd));
                if (!std::isfinite(residual)) residual=std::numeric_limits<double>::infinity();
                p.result.projector_residual=std::max(p.result.projector_residual,residual);
            }
            int cut=b;
            for (auto [start,id] : p.ends[b]) {
                while (cut>start) {
                    --cut;
                    r.read(right.upper.data()+size_t(cut)*n*n);
                    char upper='U',no='N';
                    blas.call<6>(&upper,&no,&no,&n,&d,r.data(),&n,rhs.data(),&n,&info,
                                 size_t(1),size_t(1),size_t(1));
                    require(info==0,"Green interval triangular solve failed");
                }
                rhs.write(x.data());
                gemm(d,n,d,right.frames.data()+start*p.dn,x.data(),temp.data());
                require(std::isfinite(norm(temp.data(),p.dd)),"nonfinite Green block");
                Z* out=p.output(id,dual?2:3);
                if (dual) {
                    for (I i=0;i<d;++i)
                        for (I j=0;j<d;++j) out[i*d+j]=sign(i)*sign(j)*std::conj(temp[j*d+i]);
                } else std::copy(temp.begin(),temp.end(),out);
            }
        }
    }
    p.result.spread=high-low;
}

// The layers have already been rounded to complex128. On promotion use a
// 113-bit significand throughout the new transport. In particular compute
// (B^{-1})^H explicitly for the complementary path: J B J is only an
// approximation for the supplied rounded B, even if B^H J B passes its gate.
using Real = __float128;
using Wide = std::complex<Real>;
using QMat = std::vector<Wide>;
static_assert(FLT128_MANT_DIG>=113, "requires IEEE binary128");
Real squared(Wide v) { return v.real()*v.real()+v.imag()*v.imag(); }

QMat widen(const Z* p,size_t len) {
    QMat out(len);
    for (size_t i=0;i<len;++i) out[i]=Wide(p[i].real(),p[i].imag());
    return out;
}

void narrow(const QMat& in,Z* out) {
    for (size_t i=0;i<in.size();++i) out[i]=Z(double(in[i].real()),double(in[i].imag()));
    require(std::isfinite(norm(out,in.size())),"nonfinite refined Green matrix");
}

QMat adj(const QMat& a,int m,int n) {
    QMat t(a.size());
    for (int i=0;i<m;++i)
        for (int j=0;j<n;++j) t[j*m+i]=std::conj(a[i*n+j]);
    return t;
}

QMat product(const QMat& a,const QMat& b,int m,int k,int n) {
    QMat out(size_t(m)*n);
    for (int i=0;i<m;++i)
        for (int l=0;l<k;++l)
            for (int j=0;j<n;++j) out[i*n+j]+=a[i*k+l]*b[l*n+j];
    return out;
}

// Gauss-Jordan with partial pivoting, X <- A^{-1} X. Return log|det A|.
Real solve(QMat a,QMat& x,int n,int m) {
    Real logabs=0;
    for (int k=0;k<n;++k) {
        int pivot=k;
        for (int i=k+1;i<n;++i)
            if (squared(a[i*n+k])>squared(a[pivot*n+k])) pivot=i;
        if (pivot!=k) {
            for (int j=k;j<n;++j) std::swap(a[k*n+j],a[pivot*n+j]);
            for (int j=0;j<m;++j) std::swap(x[k*m+j],x[pivot*m+j]);
        }
        const Real den=squared(a[k*n+k]);
        require(finiteq(den) && den>0,"singular refined solve");
        logabs+=logq(den)/2;
        Wide inv=std::conj(a[k*n+k])/den;
        for (int j=k+1;j<n;++j) a[k*n+j]*=inv;
        for (int j=0;j<m;++j) x[k*m+j]*=inv;
        for (int i=0;i<n;++i) if (i!=k) {
            Wide f=a[i*n+k];
            for (int j=k+1;j<n;++j) a[i*n+j]-=f*a[k*n+j];
            for (int j=0;j<m;++j) x[i*m+j]-=f*x[k*m+j];
        }
    }
    return logabs;
}

// Twice-reorthogonalized modified Gram-Schmidt with positive R diagonal.
Real qr(QMat& q,QMat& r,int d,int n) {
    Real volume=0;
    r.assign(size_t(n)*n,Wide{});
    for (int j=0;j<n;++j) {
        for (int pass=0;pass<2;++pass)
            for (int i=0;i<j;++i) {
                Wide dot{};
                for (int row=0;row<d;++row)
                    dot+=std::conj(q[row*n+i])*q[row*n+j];
                r[i*n+j]+=dot;
                for (int row=0;row<d;++row) q[row*n+j]-=q[row*n+i]*dot;
            }
        Real len2=0;
        for (int row=0;row<d;++row) len2+=squared(q[row*n+j]);
        require(len2>0 && finiteq(len2),"singular refined QR");
        Real len=sqrtq(len2);
        r[j*n+j]=len;
        volume+=logq(len);
        for (int row=0;row<d;++row) q[row*n+j]/=len;
    }
    return volume;
}

void refine(Path& p,const Dense& layers) {
    const int d=p.d,n=p.n;
    p.result.promoted=true;
    p.result.projector_residual=0;
    QMat identity(p.dd);
    for (int i=0;i<d;++i) identity[i*d+i]=1;
    std::vector<QMat> b(p.L),right(p.L+1),upper(p.L);
    std::vector<Real> vol(p.L+1);
    for (int s=0;s<p.L;++s) b[s]=widen(layers.data()+s*p.dd,p.dd);
    Real low=0,high=0;
    for (bool dual : {false,true}) {
        if (dual) for (auto& layer:b) {
            QMat a=adj(layer,d,d);
            layer=identity;
            solve(std::move(a),layer,d,d);
        }
        QMat trial(p.dn);
        for (int j=0;j<n;++j) trial[(2*j+int(dual))*n+j]=1;
        right[0]=trial;
        for (int s=0;s<p.L;++s) {
            right[s+1]=product(b[s],right[s],d,d,n);
            vol[s+1]=vol[s]+qr(right[s+1],upper[s],d,n);
        }
        QMat left=trial,r;
        Real lv=0;
        // Walk the left frame backwards once, sharing each interval suffix.
        for (int end=p.L;end>=0;--end) {
            if (!dual || !p.ends[end].empty()) {
                QMat x=adj(left,d,n);
                Real det=solve(product(x,right[end],n,d,n),x,n,d);
                if (!dual) {
                    Real logvol=vol[end]+lv+det;
                    require(finiteq(logvol),"invalid refined cut logdet");
                    low=(end==p.L)?logvol:std::min(low,logvol);
                    high=(end==p.L)?logvol:std::max(high,logvol);
                    narrow(product(right[end],x,d,n,d),p.cut(end));
                }
                int cut=end;
                for (auto [start,id] : p.ends[end]) {
                    while (cut>start) {
                        const auto& tri=upper[--cut];
                        for (int i=n-1;i>=0;--i) {
                            for (int k=i+1;k<n;++k)
                                for (int j=0;j<d;++j) x[i*d+j]-=tri[i*n+k]*x[k*d+j];
                            for (int j=0;j<d;++j) x[i*d+j]/=tri[i*n+i].real();
                        }
                    }
                    QMat h=product(right[start],x,d,n,d);
                    if (dual) h=adj(h,d,d);
                    narrow(h,p.output(id,dual?2:3));
                }
            }
            if (end>0) {
                left=product(adj(b[end-1],d,d),left,d,d,n);
                lv+=qr(left,r,d,n);
            }
        }
    }
    p.result.spread=double(high-low);
    require(p.result.spread<=p.cfg.max_residual,"refined cross-cut logdet spread");
}

// Validate the rounded blocks that are consumed by Wick contractions.
template<class I>
void validate_refined(Path& p) {
    I d=p.d;
    double tol=p.cfg.max_residual;
    Dense diff(p.dd);
    for (int t=0;t<=p.L;++t) {
        const Z* rho=p.cut(t);
        double scale=std::max(1.,norm(rho,p.dd));
        Z trace{};
        for (I i=0;i<d;++i) trace+=rho[i*d+i];
        require(std::abs(trace-double(p.n))<=tol*scale,"refined particle number");
        gemm(d,d,d,rho,rho,diff.data());
        for (size_t j=0;j<p.dd;++j) diff[j]-=rho[j];
        double residual=norm(diff.data(),p.dd)/scale;
        if (residual+(4*d+2)*eps*scale>=tol) {
            // D can be highly oblique. Re-evaluate the same rounded D in
            // extended precision so binary64 D*D cancellation cannot mask a defect.
            auto q=widen(rho,p.dd);
            auto q2=product(q,q,d,d,d);
            Real e2=0;
            for (size_t j=0;j<p.dd;++j) e2+=squared(q2[j]-q[j]);
            residual=double(sqrtq(e2))/scale;
        }
        require(residual<=tol,"refined projector residual");
        p.result.projector_residual=std::max(p.result.projector_residual,residual);
    }
    auto endpoint=[&](const Z* a,const Z* b,const Z* expected) {
        gemm(d,d,d,a,b,diff.data());
        if (expected) for (size_t k=0;k<p.dd;++k) diff[k]-=expected[k];
        double scale=std::max(1.,norm(a,p.dd)*norm(b,p.dd));
        require(std::isfinite(scale) && norm(diff.data(),p.dd)<=tol*scale,"refined endpoint subspace");
    };
    for (size_t i=0;i<p.cfg.pairs.size();++i) {
        auto [a,b]=p.cfg.pairs[i];
        const Z* h=p.output(i,3);
        const Z* g=p.output(i,2);
        endpoint(p.cut(a),h,h);
        endpoint(h,p.cut(b),h);
        endpoint(p.cut(b),g,nullptr);
        endpoint(g,p.cut(a),nullptr);
        if (a==b) {
            double scale=std::max(1.,norm(p.cut(a),p.dd));
            for (size_t k=0;k<p.dd;++k) diff[k]=h[k]-p.cut(a)[k];
            require(norm(diff.data(),p.dd)<=tol*scale,"refined equal-time hole identity");
            for (size_t k=0;k<p.dd;++k) diff[k]=g[k]+p.cut(a)[k];
            for (I j=0;j<d;++j) diff[j*d+j]-=1.;
            require(norm(diff.data(),p.dd)<=tol*scale,"refined equal-time particle identity");
        }
    }
}

} // namespace

Greens greens(const Config& c,const std::vector<Z>& layers) {
    require(c.n>=1 && c.n<=std::numeric_limits<int>::max()/2 &&
            c.slices>=1 && c.slices<std::numeric_limits<int>::max() && !c.pairs.empty(),
            "invalid Green path dimensions");
    size_t d=2*c.n;
    require(d<=size_t(std::numeric_limits<int>::max())/d &&
            layers.size()==elements({size_t(c.slices),d,d}) &&
            c.pairs.size()<=Dense().max_size()/4/d/d,"Green path shape mismatch");
    require(std::isfinite(c.max_condition) && c.max_condition>=1 &&
            std::isfinite(c.max_residual) && c.max_residual>0 &&
            std::isfinite(c.dd_threshold) && c.dd_threshold>=0,"invalid Green tolerances");
    layer::verify(c,layers);
    Path p(c);
    transport::blas.dispatch([&](auto tag) {
        using I=decltype(tag);
        ordinary<I>(p,layers);
        if (p.result.condition>c.dd_threshold ||
            p.result.spread>std::min(1e-12,c.max_residual) ||
            p.result.projector_residual>c.max_residual) {
            refine(p,layers);
            validate_refined<I>(p);
        }
    });
    p.scatter();
    return std::move(p.result);
}

} // namespace dqcp
