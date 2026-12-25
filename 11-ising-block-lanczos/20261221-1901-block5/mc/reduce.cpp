// No reference inputs. All fits, common normalization and both generalized
// eigenproblems are repeated after each paired block deletion.
#include "schema.hpp"
#include <algorithm>
#include <array>
#include <cmath>
#include <chrono>
#include <fstream>
#include <iomanip>
#include <limits>
#include <sstream>
#include <stdexcept>
#include <string>
#include <vector>

using R=long double;
constexpr R missing=std::numeric_limits<R>::quiet_NaN(), infinity=std::numeric_limits<R>::infinity();
constexpr int groups=128, block=paths/groups, half=groups/2, count=groups+1;
constexpr int dim=6,rows=4;
constexpr R z_score=3, ranktol=1e-12L, separation=1e-10L, ridge=1e-8L;
using Vec=std::array<R,dim>;
using Mat=std::array<Vec,dim>;
using Moments=std::array<R,obs>;
using Numbers=std::array<R,count>;
using Clock=std::chrono::steady_clock;
static void check(bool ok){if(!ok)throw std::runtime_error("invariant");}
static R sq(R x){return x*x;}
static R elapsed(Clock::time_point t){return std::chrono::duration<R>(Clock::now()-t).count();}
static R error(const Numbers& a){
    R sum=0;
    for(int i=1;i<count;++i)sum+=a[i];
    R total=0;
    for(int i=1;i<count;++i)total+=sq(a[i]-sum/groups);
    return std::sqrt(total*(groups-1)/groups);
}
template<class F>static Numbers series(F fn){
    Numbers a{};
    for(int i=0;i<count;++i)a[i]=fn(i);
    return a;
}
static std::string num(R v){
    if(!std::isfinite(v))return "null";
    std::ostringstream o;
    o<<std::setprecision(19)<<v;
    return o.str();
}
static const char* boolean(bool b){return b?"true":"false";}
template<class F>static std::string array(int n,F fn){
    std::string out="[";
    for(int i=0;i<n;++i){if(i)out+=',';out+=fn(i);}
    return out+']';
}
static std::string moment_json(const Moments& c){
    return array(times,[&](int k){return array(3,[&](int i){return num(c[3*k+i]);});});
}
static std::string mat_json(Mat m,int n){
    return array(n,[&](int i){return array(n,[&](int j){return num(m[i][j]);});});
}

struct Training{
    int n=0;
    Moments y{};
    std::array<R,features> z{};
    std::array<std::array<R,features>,features> zz{};
    std::array<Moments,features> zy{};
    void add(const Datum& d){
        ++n;
        for(int j=0;j<obs;++j)y[j]+=d.y[j];
        for(int i=0;i<features;++i){
            R a=d.z[i]; z[i]+=a;
            for(int j=0;j<=i;++j)zz[i][j]+=a*d.z[j];
            for(int j=0;j<obs;++j)zy[i][j]+=a*d.y[j];
        }
    }
    void include(const Training& v,int sign){
        n+=sign*v.n;
        for(int j=0;j<obs;++j)y[j]+=sign*v.y[j];
        for(int i=0;i<features;++i){
            z[i]+=sign*v.z[i];
            for(int j=0;j<=i;++j)zz[i][j]+=sign*v.zz[i][j];
            for(int j=0;j<obs;++j)zy[i][j]+=sign*v.zy[i][j];
        }
    }
};
// Ridge after standardizing each centered column on the training fold.
// A zero-variance column gets coefficient zero.  Predict held-out raw sums
// with the known control expectation (zero), never the fitted training mean.
static Moments adjust(const Training& train,const Training& held){
    decltype(train.zz) lower{};
    decltype(train.z) scale{};
    decltype(train.zy) beta{};
    const int n=train.n;
    for(int i=0;i<features;++i){
        R var=train.zz[i][i]-sq(train.z[i])/n;
        if(var>1e-15L*train.zz[i][i] && var>0)scale[i]=1/std::sqrt(var);
        for(int j=0;j<=i;++j){
            R sum=(train.zz[i][j]-train.z[i]*train.z[j]/n)*scale[i]*scale[j];
            if(i==j)sum+=ridge;
            for(int k=0;k<j;++k)sum-=lower[i][k]*lower[j][k];
            if(i==j){check(sum>0);lower[i][i]=std::sqrt(sum);}
            else lower[i][j]=sum/lower[j][j];
        }
        for(int q=0;q<obs;++q){
            R prod=(train.zy[i][q]-train.z[i]*train.y[q]/n)*scale[i];
            for(int k=0;k<i;++k)prod-=lower[i][k]*beta[k][q];
            beta[i][q]=prod/lower[i][i];
        }
    }
    Moments out=held.y;
    for(int i=features-1;i>=0;--i)for(int q=0;q<obs;++q){
        for(int k=i+1;k<features;++k)beta[i][q]-=lower[k][i]*beta[k][q];
        beta[i][q]/=lower[i][i];
        out[q]-=scale[i]*beta[i][q]*held.z[i];
    }
    return out;
}
struct Layer{
    std::array<Moments,count> c{},raw{};
    Numbers denominator{},raw_denominator{};
    bool normalized=true;
};
using Ensemble=std::array<Layer,levels>;
static Layer normalize(const std::vector<Sample>& all,int g){
    std::vector<Training> bins(groups);
    for(auto& s:all)bins[s.id/block].add(s.grid[g]);
    std::array<Training,2> sums{};
    for(int b=0;b<groups;++b)sums[b/half].include(bins[b],1);
    Layer result{};
    for(int r=0;r<count;++r){
        auto fold=sums;
        if(r)fold[(r-1)/half].include(bins[r-1],-1);
        auto left=adjust(fold[0],fold[1]),right=adjust(fold[1],fold[0]);
        int n=fold[0].n+fold[1].n;
        auto den=left[0]+right[0],raw=fold[0].y[0]+fold[1].y[0];
        result.denominator[r]=den/n;
        result.raw_denominator[r]=raw/n;
        if(!std::isfinite(den) || den<=0)result.normalized=false;
        for(int i=0;i<obs;++i){
            result.c[r][i]=den>0?(left[i]+right[i])/den:missing;
            result.raw[r][i]=raw>0?(fold[0].y[i]+fold[1].y[i])/raw:missing;
            if(!std::isfinite(result.c[r][i]))result.normalized=false;
        }
    }
    result.normalized&=result.denominator[0]>z_score*error(result.denominator);
    return result;
}
static Moments moment_se(const std::array<Moments,count>& c){
    Moments se{};
    for(int i=0;i<obs;++i)se[i]=error(series([&](int r){return c[r][i];}));
    return se;
}

static Mat hankel(const Moments& c,int m,int offset){
    Mat a{};
    for(int i=0;i<2*m;++i)for(int j=0;j<2*m;++j)
        a[i][j]=c[3*(offset+i/2+j/2)+i%2+j%2];
    return a;
}
static R bilinear(const Vec& u,const Mat& a,const Vec& v,int n){
    R r=0;
    for(int i=0;i<n;++i)for(int j=0;j<n;++j)r+=u[i]*a[i][j]*v[j];
    return r;
}
static R norm(const Mat& a,int n){
    R r=0;
    for(int i=0;i<n;++i)for(int j=0;j<n;++j)r+=sq(a[i][j]);
    return std::sqrt(r);
}
struct Eigen{
    Vec d{};
    Mat u{}; // eigenvectors stored by ROW, eigenvalues descending
    int rank=0;
    R condition=missing,minimum=missing,maximum=missing;
};
static Eigen diagonalize(Mat m,int n){
    Eigen q{};
    for(int i=0;i<n;++i)q.u[i][i]=1.;
    const auto tol=std::numeric_limits<R>::epsilon()*64*norm(m,n);
    for(int sweep=0;;++sweep){
        check(sweep<512);
        int p=0,r=1;
        R a=0;
        for(int i=0;i<n;++i)for(int j=i+1;j<n;++j)
            if(std::abs(m[i][j])>a){a=std::abs(m[i][j]);p=i;r=j;}
        if(a<=tol)break;
        R tau=(m[r][r]-m[p][p])/(2*m[p][r]);
        R t=std::copysign(1.L,tau)/(std::abs(tau)+std::hypot(1.L,tau));
        R c=1/std::sqrt(1+t*t),s=t*c;
        m[p][p]-=t*m[p][r]; m[r][r]+=t*m[p][r];
        m[p][r]=m[r][p]=0;
        for(int j=0;j<n;++j){
            if(j!=p && j!=r){
                R x=m[p][j],y=m[r][j];
                m[p][j]=m[j][p]=c*x-s*y;
                m[r][j]=m[j][r]=s*x+c*y;
            }
            R x=q.u[p][j],y=q.u[r][j];
            q.u[p][j]=c*x-s*y; q.u[r][j]=s*x+c*y;
        }
    }
    R least=infinity,largest=0;
    for(int i=0;i<n;++i){
        q.d[i]=m[i][i];
        least=std::min(least,std::abs(q.d[i]));largest=std::max(largest,std::abs(q.d[i]));
    }
    for(int i=0;i<n;++i){
        if(std::abs(q.d[i])>ranktol*largest)++q.rank;
        for(int j=i;j>0 && q.d[j]>q.d[j-1];--j){
            std::swap(q.d[j],q.d[j-1]);std::swap(q.u[j],q.u[j-1]);
        }
    }
    q.minimum=q.d[n-1];q.maximum=q.d[0];
    q.condition=least>0?largest/least:missing;
    return q;
}
enum Axis {energy,gap,lambda,r2,axes};
constexpr std::array<const char*,axes> names{"E","gap","lambda","r2"};
struct Ritz{
    Vec u{};
    std::array<R,axes> x{missing,missing,missing,missing};
    R backward=missing;
};
struct Solution{
    Eigen g,a,b,extended;
    std::array<Ritz,rows> level{};
    R white=missing;
    std::string reason="normalization";
    bool valid()const{return reason.empty();}
};
static R to_energy(R l){return l>0?E_star-std::log(l)/a_transfer:missing;}
static Solution solve(const Moments& c,int m){
    Solution out{};
    for(R y:c)if(!std::isfinite(y))return out;
    const int n=2*m;
    const auto G=hankel(c,m,0),A=hankel(c,m,1),B=hankel(c,m,2);
    out.g=diagonalize(G,n);out.a=diagonalize(A,n);out.b=diagonalize(B,n);
    out.extended=diagonalize(hankel(c,m+1,0),n+2);
    if(out.g.minimum<=0 || out.g.rank<n){out.reason="G_not_positive_full_rank";return out;}
    if(out.a.minimum<=0 || out.a.rank<n){out.reason="A_not_positive_full_rank";return out;}
    Mat w=out.g.u,aw{},gw{};
    for(int i=0;i<n;++i)for(int j=0;j<n;++j)w[i][j]/=std::sqrt(out.g.d[i]);
    for(int i=0;i<n;++i)for(int j=i;j<n;++j){
        aw[i][j]=aw[j][i]=bilinear(w[i],A,w[j],n);
        gw[i][j]=gw[j][i]=bilinear(w[i],G,w[j],n);
    }
    auto whitened=diagonalize(gw,n);
    out.white=whitened.condition;
    if(whitened.minimum<1-1e-6L || whitened.maximum>1+1e-6L){
        out.reason="whitening_error";return out;
    }
    auto ev=diagonalize(aw,n);
    if(ev.minimum<=0 || ev.rank<n){out.reason="nonpositive_or_rank_deficient_lambda";return out;}
    for(int j=1;j<n;++j)if(ev.d[j-1]-ev.d[j]<=separation*std::max(1.L,ev.d[0])){
        out.reason="unresolved_numerical_degeneracy";return out;
    }
    for(int j=0;j<n;++j){
        auto& r=out.level[j];
        auto& u=r.u;
        const R l=ev.d[j];
        for(int i=0;i<n;++i)for(int k=0;k<n;++k)u[i]+=ev.u[j][k]*w[k][i];
        R length=std::sqrt(bilinear(u,G,u,n));
        int imax=0;
        for(int i=1;i<n;++i)if(std::abs(u[i])>std::abs(u[imax]))imax=i;
        if(u[imax]<0)length=-length;
        for(int i=0;i<n;++i)u[i]/=length;
        R residual=0,euclid=0,bwd=0;
        for(int i=0;i<n;++i){
            euclid+=sq(u[i]);
            R row=0;
            for(int k=0;k<n;++k){
                residual+=u[i]*(B[i][k]-2*l*A[i][k]+l*l*G[i][k])*u[k];
                row+=(A[i][k]-l*G[i][k])*u[k];
            }
            bwd+=sq(row);
        }
        r.backward=std::sqrt(bwd/euclid)/(norm(A,n)+l*norm(G,n));
        r.x={to_energy(l),to_energy(l)-to_energy(ev.d[0]),l,residual/bilinear(u,G,u,n)};
        if(!(r.backward<1e-10L) || !std::isfinite(r.x[r2])){out.reason="backward_error";return out;}
    }
    out.reason.clear();
    return out;
}
struct GridSolution{
    std::array<Solution,count> samples;
    int failed=0;
    std::string reason;
    bool valid()const{return reason.empty();}
};
using ByGrid=std::array<GridSolution,levels>;
static ByGrid estimate(const Ensemble& all,int m){
    ByGrid result{};
    for(int g=0;g<levels;++g){
        auto& z=result[g];
        for(int i=0;i<count;++i){
            z.samples[i]=solve(all[g].c[i],m);
            if(i && !z.samples[i].valid())++z.failed;
        }
        if(!all[g].normalized)z.reason="unstable_denominator";
        else if(!z.samples[0].valid())z.reason=z.samples[0].reason;
        else if(z.failed)z.reason="failed_jackknife";
    }
    return result;
}

struct Difference{
    R fine=missing,mid=missing,coarse=missing;
    R fm=missing,mc=missing,mismatch=missing;
    R sfm=missing,smc=missing,smismatch=missing;
    R impact=missing,upper=missing,extrap=missing,sextrap=missing;
    bool trend=false,available=false;
};
static Difference diagnose(const ByGrid& z,int j,int a){
    Difference d;
    auto x=[&](int g,int r){
        auto& v=z[g].samples[r];
        return v.valid()?v.level[j].x[a]:missing;
    };
    d.fine=x(0,0);d.mid=x(1,0);d.coarse=x(2,0);
    auto fm=series([&](int r){return x(0,r)-x(1,r);});
    auto mc=series([&](int r){return x(1,r)-x(2,r);});
    auto mismatch=series([&](int r){return mc[r]-2*fm[r];});
    if(z[0].valid() && z[1].valid()){d.fm=fm[0];d.sfm=error(fm);}
    if(z[1].valid() && z[2].valid()){d.mc=mc[0];d.smc=error(mc);}
    d.available=std::isfinite(d.fm) && std::isfinite(d.mc);
    if(!d.available)return d;
    d.mismatch=mismatch[0];d.smismatch=error(mismatch);
    d.impact=std::max(std::abs(d.fm),.5L*std::abs(d.mc));
    d.upper=std::max(std::abs(d.fm)+z_score*d.sfm,.5L*(std::abs(d.mc)+z_score*d.smc));
    d.trend=std::abs(d.fm)>2*d.sfm && std::abs(d.mc)>2*d.smc && d.fm*d.mc>0
          && std::abs(d.mismatch)<=z_score*d.smismatch+.25L*std::abs(d.mc);
    if(d.trend){
        auto ext=series([&](int r){return x(0,r)+fm[r];});
        d.extrap=ext[0];d.sextrap=error(ext);
    }
    return d;
}
static std::string difference_json(const Difference& d){
    std::ostringstream o;
    o<<"{\"fine\":"<<num(d.fine)<<",\"mid\":"<<num(d.mid)<<",\"coarse\":"<<num(d.coarse)
     <<",\"fine_minus_mid\":"<<num(d.fm)<<",\"fine_minus_mid_se\":"<<num(d.sfm)
     <<",\"mid_minus_coarse\":"<<num(d.mc)<<",\"mid_minus_coarse_se\":"<<num(d.smc)
     <<",\"mismatch\":"<<num(d.mismatch)<<",\"mismatch_se\":"<<num(d.smismatch)
     <<",\"impact\":"<<num(d.impact)<<",\"impact_upper\":"<<num(d.upper)
     <<",\"trend\":"<<boolean(d.trend)<<",\"available\":"<<boolean(d.available)
     <<",\"extrapolated\":"<<num(d.extrap)<<",\"extrapolated_se\":"<<num(d.sextrap)<<'}';
    return o.str();
}
struct Range{
    R lo=missing,hi=missing;
    bool valid()const{return !std::isnan(lo) && !std::isnan(hi) && lo<=hi;}
    std::string json()const{return valid()?"["+num(lo)+","+num(hi)+"]":"null";}
};
static Range interval(R l,R r2value,R dl,R dr2){
    if(!std::isfinite(l) || !std::isfinite(r2value) || !std::isfinite(dl) ||
       !std::isfinite(dr2) || l<=0 || r2value+dr2<0)return {};
    R delta=dl+std::sqrt(r2value+dr2);
    return {to_energy(l+delta),l>delta?to_energy(l-delta):infinity};
}
static Range gap_range(Range e,Range ref,int j){
    if(!e.valid() || !ref.valid())return {};
    if(!j)return {0,0};
    return {e.lo-ref.hi,e.hi-ref.lo};
}
struct Intervals{
    Range point,combined,combined_disc;
};
static Intervals ranges(const ByGrid& z,int j){
    const auto& f=z[0];
    if(!f.valid())return {};
    const auto& x=f.samples[0].level[j].x;
    auto err=[&](int a){return error(series([&](int r){return f.samples[r].level[j].x[a];}));};
    R sl=z_score*err(lambda),sr=z_score*err(r2);
    return {interval(x[lambda],x[r2],0,0),
            interval(x[lambda],x[r2],sl,sr),
            interval(x[lambda],x[r2],sl+diagnose(z,j,lambda).upper,
                                        sr+diagnose(z,j,r2).upper)};
}
static std::string level_json(const ByGrid& z,int m,int j){
    const auto& f=z[0];
    const auto& s=f.samples[0];
    const auto& r=s.level[j];
    auto v=ranges(z,j),ref=ranges(z,0);
    auto status=[&](Range x,bool is_point){
        if(!f.valid())return f.reason;
        if(x.valid())return std::string{};
        return std::string(is_point?"negative_r2":"negative_r2_upper");
    };
    std::ostringstream o;
    o<<"{\"j\":"<<j<<",\"valid\":"<<boolean(f.valid())<<",\"reason\":\""<<f.reason<<"\"";
    for(int a=0;a<axes;++a){
        R se=f.valid()?error(series([&](int i){return f.samples[i].level[j].x[a];})):missing;
        o<<",\""<<names[a]<<"\":"<<num(s.valid()?r.x[a]:missing)
         <<",\""<<names[a]<<"_se\":"<<num(se);
    }
    o<<",\"u\":"<<(s.valid()?array(2*m,[&](int i){return num(r.u[i]);}):"null")
     <<",\"backward\":"<<num(s.valid()?r.backward:missing)
     <<",\"point\":"<<v.point.json()<<",\"point_valid\":"<<boolean(v.point.valid())
     <<",\"point_reason\":\""<<status(v.point,true)<<"\""
     <<",\"point_unbounded\":"<<boolean(v.point.valid() && !std::isfinite(v.point.hi))
     <<",\"combined\":"<<v.combined.json()<<",\"combined_valid\":"<<boolean(v.combined.valid())
     <<",\"combined_reason\":\""<<status(v.combined,false)<<"\""
     <<",\"combined_unbounded\":"<<boolean(v.combined.valid() && !std::isfinite(v.combined.hi))
     <<",\"combined_disc\":"<<v.combined_disc.json()<<",\"combined_disc_valid\":"<<boolean(v.combined_disc.valid())
     <<",\"gap_point\":"<<gap_range(v.point,ref.point,j).json()
     <<",\"gap_combined\":"<<gap_range(v.combined,ref.combined,j).json()
     <<",\"gap_combined_disc\":"<<gap_range(v.combined_disc,ref.combined_disc,j).json()
     <<",\"disc\":{";
    for(int a=0;a<axes;++a){
        if(a)o<<',';
        o<<'\"'<<names[a]<<"\":"<<difference_json(diagnose(z,j,a));
    }
    o<<"}}";
    return o.str();
}
static std::string order_json(const ByGrid& z,const Layer& layer,int m,R seconds){
    const auto& f=z[0];
    const auto& s=f.samples[0];
    auto se=[&](auto fn){return error(series([&](int i){return fn(f.samples[i]);}));};
    auto c=layer.c[0],err=moment_se(layer.c);
    auto senorm=norm(hankel(err,m,0),2*m);
    auto sg=se([](const Solution& t){return t.g.minimum;});
    auto sa=se([](const Solution& t){return t.a.minimum;});
    std::ostringstream o;
    o<<"{\"m\":"<<m<<",\"valid\":"<<boolean(f.valid())<<",\"reason\":\""<<f.reason<<"\""
     <<",\"reduce_seconds\":"<<num(seconds)
     <<",\"grid_valid\":"<<array(levels,[&](int g){return std::string(boolean(z[g].valid()));})
     <<",\"grid_reason\":"<<array(levels,[&](int g){return "\""+z[g].reason+"\"";})
     <<",\"jackknife_failed\":"<<f.failed
     <<",\"grid_jackknife_failed\":"<<array(levels,[&](int g){return std::to_string(z[g].failed);})
     <<",\"condition_G\":"<<num(s.g.condition)<<",\"condition_A\":"<<num(s.a.condition)
     <<",\"condition_B\":"<<num(s.b.condition)<<",\"condition_G_white\":"<<num(s.white)
     <<",\"condition_G_se\":"<<num(se([](const Solution& t){return t.g.condition;}))
     <<",\"condition_A_se\":"<<num(se([](const Solution& t){return t.a.condition;}))
     <<",\"condition_B_se\":"<<num(se([](const Solution& t){return t.b.condition;}))
     <<",\"rank_G\":"<<s.g.rank<<",\"rank_A\":"<<s.a.rank<<",\"rank_B\":"<<s.b.rank
     <<",\"min_G\":"<<num(s.g.minimum)<<",\"min_G_se\":"<<num(sg)
     <<",\"min_A\":"<<num(s.a.minimum)<<",\"min_A_se\":"<<num(sa)
     <<",\"min_B\":"<<num(s.b.minimum)
     <<",\"min_extended\":"<<num(s.extended.minimum)
     <<",\"min_extended_se\":"<<num(se([](const Solution& t){return t.extended.minimum;}))
     <<",\"metric_resolved\":"<<boolean(f.valid() && s.g.minimum>z_score*sg && s.a.minimum>z_score*sa)
     <<",\"extended_psd\":"<<boolean(std::isfinite(s.extended.minimum) && s.extended.minimum>=0)
     <<",\"frobenius_G_se\":"<<num(senorm)
     <<",\"frobenius_G_se_over_min\":"<<num(s.g.minimum>0?senorm/s.g.minimum:missing);
    for(int x=0;x<3;++x){
        char name="GAB"[x];
        o<<",\""<<name<<"\":"<<mat_json(hankel(c,m,x),2*m)
         <<",\""<<name<<"_se\":"<<mat_json(hankel(err,m,x),2*m);
    }
    o<<",\"levels\":"<<array(2*m,[&](int j){return level_json(z,m,j);})<<'}';
    return o.str();
}
static std::string projection_json(const Layer& layer){
    auto effective=[&](int r,int i){
        const auto& c=layer.c[r];
        if(!(c[3*i]>0 && c[3*(i+1)]>0))return missing;
        return to_energy(c[3*(i+1)]/c[3*i]);
    };
    auto e1=series([&](int i){return effective(i,0);});
    auto e2=series([&](int i){return effective(i,1);});
    auto delta=series([&](int i){return e1[i]-e2[i];});
    return "{\"effective_01\":"+num(e1[0])+",\"effective_01_se\":"+num(error(e1))
        +",\"effective_12\":"+num(e2[0])+",\"effective_12_se\":"+num(error(e2))
        +",\"drift\":"+num(delta[0])+",\"drift_se\":"+num(error(delta))+"}";
}
static std::string covariance_json(const Layer& layer){
    Moments mean{};
    for(int r=1;r<count;++r)for(int i=0;i<obs;++i)mean[i]+=layer.c[r][i]/groups;
    return array(obs,[&](int i){return array(obs,[&](int j){
        R v=0;
        for(int r=1;r<count;++r)v+=(layer.c[r][i]-mean[i])*(layer.c[r][j]-mean[j]);
        return num(v*(groups-1)/groups);
    });});
}
static std::string grid_json(const Ensemble& all,int g){
    const auto& x=all[g];
    Moments diff{},diff_se{};
    if(g<levels-1)for(int i=0;i<obs;++i){
        auto d=series([&](int r){return x.c[r][i]-all[g+1].c[r][i];});
        diff[i]=d[0];diff_se[i]=error(d);
    }
    return "{\"steps_per_a\":"+std::to_string(L>>g)
        +",\"dt\":"+num(a_transfer/(L>>g))+",\"denominator\":"+num(x.denominator[0])
        +",\"denominator_se\":"+num(error(x.denominator))+",\"normalized\":"+boolean(x.normalized)
        +",\"C\":"+moment_json(x.c[0])+",\"C_se\":"+moment_json(moment_se(x.c))
        +",\"C_raw\":"+moment_json(x.raw[0])+",\"C_raw_se\":"+moment_json(moment_se(x.raw))
        +",\"C_minus_coarser\":"+(g<levels-1?moment_json(diff):"null")
        +",\"C_minus_coarser_se\":"+(g<levels-1?moment_json(diff_se):"null")+"}";
}
static void write_jackknife(std::ostream& o,const ByGrid& z,const Ensemble& all,int m){
    if(m==1){
        o<<"omitted_block\tgrid\tm\tj\tvalid\treason\tlambda\tE\tgap\tr2\tcondition_G\tmin_G\tmin_extended";
        for(int i=0;i<obs;++i)o<<"\tC"<<i/3<<'_'<<i%3;
        o<<'\n';
    }
    for(int g=0;g<levels;++g)for(int r=0;r<count;++r)for(int j=0;j<2*m;++j){
        const auto& s=z[g].samples[r];
        const auto& x=s.level[j].x;
        o<<r-1<<'\t'<<g<<'\t'<<m<<'\t'<<j<<'\t'<<s.valid()<<'\t'<<(s.valid()?"ok":s.reason);
        for(int a:{lambda,energy,gap,r2})o<<'\t'<<num(s.valid()?x[a]:missing);
        o<<'\t'<<num(s.g.condition)<<'\t'<<num(s.g.minimum)<<'\t'<<num(s.extended.minimum);
        for(auto c:all[g].c[r])o<<'\t'<<num(c);
        o<<'\n';
    }
}

static void reduce(const std::vector<Sample>& all,const std::string& name,bool synthetic){
    auto start=Clock::now();
    check(all.size()==paths);
    R metric=0,imaginary=0,absden=0,signedden=0,squared=0;
    for(int i=0;i<paths;++i){
        const auto& s=all[i];
        check(i==s.id);
        metric=std::max<R>(metric,s.metric);imaginary=std::max<R>(imaginary,s.imaginary);
        absden+=s.denominator_abs;signedden+=s.grid[0].y[0];squared+=sq(s.grid[0].y[0]);
    }
    Ensemble allgrids{};
    for(int g=0;g<levels;++g)allgrids[g]=normalize(all,g);
    const auto& fine=allgrids[0];
    const auto common_seconds=elapsed(start);
    std::ofstream out(name);
    out<<"{\"schema\":1,\"synthetic\":"<<boolean(synthetic)
       <<",\"samples\":"<<paths<<",\"theta\":"<<num(theta)<<",\"a\":"<<num(a_transfer)
       <<",\"E_star\":"<<num(E_star)<<",\"blocks\":"<<groups<<",\"confidence_z\":"<<num(z_score)
       <<",\"common_reduce_seconds\":"<<num(common_seconds)
       <<",\"C\":"<<moment_json(fine.c[0])<<",\"C_se\":"<<moment_json(moment_se(fine.c))
       <<",\"C_cov\":"<<covariance_json(fine)
       <<",\"projection\":"<<projection_json(fine)
       <<",\"weight_ess\":"<<paths<<",\"raw_denominator_ratio_ess\":"<<num(squared>0?sq(signedden)/squared:missing)
       <<",\"average_sign\":"<<num(absden>0?signedden/absden:missing)
       <<",\"max_metric_defect\":"<<num(metric)<<",\"max_imag\":"<<num(imaginary)
       <<",\"grids\":"<<array(levels,[&](int g){return grid_json(allgrids,g);})
       <<",\"orders\":[";
    std::ofstream jack;
    if(!synthetic)jack.open("jackknife.tsv");
    for(int m=1;m<=2;++m){
        start=Clock::now();
        const auto estimates=estimate(allgrids,m);
        const auto solve_seconds=elapsed(start);
        if(m==2)out<<',';
        out<<order_json(estimates,fine,m,solve_seconds);
        if(!synthetic)write_jackknife(jack,estimates,allgrids,m);
    }
    out<<"]}\n";
    out.close();check(bool(out));
    if(!synthetic){jack.close();check(bool(jack));}
}
static std::vector<Sample> read(int argc,char** argv){
    std::vector<Sample> v(paths);
    std::vector<bool> found(paths);
    for(int f=1;f<argc;++f){
        std::ifstream input(argv[f]);
        check(bool(input));
        int first=-1,prior=-1;
        std::string line;
        while(std::getline(input,line)){
            std::istringstream row(line);
            int id=-1;
            check(bool(row>>id) && id>=0 && id<paths && !found[id]);
            if(first<0)first=id;
            else check(id==prior+1);
            found[id]=true;prior=id;
            auto& s=v[id];s.id=id;
            auto take=[&](double& x){check(bool(row>>x) && std::isfinite(x));};
            for(auto& d:s.grid){
                for(auto& x:d.y)take(x);
                for(auto& x:d.z)take(x);
            }
            take(s.metric);take(s.imaginary);take(s.denominator_abs);
            check(s.metric>=0 && s.metric<2e-9 && s.imaginary>=0 && s.imaginary<2e-8);
            check(s.denominator_abs+1e-10>=std::abs(s.grid[0].y[0]));
            row>>std::ws;check(row.eof());
        }
        check(first>=0 && input.eof() && !input.bad());
    }
    for(auto b:found)check(b);
    return v;
}
// Manufactured six-line measure with two diagonal channels.  Equal tails
// give a two-node Gaussian quadrature with roots mu +- sqrt(1/8).
static Moments manufactured(bool rank_deficient=false){
    Moments c{};
    for(int k=0;k<times;++k)for(int i=0;i<2;++i){
        R mu=i?.6L:.8L;
        c[3*k+2*i]=rank_deficient?std::pow(mu,k):
            .25L*std::pow(mu-.5L,k)+.5L*std::pow(mu,k)+.25L*std::pow(mu+.5L,k);
    }
    return c;
}
static void test(){
    auto c=manufactured();
    auto s=solve(c,2);
    check(s.valid());
    R a=std::sqrt(.125L);
    std::array<R,4> roots{.8L+a,.6L+a,.8L-a,.6L-a};
    for(int j=0;j<4;++j){
        auto& x=s.level[j].x;
        check(std::abs(x[lambda]-roots[j])<1e-12L);
        check(std::abs(x[r2]-.0625L)<1e-12L);
        check(std::abs(bilinear(s.level[j].u,hankel(c,2,0),s.level[j].u,4)-1)<1e-12L);
    }
    check(!solve(manufactured(true),2).valid());
    Moments bad=c;bad[2]=-1;
    check(!solve(bad,1).valid());
    bad=c;bad[5]=-1;
    check(!solve(bad,1).valid());
    bad=c;bad[5]=bad[3];
    check(!solve(bad,1).valid());
    auto one=interval(.4L,.25L,0,0);
    check(one.valid() && std::isinf(one.hi));
    check(!interval(.4L,-.01L,0,0).valid() && interval(.4L,-.01L,.01L,.02L).valid());
    check(gap_range(one,one,0).hi==0 && gap_range(one,one,1).lo==-infinity);
    Numbers v{};for(int r=1;r<count;++r)v[r]=r%2?1:-1;
    check(std::abs(error(v)-std::sqrt(R(groups-1)))<1e-12L);
    // Independently check the scale and sign of the held-out correction.
    Training tr,hold;
    for(int i=-3;i<=3;++i){
        Datum d{};d.z[0]=i;d.y[0]=1+3*i;tr.add(d);
    }
    Datum test{};test.z[0]=2;test.y[0]=7;hold.add(test);
    check(std::abs(adjust(tr,hold)[0]-(7-6/(1+ridge)))<1e-12L);
    for(int mode=0;mode<3;++mode){
        std::vector<Sample> data(paths);
        for(int id=0;id<paths;++id){
            auto& d=data[id];d.id=id;d.denominator_abs=1;
            for(int g=0;g<levels;++g){
                auto p=manufactured(mode==1);
                R offset=(mode==2?-.01565L:0)+.00001L*(1<<g)+((id/block)%2?.0005L:-.0005L);
                if(mode!=1){p[12]+=offset;p[14]+=offset;}
                for(int j=0;j<obs;++j)d.grid[g].y[j]=double(p[j]);
            }
        }
        const std::string filename=mode==0?"synthetic.estimate.json":
                                   mode==1?"synthetic.invalid.json":"synthetic.negative.json";
        reduce(data,filename,true);
    }
}
int main(int argc,char** argv){
    try{
        if(argc==2 && std::string(argv[1])=="--test"){test();return 0;}
        check(argc>1);
        auto all=read(argc,argv);
        reduce(all,"estimate.json",false);
        return 0;
    } catch(...){return 2;}
}
