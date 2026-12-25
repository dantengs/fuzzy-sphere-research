// Local contractions only. Each sample has its own recursion stack.
// V^p on scalar, rank-2 and rank-1 seeds. The moment is on the outermost pair only.
#include <algorithm>
#include <array>
#include <cmath>
#include <cstdint>
#include <utility>

namespace {
using Word = uint32_t;
constexpr Word even = 0x55555555u;
inline Word bit(int i) {return 1u<<i;}
inline int count(Word w) {return __builtin_popcount(w);}
inline int phase(Word w, int i) {return 1-2*__builtin_parity(w & (bit(i)-1));}
inline int take(Word &z) {int i=__builtin_ctz(z); z &= z-1; return i;}
int choose(int n,int k) {
    int v=1;
    for(int i=1;i<=k;++i) v=v*(n+1-i)/i;
    return v;
}
struct Series {
    double scalar[4]{}, tensor[4]{}, vector[4]{}, ms[4]{}, mv[4]{};
    void add(const Series &b,int r,double a,double m) {
        for(int p=1;p<=r;++p) {
            scalar[p]+=a*b.scalar[p-1];
            tensor[p]+=a*b.tensor[p-1];
            vector[p]+=a*b.vector[p-1];
            ms[p]+=m*a*b.scalar[p-1];
            mv[p]+=m*a*b.vector[p-1];
        }
    }
};
struct Local {
    int n, cap;
    double pair[8][8][8]{}, q[8]{}, norm[5]{};
    int start[5][5], width[5]{};
    int depth(int k) const {return k<2 ? 0 : cap;}
    int depth(int c,int k) const {
        if(c<3) return depth(k);
        return (k<2 || n==4) ? 0 : (n<=6 ? 1 : 2);
    }
    explicit Local(int size):n(size),cap(n>=6 ? 2 : 1) {
        for(int k=0;2*k<=n;k++) {
            norm[k]=1./std::sqrt(choose(n,k)*(2*k==n ? 1. : 2.));
            for(int c=0;c<5;c++) {
                start[c][k]=-1;
                if((c!=0 && c!=3 && 2*k==n) || (c>=2 && k==0)) continue;
                start[c][k]=width[c];
                width[c]+=depth(c,k)+1;
            }
        }
        const double s=(n-1)*0.5;
        for(int i=0;i<n;i++) q[i]=(3*(i-s)*(i-s)-s*(s+1))/(n*n);
        for(int t=0;t<2*n-1;t++) {
            double y[8]{},z[8]{}, yy=0,zz=0;
            int lo=std::max(0,t-n+1), hi=std::min(t,n-1);
            for(int i=lo;i<=hi;i++) {
                y[i]=std::sqrt(choose(n-1,i)*choose(n-1,t-i));
                z[i]=(2*i-t)*y[i]; yy+=y[i]*y[i]; zz+=z[i]*z[i];
            }
            for(int i=lo;i<=hi;i++) for(int a=lo;a<=hi;a++)
                pair[i][t-i][a]=(9.5*y[i]*y[a]/yy+(zz ? 2*z[i]*z[a]/zz : 0))/(2*n);
        }
    }

    Series powers(Word w,int r) const {
        Series f;
        Word doubles=w & (w>>1) & even;
        if(!doubles) {
            f.scalar[0]=1;
            for(int i=0;i<n;++i) {
                int spin=(w & bit(2*i))?1:-1;
                f.tensor[0]+=spin*q[i];
                f.vector[0]+=spin*(i-(n-1)*.5)/n;
            }
        }
        if(!r || count(doubles)>2*r) return f;
        // At r=1 the remaining state after removing the pair must have
        // no doubles. This restriction does not apply at higher powers.
        for(Word us=w&even;us;) {
            int u=take(us), i=u/2;
            Word tail=w^bit(u);
            int su=phase(w,u);
            for(Word ds=w&~even;ds;) {
                int v=take(ds), j=v/2;
                Word z=tail^bit(v);
                if(r==1 && (z & (z>>1) & even)) continue;
                int sign=su*phase(tail,v);
                for(int a=std::max(0,i+j-n+1);a<=std::min(n-1,i+j);++a) {
                    int b=i+j-a, x=2*a, y=2*b+1;
                    if(z & (bit(x)|bit(y))) continue;
                    Word tmp=z|bit(y), next=tmp|bit(x);
                    if(r==1 && (next & (next>>1) & even)) continue;
                    double amp=pair[i][j][a]*sign*phase(z,y)*phase(tmp,x);
                    f.add(powers(next,r-1),r,amp,(i+j-(n-1))*.5);
                }
            }
        }
        return f;
    }

    // H acting on a column uses V via its next power plus A at neighbours.
    void write(Word w,const Series &f,double scale,int shift,double* out,bool moment=false) const {
        int down=count(w & ~even), k=std::min(down,n-down);
        for(int c=0;c<5;++c) {
            int a=start[c][k];
            if(a>=0 && (!moment || c!=2)) {
                const double factor=scale*norm[k]*((c!=0 && c!=3 && down>k)?-1:1);
                const double* series=c==2 ? f.tensor : c>=3 ? f.vector : f.scalar;
                if(moment && shift) series=c>=3 ? f.mv : f.ms;
                for(int p=0;p<=depth(c,k);p++) out[a+p]+=factor*series[p+shift];
            }
            out+=width[c];
        }
    }
    int rank(Word w) const {
        int down=count(w & ~even);
        return depth(std::min(down,n-down));
    }
    void evaluate(Word w,double* row,double* hrow,double* lrow) const {
        Series f=powers(w,rank(w)+1);
        write(w,f,1.,0,row);
        write(w,f,2*n,1,hrow);
        write(w,f,2*n,1,lrow,true);
        for(Word singles=(w^(w>>1)) & even;singles;) {
            int u=take(singles);
            Word other=w^(3u<<u);
            Series nb=powers(other,rank(other));
            write(other,nb,-3.16,0,hrow);
            write(other,nb,-3.16*(u/2-(n-1)*.5),0,lrow,true);
        }
    }
};
}
extern "C" int sample_rows(int n,int count_rows,int width,const uint32_t* words,
                           double* rows,double* hrows,double* lrows) {
    if(n<4 || n>8 || count_rows<1) return 1;
    Local op(n);
    if(width!=op.width[0]+op.width[1]+op.width[2]+op.width[3]+op.width[4]) return 2;
    std::fill(rows,rows+width*count_rows,0.);
    std::fill(hrows,hrows+width*count_rows,0.);
    std::fill(lrows,lrows+width*count_rows,0.);
    for(int j=0;j<count_rows;++j) {
        Word w=words[j];
        if(count(w)!=n || (w>>(2*n))) return 3;
        op.evaluate(w,rows+j*width,hrows+j*width,lrows+j*width);
    }
    return 0;
}
