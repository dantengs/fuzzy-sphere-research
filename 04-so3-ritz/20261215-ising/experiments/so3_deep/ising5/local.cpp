// Local rows in M=0 and M=1. Real ascending Fock convention.
// A bounded scratchpad is invalidated every 8 rows. Never index it by Hilbert dimension.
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

constexpr int nc=7, slots=128;
struct Series {
    double x[4][4]{}, moment[4][4]{};
};
struct Extra {double u=0, c=0;};
template<typename T>
struct Cache {
    Word keys[slots]{};
    T values[slots];
    int index(Word key) const {return (key*2654435761u) >> 25;}
    void clear(){std::fill(keys,keys+slots,0u);}
};

template<bool fast>
struct Local {
    int n,m;
    double pair[8][8][8]{}, q[8]{}, oct[8]{}, norm[5]{}, ladder[8]{};
    int start[nc][5], width[nc]{}, extra[5]{};
    uint64_t *stats; // recursive requests, hits, extra requests, extra hits
    Cache<Series> table;
    Cache<Extra> products;
    int depth(int c,int k) const {
        if(k<2) return 0;
        if(c<3) return n>=6 ? 2 : 1;
        if(c<5) return n==4 ? 0 : (n<=6 ? 1 : 2);
        return n>=5;
    }
    explicit Local(int size, int magnetic, uint64_t* counters):n(size),m(magnetic),stats(counters) {
        for(int k=0;2*k<=n;k++) {
            norm[k]=1./std::sqrt(choose(n,k)*(2*k==n ? 1. : 2.));
            for(int c=0;c<nc;c++) {
                start[c][k]=-1;
                if((c!=0 && c!=3 && c!=6 && 2*k==n) || (c>=2 && k==0)) continue;
                start[c][k]=width[c];
                width[c]+=depth(c,k)+1;
            }
        }
        for(int k=2;2*k<=n;k++) {extra[k]=width[2]; width[2]+=2;}
        const double s=(n-1)*0.5;
        for(int i=0;i<n;i++){
            double z=i-s;
            q[i]=(3*z*z-s*(s+1))/(n*n);
            oct[i]=(5*z*z-(3*s*(s+1)-1))*z/(n*n*n);
            ladder[i]=std::sqrt((i+1)*(n-1-i));
        }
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


    // Matrix element <w|L_dir|other>, with spin and Q weights supplied separately.
    template<class F>
    void moves(Word w,int dir,F apply) const {
        for(Word occ=w;occ;) {
            int to=take(occ),from=to-2*dir;
            if(from<0 || from>=2*n || w&bit(from)) continue;
            int lo=std::min(from,to);
            double a=ladder[lo/2]*((w&bit(lo+1)) ? -1. : 1.);
            apply(w^bit(to)^bit(from),a,1-2*(to%2),lo-(lo%2)+2-n);
        }
    }
    bool single(Word w) const {return !(w & (w>>1) & even);}
    int sector(Word w) const {
        int d=count(w & ~even);
        return std::min(d,n-d);
    }
    double dipole(Word w) const {
        double z=0;
        for(int i=0;i<n;++i) z+=(w & bit(2*i)?1:-1)*(i-(n-1)*.5);
        return z;
    }
    // U=(3D_z²-D²)/N², C=(D+ Q- - D- Q+)/N³.
    Extra tensor0(Word w) const {
        Extra t;
        double d=dipole(w);
        if(single(w)) t.u=2*d*d;
        for(int direction:{1,-1})
            moves(w,direction,[&](Word mid,double a,int x,int) {
                moves(mid,-direction,[&](Word z,double b,int y,int qweight) {
                    if(!single(z)) return;
                    double v=a*b*x*y;
                    t.u-=.5*v;
                    t.c+=direction*v*qweight;
                });
            });
        t.u/=n*n;
        t.c/=n*n*n;
        return t;
    }
    Extra tensor(Word w) {
        if(sector(w)<2) return {};
        ++stats[2];
        int slot=products.index(w);
        if(fast && products.keys[slot]==w){++stats[3];return products.values[slot];}
        Extra t;
        if(!m) t=tensor0(w);
        else moves(w,1,[&](Word prev,double a,int,int) {
            Extra b=tensor0(prev);
            t.u+=a*b.u/std::sqrt(6.);
            t.c+=a*b.c/std::sqrt(6.);
        });
        if(fast){products.keys[slot]=w; products.values[slot]=t;}
        return t;
    }
    // Seed kind j=0,1,2,3 denotes its angular momentum.
    void seed(Word w,Series& f) const {
        auto add=[&](Word prev,double a,int,int){
            if(!single(prev)) return;
            if(!m) f.x[0][0]=1;
            for(int i=0;i<n;++i) {
                double spin=(prev & bit(2*i)) ? a : -a;
                f.x[1][0]+=spin*(i-(n-1)*.5)/n;
                f.x[2][0]+=spin*q[i];
                if(!m) f.x[3][0]+=spin*oct[i];
            }
        };
        if(!m) add(w,1,0,0);
        else {
            moves(w,1,add);
            f.x[1][0]/=std::sqrt(2.);
            f.x[2][0]/=std::sqrt(6.);
        }
    }
    template<class F>
    void neighbours(Word w,int maxd,F apply) const {
        for(Word us=w&even;us;) {
            int u=take(us), i=u/2;
            Word tail=w^bit(u);
            int su=phase(w,u);
            for(Word ds=w&~even;ds;) {
                int v=take(ds), j=v/2;
                Word z=tail^bit(v);
                if(!maxd && !single(z)) continue;
                int sign=su*phase(tail,v);
                for(int a=std::max(0,i+j-n+1);a<=std::min(n-1,i+j);++a) {
                    int b=i+j-a, x=2*a, y=2*b+1;
                    if(z & (bit(x)|bit(y))) continue;
                    Word tmp=z|bit(y), next=tmp|bit(x);
                    if(count(next & (next>>1) & even)>maxd) continue;
                    double amp=pair[i][j][a]*sign*phase(z,y)*phase(tmp,x);
                    apply(next,amp,(i+j-(n-1))*.5);
                }
            }
        }
    }
    Series powers(Word w,int r) {
        ++stats[0];
        Word key=w | (Word(r)<<16);
        int slot=table.index(key);
        if(fast && table.keys[slot]==key){++stats[1]; return table.values[slot];}
        Series f;
        seed(w,f);
        if(r) neighbours(w,2*(r-1)+m,[&](Word next,double a,double moment){
            Series b=powers(next,r-1);
            for(int j=0;j<4;++j) for(int p=1;p<=r;++p){
                f.x[j][p]+=a*b.x[j][p-1];
                f.moment[j][p]+=moment*a*b.x[j][p-1];
            }
        });
        if(fast){table.keys[slot]=key;table.values[slot]=f;}
        return f;
    }
    void write(Word w,const Series &f,const Extra &t,double scale,int shift,double* out,bool moment=false) const {
        const int ell[]={0,0,2,1,1,3,2};
        int down=count(w & ~even), k=sector(w);
        for(int c=0;c<nc;++c) {
            if(!m || (2<=c && c<=4)){
                int a=start[c][k];
                if(a>=0) {
                    double factor=scale*norm[k]*((c!=0 && c!=3 && c!=6 && down>k)?-1:1);
                    const double* series=moment ? f.moment[ell[c]] : f.x[ell[c]];
                    for(int p=0;p<=depth(c,k);p++) out[a+p]+=factor*series[p+shift];
                }
                if(c==2 && k>=2){
                    out[extra[k]]+=scale*norm[k]*t.u;
                    out[extra[k]+1]+=scale*norm[k]*t.c;
                }
            }
            out+=width[c];
        }
    }
    void evaluate(Word w,double* b,double* hb,double* ab,double* vb) {
        Series f=powers(w,depth(2,sector(w))+1);
        Extra t=tensor(w),v,vm;
        if(sector(w)>=2) neighbours(w,4,[&](Word next,double a,double z) {
            Extra y=tensor(next);
            v.u+=a*y.u; v.c+=a*y.c;
            vm.u+=z*a*y.u; vm.c+=z*a*y.c;
        });
        write(w,f,t,1.,0,b);
        write(w,f,v,2*n,1,hb);
        write(w,f,vm,2*n,1,vb,true);
        for(Word singles=(w^(w>>1)) & even;singles;) {
            int u=take(singles);
            Word other=w^(3u<<u);
            Series nb=powers(other,depth(2,sector(other)));
            Extra y=tensor(other);
            write(other,nb,y,-3.16,0,hb);
            write(other,nb,y,-3.16*(u/2-(n-1)*.5),0,ab);
        }
    }
};
template<bool fast>
int batch(int n,int m,int rows,int width,const Word* words,double* out,uint64_t* stats){
    Local<fast> op(n,m,stats);
    int total=0;
    for(int c=0;c<nc;++c) total+=op.width[c];
    if(width!=total) return 2;
    std::fill(out,out+4*width*rows,0.);
    for(int j=0;j<rows;++j){
        if(fast && j%8==0) {op.table.clear();op.products.clear();}
        Word w=words[j];
        if(count(w)!=n || (w>>(2*n))) return 3;
        double* z=out+j*width;
        int size=rows*width;
        op.evaluate(w,z,z+size,z+2*size,z+3*size);
    }
    return 0;
}
}
extern "C" int sample_rows(int fast,int n,int m,int rows,int width,const uint32_t* words,
                           double* out,uint64_t* stats) {
    if(n<4 || n>8 || m<0 || m>1 || rows<1) return 1;
    if(fast) return batch<true>(n,m,rows,width,words,out,stats);
    return batch<false>(n,m,rows,width,words,out,stats);
}
