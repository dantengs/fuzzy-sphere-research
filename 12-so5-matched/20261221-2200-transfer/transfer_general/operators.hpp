#pragma once
#include "basis.hpp"

namespace tg {
// Two active flavors. Remaining spectator axes factor out exactly.
// The map stores only two-axis transitions (<= C(n,k)^2 source pairs).
struct Term { int i,j; double value; };
struct Edge { int from,to; double value; };
struct Map {
    int width[2], source_stride[2], target_stride[2];
    std::vector<Edge> edges;

    Map(const Catalog& c,const Shape& src,const Shape& dst,int f,int g,
        const std::vector<Term>& terms,bool current=false) {
        check(f<g,"ordered flavors required");
        int s=0;
        for (int j=0;j<4;++j) if (j!=f && j!=g) {
            check(src.count[j]==dst.count[j],"spectator count changed");
            width[s]=src.width[j];
            source_stride[s]=src.stride[j];
            target_stride[s]=dst.stride[j];
            ++s;
        }
        check(dst.count[f]==src.count[f]+(current ? 1 : -1) &&
              dst.count[g]==src.count[g]-1,"incorrect active counts");
        Counts after=src.count;
        --after[current ? g : f];
        for (int a:c.masks[src.count[f]]) for (int b:c.masks[src.count[g]]) {
            const int i0=c.rank[a]*src.stride[f]+c.rank[b]*src.stride[g];
            for (const auto& t:terms) {
                if (!(b&(1<<t.j)) || bool(a&(1<<t.i))==current) continue;
                // A=c_g,j c_f,i. Q=c^dagger_f,i c_g,j has reversed order.
                const int parity=current ?
                    wedge(src.count,g,b,t.j)*wedge(after,f,a,t.i) :
                    wedge(src.count,f,a,t.i)*wedge(after,g,b,t.j);
                const int i1=c.rank[a^(1<<t.i)]*dst.stride[f]+c.rank[b^(1<<t.j)]*dst.stride[g];
                edges.push_back({i0,i1,t.value*parity});
            }
        }
    }

    template<bool adjoint>
    void add(const double* src,double* dst,double scale,int threads) const {
        const int* a=adjoint ? target_stride : source_stride;
        const int* b=adjoint ? source_stride : target_stride;
        const int w0=width[0], w1=width[1];
        // Different spectator indices address disjoint coefficients.
        #pragma omp parallel for collapse(2) schedule(static) num_threads(threads)
        for (int i=0;i<w0;++i) for (int j=0;j<w1;j+=8) {
            const int count=std::min(8,w1-j);
            const int sa=i*a[0]+j*a[1],sb=i*b[0]+j*b[1];
            for (const auto& e:edges) {
                const double v=scale*e.value;
                const double* x=src+2*(sa+(adjoint?e.to:e.from));
                double* y=dst+2*(sb+(adjoint?e.from:e.to));
                #pragma omp simd
                for (int k=0;k<count;++k) {
                    y[2*k*b[1]]+=v*x[2*k*a[1]];
                    y[2*k*b[1]+1]+=v*x[2*k*a[1]+1];
                }
            }
        }
    }
};

inline void apply_operator(const Catalog& c,const Layout& src,int threads,int mode,
                           const double* coef,int rows,const double* x,double* y) {
    check(src.spin==0 && mode>=0 && mode<=2 && rows>=1 && rows<=2*c.n-1,"invalid insertion");
    const Layout curr(c,1);
    std::vector<double> tmp;
    for (int t=0;t<rows;++t) {
        std::vector<Term> terms;
        for (int i=0;i<c.n;++i) for (int j=0;j<c.n;++j) {
            double v=coef[(t*c.n+i)*c.n+j];
            if (v!=0.) terms.push_back({i,j,v});
        }
        if (terms.empty()) continue;
        for (int k=0;k<=c.n;++k) {
            const Shape& s=src.blocks[k];
            const double* v=x+2*src.offset[k];
            double* dest=y+2*(mode==1 ? 0 : src.offset[k]);
            if (mode==1) {
                // Spin raising with valley identity. Destination index
                // for f0 created is k+1-1, for f1 created is k-1.
                if (k<c.n) Map(c,s,curr.blocks[k],0,2,terms,true).add<false>(
                        v,y+2*curr.offset[k],1.,threads);
                if (k>0) Map(c,s,curr.blocks[k-1],1,3,terms,true).add<false>(
                        v,y+2*curr.offset[k-1],1.,threads);
            } else if (mode==0 && k>0) {
                // P=A03+A12 in one common 2*n-2 particle block.
                const Shape& prior=src.blocks[k-1];
                Counts count=s.count;
                --count[0]; --count[3];
                Shape mid(c,count);
                tmp.assign(2*mid.size,0.);
                Map a(c,s,mid,0,3,terms),b(c,prior,mid,1,2,terms);
                a.add<false>(v,tmp.data(),1.,threads);
                b.add<false>(x+2*src.offset[k-1],tmp.data(),1.,threads);
                a.add<true>(tmp.data(),dest,1.,threads);
                b.add<true>(tmp.data(),y+2*src.offset[k-1],1.,threads);
            } else if (mode==2) {
                // Only the density piece 2 sum A^dagger A. Subtract O0
                // exactly once when forming the normal-ordered energy.
                for (int f=0;f<4;++f) for (int g=f+1;g<4;++g) {
                    if (!s.count[f] || !s.count[g]) continue;
                    Counts count=s.count;
                    --count[f]; --count[g];
                    Shape mid(c,count);
                    tmp.assign(2*mid.size,0.);
                    Map a(c,s,mid,f,g,terms);
                    a.add<false>(v,tmp.data(),1.,threads);
                    a.add<true>(tmp.data(),dest,2.,threads);
                }
            }
        }
    }
}
} // namespace tg
