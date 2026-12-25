#pragma once
#include "basis.hpp"
#include <memory>
#include <omp.h>

namespace tg {
// A pack contains four independent complex amplitudes. Axes 0,1 are
// combined as rows; axes 2,3 are columns. No per-many-body-state index.
constexpr int lanes=4;
struct alignas(64) Pack { double data[2*lanes]; };
struct Move { int first, second, length, angle; };

struct Side {
    int width;
    std::vector<int> local, angular, flipped;
    std::vector<Move> plan;

    Side(const Catalog& cat, int ca, int cb) {
        const auto& aa=cat.masks[ca];
        const auto& bb=cat.masks[cb];
        width=int(aa.size()*bb.size());
        for (int a:aa) for (int b:bb) {
            local.push_back((a&1)+2*(b&1));
            angular.push_back((cat.moment[a]+cat.moment[b])%(2*cat.n-1));
            const int bw=int(cat.masks[bits(b^1)].size());
            flipped.push_back(cat.rank[a^1]*bw+cat.rank[b^1]);
        }
        // A 2-mode rotation acts trivially on 00 and 11. Consecutive
        // orbitals are adjacent in this basis, hence no intervening parity.
        for (int axis=0;axis<2;++axis) {
            const auto& masks=axis ? bb : aa;
            const int outer=axis ? int(aa.size()) : 1;
            const int stride=axis ? 1 : int(bb.size());
            for (int j=cat.n-2;j>=0;--j) {
                const auto begin=plan.size();
                for (int k=0;k<outer;++k) for (int m:masks) {
                    if (((m>>j)&3)!=1) continue;
                    int i=k*int(bb.size())+cat.rank[m]*stride;
                    int l=k*int(bb.size())+cat.rank[m^(3<<j)]*stride;
                    if (plan.size()!=begin && plan.back().first+plan.back().length==i &&
                        plan.back().second+plan.back().length==l)
                        plan.back().length+=stride;
                    else plan.push_back({i,l,stride,j});
                }
            }
        }
    }
};

struct Rotation {
    double c[max_n]{},s[max_n]{};
    // Delta = K-I. a=dt*rho^2/2 for each occurrence. The four centered
    // local squares commute; on opposite valleys A=-(I+exchange).
    struct Delta {
        double factor[4][4]{}, exchange;
        explicit Delta(double a):exchange(.5*std::expm1(2*a)) {
            for (int cd=0;cd<4;++cd) for (int ab=0;ab<4;++ab) {
                int mask=ab+4*cd;
                int occ=bits(mask);
                if (occ==0||occ==4) factor[cd][ab]=std::expm1(-3*a);
                else if (occ&1) factor[cd][ab]=std::expm1(-.5*a);
                else if (mask==6||mask==9) factor[cd][ab]=1.; // handled as pairs
            }
        }
    };
    Delta half,full;
    Rotation(int n,double z,double weight,double dt):half(dt*weight/4),full(dt*weight/2) {
        double u[max_n]{};
        int binomial=1;
        for (int j=0;j<n;++j) {
            u[j]=std::sqrt(binomial*std::pow((1.+z)/2,n-1-j)*std::pow((1.-z)/2,j));
            binomial=binomial*(n-1-j)/(j+1);
        }
        double tail=u[n-1];
        for (int j=n-2;j>=0;--j) {
            double r=std::hypot(u[j],tail);
            c[j]=u[j]/r; s[j]=tail/r; tail=r;
        }
        check(std::abs(tail-1)<1.e-13,"orbital normalization");
    }
};

template<bool inverse>
inline void rotate(Pack* data, const Side& side, const Rotation& rot) {
    const int size=int(side.plan.size());
    for (int t=0;t<size;++t) {
        const auto& m=side.plan[inverse ? size-1-t:t];
        const double c=rot.c[m.angle],s=inverse ? -rot.s[m.angle] : rot.s[m.angle];
        for (int i=0;i<m.length;++i) {
            auto* a=data[m.first+i].data;
            auto* b=data[m.second+i].data;
            #pragma omp simd
            for (int k=0;k<2*lanes;++k) {
                const double x=a[k],y=b[k];
                a[k]=c*x+s*y;
                b[k]=c*y-s*x;
            }
        }
    }
}

struct Block {
    Side ab,cd;
    int offset,begin=0,end=0;
    std::vector<std::pair<int,int>> opposite;
    Block(const Catalog& cat,const Shape& shape,int start):
        ab(cat,shape.count[0],shape.count[1]),cd(cat,shape.count[2],shape.count[3]),offset(start) {
        for (int i=0;i<ab.width;++i)
            if (ab.local[i]==1) opposite.emplace_back(i,ab.flipped[i]);
    }
};

struct Tile {
    int block, type, offset, size;
    int column[lanes]{};
};
struct Slab { int block, first, size; };
struct Point { int z,p; bool full; };
struct Phase { double re,im; };
struct Kernel {
    Catalog cat;
    Layout layout;
    int n,threads,max_cd=0,pack_count=0;
    std::vector<Rotation> rot;
    std::vector<Block> blocks;
    std::vector<Tile> tiles;
    std::vector<Slab> slabs;
    std::vector<std::pair<int,int>> groups;
    std::vector<Point> points;
    Phase phase[2*max_n][4*max_n]{};
    std::unique_ptr<Pack[]> work, scratch;

    Kernel(int size,int spin,double dt,const double* z,const double* w,int nt):
        cat(size),layout(cat,spin),n(size),threads(nt) {
        check(threads>0 && threads<=omp_get_thread_limit(),"OpenMP thread count");
        check(dt>0 && std::isfinite(dt),"time step");
        const int np=2*n-1, last=n*np-1;
        for (int i=0;i<n;++i) rot.emplace_back(n,z[i],w[i],dt);
        for (int p=0;p<np;++p) for (int m=0;m<2*np;++m) {
            const double phi=(2*std::acos(-1.)/np)*((p*m)%np);
            phase[p][m]={std::cos(phi),std::sin(phi)};
        }
        for (int q=0;q<=last;++q) points.push_back({q/np,q%np,q==last});
        for (int q=last-1;q>=0;--q) points.push_back({q/np,q%np,false});
        for (int b=0;b<int(layout.blocks.size());++b) {
            blocks.emplace_back(cat,layout.blocks[b],layout.offset[b]);
            auto& block=blocks.back();
            max_cd=std::max(max_cd,block.cd.width);
            for (int a=0;a<block.ab.width;a+=lanes)
                slabs.push_back({b,a,std::min(lanes,block.ab.width-a)});
            block.begin=int(tiles.size());
            for (int kind=0;kind<4;++kind) {
                Tile t{b,kind,pack_count,0};
                for (int j=0;j<block.cd.width;++j) if (block.cd.local[j]==kind) {
                    t.column[t.size++]=j;
                    if (t.size==lanes) {
                        tiles.push_back(t);
                        pack_count+=block.ab.width;
                        t=Tile{b,kind,pack_count,0};
                    }
                }
                if (t.size) {
                    tiles.push_back(t);
                    pack_count+=block.ab.width;
                }
            }
            block.end=int(tiles.size());
        }
        // The CD pattern 10 (binary 2) pairs with 01 in block b-1.
        // Toggling orbital 0 preserves sorted order for fixed local bits.
        std::vector<int> covered(tiles.size());
        for (int b=0;b<int(blocks.size());++b) {
            const auto& g=blocks[b];
            int prior=b ? blocks[b-1].begin : -1;
            for (int j=g.begin;j<g.end;++j) {
                const auto& t=tiles[j];
                if (t.type==1) continue;
                int mate=-1;
                if (t.type==2) {
                    check(b>0,"missing reverse exchange block");
                    const auto& h=blocks[b-1];
                    while (prior<h.end && tiles[prior].type!=1) ++prior;
                    check(prior<h.end && tiles[prior].size==t.size,"unmatched CD tile");
                    mate=prior++;
                    for (int i=0;i<t.size;++i)
                        check(g.cd.flipped[t.column[i]]==tiles[mate].column[i],"CD permutation");
                    ++covered[mate];
                }
                groups.emplace_back(j,mate);
                ++covered[j];
            }
            if (b) for (const auto& pair:g.opposite) {
                const auto& h=blocks[b-1];
                check(pair.second<h.ab.width && h.ab.local[pair.second]==2 &&
                      h.ab.flipped[pair.second]==pair.first,"AB permutation");
            }
        }
        for (int count:covered) check(count==1,"incomplete tile coverage");
        work.reset(new Pack[pack_count]);
        scratch.reset(new Pack[size_t(max_cd)*threads]);
    }

    // Each slab holds up to four independent AB rows. Their CD transforms
    // are done entirely in one cache-local scratch array. The transpose
    // writes contiguous 64-byte tiles in the other orientation.
    template<bool inverse>
    void slab(double* x, Pack* buffer, const Slab& s, const Rotation& r, const Phase* phases) {
        const auto& g=blocks[s.block];
        const int cols=g.cd.width;
        double* base=x+2*(g.offset+s.first*cols);
        if (!inverse) {
            for (int i=0;i<lanes;++i) {
                const int row=std::min(i,s.size-1);
                const Phase* lookup=phases+g.ab.angular[s.first+row];
                const double* src=base+2*row*cols;
                for (int j=0;j<cols;++j) {
                    const auto [u,v]=lookup[g.cd.angular[j]];
                    const double a=src[2*j], b=src[2*j+1];
                    buffer[j].data[2*i]=u*a+v*b;
                    buffer[j].data[2*i+1]=u*b-v*a;
                }
            }
            rotate<false>(buffer,g.cd,r);
        }
        for (int id=g.begin;id<g.end;++id) {
            const auto& t=tiles[id];
            auto* target=work.get()+t.offset+s.first;
            if (!inverse) {
                for (int i=0;i<s.size;++i) {
                    for (int k=0;k<lanes;++k) {
                        const auto* col=buffer[t.column[k]].data;
                        target[i].data[2*k]=col[2*i];
                        target[i].data[2*k+1]=col[2*i+1];
                    }
                }
            } else {
                for (int i=0;i<lanes;++i) {
                    const auto* src=target[std::min(i,s.size-1)].data;
                    for (int k=0;k<t.size;++k) {
                        auto* col=buffer[t.column[k]].data;
                        col[2*i]=src[2*k];
                        col[2*i+1]=src[2*k+1];
                    }
                }
            }
        }
        if (inverse) {
            rotate<true>(buffer,g.cd,r);
            for (int i=0;i<s.size;++i) {
                const Phase* lookup=phases+g.ab.angular[s.first+i];
                double* dst=base+2*i*cols;
                for (int j=0;j<cols;++j) {
                    const auto [u,v]=lookup[g.cd.angular[j]];
                    const double a=buffer[j].data[2*i], b=buffer[j].data[2*i+1];
                    dst[2*j]+=u*a-v*b;
                    dst[2*j+1]+=u*b+v*a;
                }
            }
        }
    }

    void inward(const Tile& t,const Rotation& r,const Rotation::Delta& delta) {
        const auto& ab=blocks[t.block].ab;
        Pack* data=work.get()+t.offset;
        rotate<false>(data,ab,r);
        for (int i=0;i<ab.width;++i) {
            const double scale=delta.factor[t.type][ab.local[i]];
            for (double& u:data[i].data) u*=scale;
        }
    }

    void action(std::pair<int,int> ids,const Rotation& r,const Rotation::Delta& delta) {
        const auto& t=tiles[ids.first];
        const auto& g=blocks[t.block];
        inward(t,r,delta);
        if (ids.second>=0) {
            const auto& other=tiles[ids.second];
            inward(other,r,delta);
            // Occupied f0,f3 -> f1,f2 on orbital 0. In flavor order, the
            // parity is (-1)^(N0-1+N2) = (-1)^(n-1) in either spin sector.
            const double parity=sign(n-1);
            for (auto [i,j]:g.opposite) {
                auto* a=work[t.offset+i].data;
                auto* b=work[other.offset+j].data;
                #pragma omp simd
                for (int k=0;k<2*lanes;++k) {
                    const double combined=delta.exchange*(a[k]+parity*b[k]);
                    a[k]=combined;
                    b[k]=parity*combined;
                }
            }
            rotate<true>(work.get()+other.offset,blocks[other.block].ab,r);
        }
        rotate<true>(work.get()+t.offset,g.ab,r);
    }

    void apply(double* x,int steps) {
        // Disjoint writes inside each pass; barriers separate the three
        // orientations. Add U^dagger (K-I) U x without rotating I itself.
        #pragma omp parallel num_threads(threads)
        {
            Pack* buffer=scratch.get()+size_t(max_cd)*omp_get_thread_num();
            for (int step=0;step<steps;++step) for (const auto point:points) {
                const auto& r=rot[point.z];
                const auto& delta=point.full ? r.full : r.half;
                #pragma omp for schedule(static,4)
                for (int i=0;i<int(slabs.size());++i)
                    slab<false>(x,buffer,slabs[i],r,phase[point.p]);
                #pragma omp for schedule(static,4)
                for (int i=0;i<int(groups.size());++i)
                    action(groups[i],r,delta);
                #pragma omp for schedule(static,4)
                for (int i=0;i<int(slabs.size());++i)
                    slab<true>(x,buffer,slabs[i],r,phase[point.p]);
            }
        }
    }
};
} // namespace tg
