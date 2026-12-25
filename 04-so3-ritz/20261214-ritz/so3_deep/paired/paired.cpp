// Common orbital-occupation sampling. No numerical table, spectrum or
// reference state enters either the trial masses or the operator insertion.
#include "orbit.cpp"
#include <map>

namespace {
X pattern(X x,int n) {
    X key=0;
    for (int i=n-1;i>=0;--i)
        key=key*5+pop((x>>(4*i))&15);
    return key;
}

int pair_index(X occupied) {
    check(pop(occupied)==2);
    const int a=__builtin_ctzll(occupied);
    occupied&=occupied-1;
    return a/4+__builtin_ctzll(occupied)/4;
}

// Exact two-node trace for ell=0 and 1 at M=0. Integer weights share
// denominator 3(2k+1). Keep the full recurrence unchanged.
void measure_terms(Model& m,int alternate) {
    check(m.ell==0 || m.ell==1);
    const int n=m.n,mu3=n*(n-1);
    int k=0;
    while (3*(k+1)*(k+1)<=mu3) ++k;
    const int lo=n-1+k,hi=n+k,den=3*(2*k+1);
    int a=m.u*(3*(k+1)*(k+1)-mu3),b=m.u*(mu3-3*k*k);
    check(hi<m.u && a>0 && b>=0 && a+b==m.u*den);
    check(3*(a*k*k+b*(k+1)*(k+1))==m.u*den*mu3);
    m.local.clear();
    if (!alternate) {
        for (auto t:m.rules) {
            const int z=pair_index(t.from);
            check(z==pair_index(t.to));
            const int num=z==lo ? a:(z==hi ? b:0);
            if (num) {
                t.coefficient*=R(num)/den;
                m.local.push_back(t);
            }
        }
    } else {
        // Reference: independent binomial weights, separate ordered
        // density terms and one-triangle pair removal and creation.
        auto binom=[](int l,int r) {
            R z=1;
            for (int j=1;j<=r;++j) z=z*(l+1-j)/j;
            return z;
        };
        for (int t:{hi,lo}) {
            R weight=R(t==lo ? a:b)/den;
            if (weight==0) continue;
            auto wave=[&](int q){
                return std::sqrt(binom(n-1,q)*binom(n-1,t-q)/binom(2*n-2,t));
            };
            for (int i=n-1;i>=t+1-n;--i) for (int j=n-1;j>=t+1-n;--j) {
                R val=weight*wave(i)*wave(j);
                for (int f=0;f<4;++f) for (int g=f+1;g<4;++g)
                    m.local.emplace_back(site(i,f),site(t-i,g),site(j,f),site(t-j,g),2*val);
                for (int f:{0,1}) for (int g:{0,1})
                    m.local.emplace_back(site(i,f),site(t-i,3-f),site(j,g),site(t-j,3-g),-val);
            }
        }
    }
    check(!m.local.empty());
}

struct Interface {
    virtual ~Interface()=default;
    virtual std::size_t size() const=0;
    virtual void profile(X* key,X* count,R* mass,R* norms) const=0;
    virtual void collect(const X* mask,R* out,R* exact,X* stats) const=0;
    const int n,ell,leg;
    int width;
    Interface(int n_,int e,int r):n(n_),ell(e),leg(r),width(0){}
};

template<int W>
struct Columns:Interface {
    using Row=std::array<R,W>;
    Model m;
    Vectors<W> p;
    std::map<X,Id> index;
    std::vector<Id> label;

    Columns(int n_,int e,int r):Interface(n_,e,r),m(n_,e,r),p(m) {
        width=m.cols;
        measure_terms(m,r);
        for (X x:m.words) index.emplace(pattern(x,n),0);
        std::size_t pos=0;
        for (auto& z:index) z.second=narrow(pos++);
        label.reserve(m.words.size());
        for (X x:m.words) label.push_back(index.at(pattern(x,n)));
    }
    std::size_t size() const override {return index.size();}
    void profile(X* key,X* count,R* mass,R* norms) const override {
        for (auto z:index) {
            key[z.second]=z.first;
            count[z.second]=0;
        }
        std::vector<Sum> total(size());
        for (std::size_t i=0;i<m.words.size();++i) {
            Id tag=label[i];
            ++count[tag];
            for (int j=0;j<width;++j) total[tag].add(p.q[i][j]*p.q[i][j]);
        }
        for (std::size_t i=0;i<size();++i) {
            mass[i]=total[i].total;
            check(std::isfinite(mass[i]) && mass[i]>=0 && count[i]>0);
        }
        std::copy(p.lengths.begin(),p.lengths.end(),norms);
    }

    // mask is a vector of unique indices to evaluate, sorted by pattern.
    // The MC weights and actual draws are supplied only at aggregation.
    void collect(const X* mask,R* out,R* exact,X* stats) const override {
        const int b=width,bb=b*b;
        std::vector<Id> pos(size());
        std::size_t used=0;
        for (std::size_t i=0;i<size();++i) {
            check(mask[i]<=1 && (!leg || mask[i]==1));
            pos[i]=mask[i]?narrow(used++):std::numeric_limits<Id>::max();
        }
        check(used>0 && used<=size());
        std::fill_n(out,used*2*bb,R(0));
        auto add=[&](Id id,int which,const Row& x,const Row& y){
            const Id j=pos[id];
            if (j==std::numeric_limits<Id>::max()) return;
            R* ptr=out+(std::size_t(j)*2+which)*bb;
            for (int i=0;i<b;++i) if (x[i]!=0)
                for (int k=0;k<b;++k) ptr[i*b+k]+=x[i]*y[k];
        };
        std::vector<Sum> total(bb);
        auto rot=std::make_unique<Orbit<W>>(m.words,p.q,b,ell);
        for (std::size_t i=0;i<m.words.size();++i) {
            Row z{};
            if (!rot->apply(m.words[i],z)) continue;
            const Row& x=p.q[i];
            if (leg) add(label[i],0,z,x);
            else add(label[i],0,x,z);
            for (int j=0;j<b;++j) if (x[j]!=0)
                for (int k=0;k<b;++k) total[j*b+k].add(x[j]*z[k]);
        }
        for (int j=0;j<bb;++j) exact[j]=total[j].total;
        stats[0]=m.words.size();
        stats[1]=m.edges.size();
        stats[2]=m.local.size();
        stats[3]=used;
        stats[4]=LDBL_MANT_DIG;
        // Always form the entire right image before filtering any labels.
        // D* does not commute with the orbital-occupancy projector.
        if (!leg) rot.reset();
        Image<W> y(p);
        stats[5]=y.words.size();
        if (!leg) {
            Orbit<W> rhs(y.words,y.rows,b,ell);
            for (std::size_t i=0;i<m.words.size();++i) {
                if (!mask[label[i]]) continue;
                Row z{};
                if (rhs.apply(m.words[i],z)) add(label[i],1,p.q[i],z);
            }
        } else {
            // Independent direction: transfer R to the left and include
            // every propagated word with a compatible rotation orbit.
            for (std::size_t i=0;i<y.words.size();++i) {
                Row z{};
                if (!rot->apply(y.words[i],z)) continue;
                auto it=index.find(pattern(y.words[i],n));
                check(it!=index.end());
                add(it->second,1,z,y.rows[i]);
            }
        }
        for (std::size_t i=0;i<used*2*bb;++i) check(std::isfinite(out[i]));
        for (int j=0;j<bb;++j) check(std::isfinite(exact[j]));
    }
};
} // namespace

extern "C" void* paired_init(int n,int ell,int leg,std::uint64_t* shape,std::size_t len) {
    try {
        if (n<3 || n>12 || ell<0 || ell>1 || leg<0 || leg>1 ||
            !shape || len!=3 || LDBL_MANT_DIG<63) return nullptr;
        std::unique_ptr<Interface> ctx;
        if (ell || n<=4) ctx=std::make_unique<Columns<8>>(n,ell,leg);
        else if (n<=8) ctx=std::make_unique<Columns<24>>(n,ell,leg);
        else ctx=std::make_unique<Columns<40>>(n,ell,leg);
        shape[0]=ctx->size();
        shape[1]=ctx->width;
        shape[2]=LDBL_MANT_DIG;
        return ctx.release();
    } catch (...) {return nullptr;}
}

extern "C" void paired_close(void* v) {
    delete static_cast<Interface*>(v);
}

extern "C" int paired_profile(void* v,X* keys,X* counts,R* mass,R* norms,
                              std::size_t size,std::size_t width) {
    try {
        if (!v || !keys || !counts || !mass || !norms) return 2;
        Interface& x=*static_cast<Interface*>(v);
        if (size!=x.size() || width!=std::size_t(x.width)) return 3;
        x.profile(keys,counts,mass,norms);
        return 0;
    } catch (...) {return 1;}
}

extern "C" int paired_collect(void* v,const X* mask,std::size_t size,R* out,std::size_t len,
                              R* exact,std::size_t cols,X* stats,std::size_t ns) {
    try {
        if (!v || !mask || !out || !exact || !stats || ns!=6) return 2;
        Interface& x=*static_cast<Interface*>(v);
        if (size!=x.size() || cols!=std::size_t(x.width*x.width)) return 3;
        std::size_t used=0;
        for (std::size_t i=0;i<size;++i) {
            if (mask[i]>1) return 3;
            used+=mask[i];
        }
        if (len!=used*2*cols) return 3;
        x.collect(mask,out,exact,stats);
        return 0;
    } catch (...) {return 1;}
}
