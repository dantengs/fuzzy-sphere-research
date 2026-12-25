// Use the same CAR and contact compiler, without the scalar-only trace rule.
#include <cfloat>
#include "scalar_norm.cpp"

namespace {
using Small = std::array<R,2>;
int charge(X x) {
    // n0+n1-N in local order 0231
    const int value = pop(x & 0x9999999999999999ULL) - pop(x)/2;
    check(value==1 || value==-1);
    return value;
}

struct CurrentAverage {
    // For J the stabilizer reduction has a charge-dependent weight.
    // For T reuse the ordinary singlet integral.
    const Rotation rot;
    const bool current;
    explicit CurrentAverage(const States& v,int ell): rot(v,2),current(ell==1) {}
    bool project(X x,Small& out) const {
        if (!current) {
            Row t{};
            if (!rot.project(x,t)) return false;
            out={t[0],t[1]};
            return true;
        }
        auto it=rot.blocks.find(group(x));
        if (it==rot.blocks.end()) return false;
        const int a=charge(x),singles=pop((x^(x>>1)) & halves);
        const int m=singles/2;
        check(singles%2==0 && m<W);
        out.fill(0);
        for (const auto &z:it->second.states) {
            const X y=z.first,diff=x^y;
            const int distance=pop(diff),h=distance/4;
            check(distance%4==0 && h<=m);
            const bool negative=pop(((x&neg_first)|(y&neg_second))&diff)&1;
            const R angle=(a*charge(y)+3*R(m-2*h)/(m+4))/10;
            const R weight=(negative ? -1 : 1)*rot.beta[m][h]*angle;
            for (int j=0;j<2;++j) out[j]+=weight*z.second[j];
        }
        return true;
    }
};

struct Table {
    const CurrentAverage& rot;
    std::vector<X> tags;
    std::vector<Small> values;
    Table(const CurrentAverage& r,int n):rot(r),tags(std::size_t(1)<<(n<8?15:20),empty_key),
                                        values(tags.size()) {}
    const Small* get(X x) {
        auto j=mix(x)&(tags.size()-1);
        if (tags[j]!=x) {
            if (!rot.project(x,values[j])) return nullptr;
            tags[j]=x;
        }
        return &values[j];
    }
};

States states(const Model& model,int ell) {
    const int n=model.n;
    std::unordered_map<X,R> seed;
    auto add=[&](const Transition& op) {
        X y; R w;
        check(op.apply(model.filled,y,w));
        if (w!=0) seed[y]+=w;
    };
    if (ell==1) {
        for (int i=0;i<n;++i) {
            const R mag=R(2*i+1-n)/2;
            // c^+_f c_i on F as a two-body term with the other occupied
            // flavor as spectator. Test the sign with the explicit ket.
            for (int f:{0,3}) {
                const X from=site(i,f),to=site(i,f==0?2:1),watch=site(i,3-f);
                const Transition op(to,watch,from,watch,mag);
                add(op);
                if (mag!=0) check(seed.at(model.filled^from^to)==mag);
            }
        }
    } else {
        for (int t=0;t<model.u;++t) {
            const int z=t+1-n;
            const R q=R(3*z*z-n*(n-1))/(n*(n-1));
            for (int i=std::max(0,t+1-n);i<=std::min(t,n-1);++i) {
                for (int j=std::max(0,t+1-n);j<=std::min(t,n-1);++j) {
                    add(Transition(site(i,1),site(t-i,2),site(j,0),site(t-j,3),
                                   q*model.waves[0][t][i]*model.waves[0][t][j]));
                }
            }
        }
    }
    States both;
    for (const auto& p:seed) {
        auto& v=both[p.first];
        v[0]+=p.second;
        v[1]-=p.second*model.u;
        for (const auto& rule:model.rules) {
            X y; R w;
            if (rule.apply(p.first,y,w)) both[y][1]+=p.second*w;
        }
    }
    return both;
}

void probe(int n,int ell,int leg,bool backward,double* dst,std::uint64_t *count) {
    Model m(n,0);
    // Rules are emitted by increasing t, then both orbital indices,
    // then eight flavor terms. Extract exactly one full local component.
    std::size_t start=0;
    const auto span=[&](int t) {
        const int length=std::min(t+1,2*n-1-t);
        return std::size_t(8*length*length);
    };
    for (int t=0;t<leg;++t) start+=span(t);
    check(start+span(leg)<=m.rules.size());
    m.local.assign(m.rules.begin()+start,m.rules.begin()+start+span(leg));
    if (backward) {
        std::reverse(m.rules.begin(),m.rules.end());
        std::reverse(m.local.begin(),m.local.end());
    }
    m.width=2;
    const States all=states(m,ell);
    std::vector<X> order;
    order.reserve(all.size());
    for (const auto& p:all) order.push_back(p.first);
    std::sort(order.begin(),order.end());
    if (backward) std::reverse(order.begin(),order.end());
    std::array<Sum,12> sums{};
    {
        CurrentAverage average(all,ell);
        for (X x:order) {
            Small g{};
            average.project(x,g);
            auto& a=all.at(x);
            for (int i=0;i<2;++i)
                for (int j=0;j<2;++j) sums[2*i+j].add(a[i]*g[j]);
        }
    }
    CurrentAverage local(m.local_image(all),ell);
    Table cache(local,n);
    for (X x:order) {
        const auto& row=all.at(x);
        if (row[0]==0 && row[1]==0) continue;
        Small right{},right2{};
        if (const auto *p=cache.get(x)) right=*p;
        R self=-m.u;
        for (const auto& rule:m.rules) {
            X y; R w;
            if (!rule.apply(x,y,w)) continue;
            if (x==y) { self+=w; continue; }
            if (const auto *p=cache.get(y)) {
                for (int j=0;j<2;++j) right2[j]+=w*(*p)[j];
            }
        }
        // Return raw, unweighted components. No scalar multiplicity here.
        for (int i=0;i<2;++i) {
            for (int j=0;j<2;++j) {
                sums[4+2*i+j].add(row[i]*right[j]);
                sums[8+2*i+j].add(row[i]*(right2[j]+self*right[j]));
            }
        }
    }
    for (int i=0;i<12;++i) {
        dst[i]=double(sums[i].total);
        dst[12+i]=double(sums[i].total-R(dst[i]));
        check(std::isfinite(dst[i]) && std::isfinite(dst[12+i]));
        check(R(dst[i])+R(dst[12+i])==sums[i].total);
    }
    count[0]=all.size();
    count[1]=local.rot.blocks.size();
    count[2]=m.rules.size();
    count[3]=m.local.size();
    count[4]=LDBL_MANT_DIG;
}
} // namespace

extern "C" int scale_norm(int n,int ell,int t,int backward,double* dst,std::size_t nout,
                          std::uint64_t *count,std::size_t ncount) {
    try {
        if (n<3 || n>12 || (ell!=1 && ell!=2) || t<0 || t>=2*n-1 ||
            (backward!=0 && backward!=1) || !dst || !count || nout!=24 || ncount!=5)
            return 2;
        probe(n,ell,t,backward==1,dst,count);
        return 0;
    } catch (...) {
        return 1;
    }
}
