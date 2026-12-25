// Diagnostic on the retained Ritz space. The production kernel is included
// unchanged from the verified two-source snapshot, never from a search path.
#include "orbit.cpp"

namespace {
template<int K> using Small=std::array<R,K>;
template<int K> struct Rec {
    Small<K> a{};
    X word;
    int band,sign;
};

// A direct rank-one contraction cannot replace the mixed Q matrix elements.
// The second band contains every h = cap+2 configuration with the right
// orbital and flavor numbers, even when its unprojected amplitude vanishes.
template<int K> struct Support {
    using Out=Small<2*K>;
    using Site=Rec<K>;
    const Model &m;
    const bool reverse;
    std::vector<Site> row;
    std::vector<Out> projected;
    std::vector<Id> slot;
    std::size_t blocks=0,upper=0,edge=0;
    R beta[17][17]{};
    static constexpr Id none=std::numeric_limits<Id>::max();

    template<int W>
    Support(const Vectors<W>& q,const R* coeff,int leg):m(q.h),reverse(leg==1) {
        for (int l=0;l<=16;++l) for (int j=0;j<=l;++j)
            beta[l][j]=6*std::tgamma(R(l-j+2))*std::tgamma(R(j+2))/std::tgamma(R(l+4));
        std::vector<Small<K>> c(q.q.size());
        for (std::size_t i=0;i<c.size();++i) for (int a=0;a<K;++a) {
            Sum v;
            for (int j=0;j<q.b;++j) v.add(q.q[i][j]*coeff[j*K+a]);
            c[i][a]=v.total;
        }
        auto visit=[&](auto action) {
            for (int sign=0;sign<=(m.ell==1);++sign) {
                int k=m.cap/2+1;
                int a=k+int(m.ell==1 && sign==0),b=k+int(m.ell==1 && sign==1);
                auto holes=subsets(m.n,0,a,3,b);
                auto particles=subsets(m.n,2,a,1,b);
                for (std::size_t t=0;t<holes.size();++t) action(holes[t],particles[t]);
            }
        };
        visit([&](const auto& h,const auto& p){upper+=h.size()*p.size();});
        narrow(upper+c.size());
        row.reserve(upper+c.size());
        for (std::size_t i=0;i<c.size();++i) {
            Small<K> a{};
            for (int j=0;j<K;++j) a[j]=m.diag[i]*c[i][j];
            for (std::size_t z=m.offset[i];z<m.offset[i+1];++z) {
                const auto& e=m.edges[z];
                R v=m.strength(e.code);
                for (int j=0;j<K;++j) a[j]+=v*c[e.j][j];
            }
            row.push_back({a,m.words[i],0,charge(m.words[i])});
        }
        // Inverse transfer onto h=cap. Pre-index the lowering transitions by
        // their two occupied particles; the others cannot contribute.
        std::vector<std::vector<Transition>> bypair(m.n*m.n);
        for (int i=0;i<m.n;++i) for (int j=0;j<m.n;++j) {
            int t=i+j;
            auto& r=bypair[i*m.n+j];
            for (int a=std::max(0,t+1-m.n);a<=std::min(t,m.n-1);++a)
                r.emplace_back(site(a,0),site(t-a,3),site(i,1),site(j,2),
                               -m.waves[0][t][a]*m.waves[0][t][i]);
            if (reverse) std::reverse(r.begin(),r.end());
        }
        visit([&](const auto& h,const auto& p){
            for (X particles:p) {
                std::array<int,9> addresses{};
                int count=0;
                for (int i=0;i<m.n;++i) if (particles&site(i,1))
                    for (int j=0;j<m.n;++j) if (particles&site(j,2)) {
                        check(count<9);
                        addresses[count++]=i*m.n+j;
                    }
                if (reverse) std::reverse(addresses.begin(),addresses.begin()+count);
                for (X holes:h) {
                    X y=m.full^particles^holes;
                    Small<K> a{};
                    for (int i=0;i<count;++i) for (const auto& rule:bypair[addresses[i]]) {
                        X x; R v;
                        if (!rule.apply(y,x,v)) continue;
                        auto& s=c[m.index.at(x)];
                        for (int j=0;j<K;++j) a[j]+=v*s[j];
                    }
                    check(hcount(y)==m.cap+2 && std::abs(charge(y))==(m.ell==1));
                    row.push_back({a,y,K,charge(y)});
                }
            }
        });
        check(row.size()==c.size()+upper);
        auto order=[&](X a,X b){return reverse ? a>b : a<b;};
        std::sort(row.begin(),row.end(),[&](const Site& x,const Site& y) {
            X a=group(x.word),b=group(y.word);
            return a==b ? order(x.word,y.word):order(a,b);
        });
        for (std::size_t i=0;i<row.size();++i) {
            check(!i || row[i].word!=row[i-1].word);
            if (!i || group(row[i].word)!=group(row[i-1].word)) ++blocks;
        }
        std::size_t slots=1;
        while (slots<2*blocks) slots*=2;
        slot.assign(slots,none);
        projected.resize(row.size());
        for (std::size_t l=0;l<row.size();) {
            X key=group(row[l].word);
            std::size_t r=l+1;
            while (r<row.size() && group(row[r].word)==key) ++r;
            auto pos=mix(key)&(slots-1);
            while (slot[pos]!=none) pos=(pos+1)&(slots-1);
            slot[pos]=narrow(l);
            for (std::size_t i=l;i<r;++i) projected[i]=apply(row[i].word,l,r);
            l=r;
        }
    }

    Out apply(X x,std::size_t l,std::size_t r) const {
        Out z{};
        int single=pop((x^(x>>1))&halves);
        int a=charge(x),p=single/2;
        check(single%2==0 && p<=16 && std::abs(a)==(m.ell==1));
        for (std::size_t i=l;i<r;++i) {
            const Site& s=row[i];
            X y=s.word,diff=x^y;
            int d=pop(diff);
            check(d%4==0 && d/4<=p);
            int j=d/4;
            R v=beta[p][j];
            if (pop(((x&neg_first)|(y&neg_second))&diff)&1) v=-v;
            if (m.ell==1) v*=(a*s.sign+3*R(p-2*j)/(p+4))/10;
            for (int t=0;t<K;++t) z[s.band+t]+=v*s.a[t];
        }
        return z;
    }

    Out lookup(X x) {
        X key=group(x);
        std::size_t pos=mix(key)&(slot.size()-1);
        while (slot[pos]!=none && group(row[slot[pos]].word)!=key)
            pos=(pos+1)&(slot.size()-1);
        if (slot[pos]==none) {
            check(hcount(x)==m.cap+4);
            return Out{};
        }
        std::size_t l=slot[pos],r=l;
        for (;r<row.size() && group(row[r].word)==key;++r)
            if (row[r].word==x) return projected[r];
        check(hcount(x)==m.cap+4);
        ++edge;
        return apply(x,l,r);
    }
};

template<int K,int W>
void expanded(const Model& m,int leg,const R* coeff,double* dst,std::uint64_t* stats) {
    Vectors<W> v(m);
    Support<K> h(v,coeff,leg);
    using Out=typename Support<K>::Out;
    constexpr int r=2*K;
    const int b=m.cols;
    const int count=2*(b+r)*r;
    std::vector<Sum> ab(count);
    auto add=[&](int which,int start,const auto& x,int width,const Out& y) {
        for (int i=0;i<width;++i) if (x[i]!=0)
            for (int j=0;j<r;++j) ab[(which*(b+r)+start+i)*r+j].add(x[i]*y[j]);
    };
    // For the old columns the sole local D acts on the left. It includes
    // all accessible h=cap+2 terms. It commutes with the internal projector.
    for (std::size_t i=0;i<v.q.size();++i) add(0,0,v.q[i],b,h.lookup(m.words[i]));
    {
        Image<W> image(v);
        for (std::size_t i=0;i<image.words.size();++i)
            add(1,0,image.rows[i],b,h.lookup(image.words[i]));
    }
    // Independent band check for every shell, even beyond the explicit
    // control. Apply the raw cap recurrence before coefficient compression,
    // and reuse only the original orbit implementation on the inner shell.
    // Reconstruct both upper rectangles without any split-support hash.
    {
        std::vector<Small<K>> inner(m.words.size());
        for (std::size_t i=0;i<m.words.size();++i) {
            Small<W> action{};
            for (int j=0;j<b;++j) action[j]=m.diag[i]*v.q[i][j];
            for (std::size_t e=m.offset[i+1];e>m.offset[i];--e) {
                const auto& step=m.edges[e-1];
                R w=m.strength(step.code);
                for (int j=0;j<b;++j) action[j]+=w*v.q[step.j][j];
            }
            for (int k=0;k<K;++k) {
                Sum s;
                for (int j=b-1;j>=0;--j) s.add(action[j]*coeff[j*K+k]);
                inner[i][k]=s.total;
            }
        }
        Orbit<K> reference(m.words,inner,K,m.ell);
        auto verify=[&](int band,const auto& words,const auto& data) {
            std::vector<Sum> old(b*K);
            for (std::size_t i=0;i<words.size();++i) {
                Small<K> z{};
                if (!reference.apply(words[i],z)) continue;
                for (int j=0;j<b;++j) for (int k=0;k<K;++k)
                    old[j*K+k].add(data[i][j]*z[k]);
            }
            for (int j=0;j<b;++j) for (int k=0;k<K;++k) {
                R a=ab[(band*(b+r)+j)*r+k].total;
                R o=old[j*K+k].total;
                check(std::isfinite(o) && std::abs(a-o)<1.e-8L*std::max(1.L,std::abs(o)));
            }
        };
        verify(0,m.words,v.q);
        Image<W> image(v);
        verify(1,image.words,image.rows);
    }
    for (std::size_t i=0;i<h.row.size();++i) {
        const auto& s=h.row[i];
        const auto& z=h.projected[i];
        add(0,b+s.band,s.a,K,z);
        // The one central local insertion can jump up to h=cap+4 even
        // though its projected bra is built from cap and cap+2 shells.
        R diag=-m.u;
        Out t{};
        for (const auto& rule:m.local) {
            X y; R weight;
            if (!rule.apply(s.word,y,weight)) continue;
            if (y==s.word) {diag+=weight;continue;}
            const Out a=h.lookup(y);
            for (int j=0;j<r;++j) t[j]+=weight*a[j];
        }
        for (int j=0;j<r;++j) t[j]+=diag*z[j];
        add(1,b+s.band,s.a,K,t);
    }
    stats[0]=h.row.size();
    stats[1]=h.upper;
    stats[2]=h.blocks;
    stats[3]=h.edge;
    stats[4]=LDBL_MANT_DIG;
    for (int j=0;j<count;++j) {
        R a=ab[j].total;
        check(std::isfinite(a));
        dst[j]=double(a);
        dst[j+count]=double(a-R(dst[j]));
        check(R(dst[j])+R(dst[j+count])==a);
    }
}

// Full two-particle matrix in ordinary orbital-major, flavor 0,1,2,3 order.
// Take signs from the permutation into the implementation's doublet order.
void microscopic(const Model& m,double* dst,int dim) {
    std::vector<std::pair<X,int>> labels;
    Index index;
    for (int i=0;i<4*m.n;++i) for (int j=i+1;j<4*m.n;++j) {
        X a=site(i/4,i%4),b=site(j/4,j%4);
        check(index.emplace(a|b,narrow(labels.size())).second);
        labels.emplace_back(a|b,a<b ? 1:-1);
    }
    check(int(labels.size())==dim);
    std::vector<R> col(dim);
    for (int j=0;j<dim;++j) {
        std::fill(col.begin(),col.end(),R(0));
        for (const auto& rule:m.rules) {
            X y; R v;
            if (!rule.apply(labels[j].first,y,v)) continue;
            int i=index.at(y);
            col[i]+=v*labels[i].second*labels[j].second;
        }
        for (int i=0;i<dim;++i) dst[i*dim+j]=double(col[i]);
    }
}
} // namespace

extern "C" int boundary_moments(int n,int ell,int leg,const long double* coeff,
        std::size_t nc,double* dst,std::size_t len,std::uint64_t* stats,std::size_t ns) {
    try {
        if (n<3 || n>12 || ell<0 || ell>2 || (leg!=0 && leg!=1) ||
            !coeff || !dst || !stats || ns!=5 || LDBL_MANT_DIG<63) return 2;
        const int k=ell ? 1:2;
        const int b=depth*(ell ? 1:std::max(1,(n+1)/2-1));
        if (nc!=std::size_t(b*k) || len!=std::size_t(4*(b+2*k)*2*k)) return 3;
        for (std::size_t i=0;i<nc;++i) check(std::isfinite(coeff[i]));
        Model m(n,ell,leg);
        if (ell) expanded<1,8>(m,leg,coeff,dst,stats);
        else if (b<=8) expanded<2,8>(m,leg,coeff,dst,stats);
        else if (b<=24) expanded<2,24>(m,leg,coeff,dst,stats);
        else expanded<2,40>(m,leg,coeff,dst,stats);
        return 0;
    } catch (...) {return 1;}
}

extern "C" int contact_check(int n,int leg,double* dst,std::size_t len) {
    try {
        if (n<3 || n>12 || (leg!=0 && leg!=1) || !dst || LDBL_MANT_DIG<63) return 2;
        const int dim=2*n*(4*n-1);
        if (len!=std::size_t(dim*dim)) return 3;
        Model m(n,1,leg);
        microscopic(m,dst,dim);
        return 0;
    } catch (...) {return 1;}
}
