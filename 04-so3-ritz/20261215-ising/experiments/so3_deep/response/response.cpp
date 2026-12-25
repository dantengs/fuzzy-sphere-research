// Independent insertions in the same frozen analytic scalar column geometry.
// Compile this file alone, alongside the exact pinned 2.1.0 orbit.cpp.
#include "orbit.cpp"

namespace {
// Replace the action only AFTER building all recurrence columns under H.
// leg 0 evaluates X = V-U. leg 1 evaluates A = H_density-2U and retains
// the original local D=H-U insertion, needed only for the cross moment.
void response_rules(Model& m,int leg) {
    check(m.ell==0);
    const int n=m.n;
    m.rules.clear();
    m.raising.clear();
    if (!leg) m.local.clear();
    for (int t=0;t<m.u;++t) {
        const int lo=std::max(0,t+1-n),hi=std::min(t,n-1);
        for (int i=lo;i<=hi;++i) for (int j=lo;j<=hi;++j) {
            R w=m.waves[0][t][i]*m.waves[0][t][j];
            if (!leg) {
                for (int a:{0,1}) for (int b:{0,1}) {
                    Transition term(site(i,a),site(t-i,3-a),site(j,b),site(t-j,3-b),w);
                    m.rules.push_back(term);
                    if (a==1 && b==0) m.raising.push_back(term);
                    if (t==0) {
                        term.coefficient*=m.u;
                        m.local.push_back(term);
                    }
                }
            } else {
                for (int a=0;a<4;++a) for (int b=a+1;b<4;++b)
                    m.rules.emplace_back(site(i,a),site(t-i,b),site(j,a),site(t-j,b),2*w);
            }
        }
    }
    if (leg) std::reverse(m.rules.begin(),m.rules.end());
    m.offset.clear();
    m.edges.clear();
    m.diag.clear();
    m.prepare(); // Includes the shift -U.
    if (leg) for (R& v:m.diag) v-=m.u;
    check(m.diag.size()==m.words.size() && m.offset.size()==m.words.size()+1);
    check(std::abs(m.diag.at(m.index.at(m.full)))<=1.e-12L);
    check(!m.local.empty() && (leg ? m.raising.empty():m.raising.size()>0));
}

template<int W>
void response(Model& m,int leg,double* dst,std::uint64_t* stats) {
    using Row=std::array<R,W>;
    const Vectors<W> v(m);
    const int b=m.cols;
    const std::size_t rows=m.words.size();
    stats[0]=rows;
    stats[1]=m.edges.size();
    stats[2]=LDBL_MANT_DIG;
    stats[3]=b;
    const int count=b+(3+leg)*b*b;
    std::vector<Sum> acc(count);
    for (int i=0;i<b;++i) acc[i].add(v.lengths[i]);
    auto outer=[&](int slot,const Row& x,const Row& y) {
        for (int j=0;j<b;++j) if (x[j]!=0)
            for (int k=0;k<b;++k) acc[b+(slot*b+j)*b+k].add(x[j]*y[k]);
    };
    {
        Orbit<W> singlet(m.words,v.q,b,0);
        for (std::size_t i=0;i<rows;++i) {
            Row right{};
            if (singlet.apply(m.words[i],right)) outer(0,v.q[i],right);
        }
    }
    response_rules(m,leg);
    stats[4]=m.edges.size();
    stats[5]=m.local.size();
    auto apply_inside=[&](std::size_t i,Row& out) {
        for (int k=0;k<b;++k) out[k]=m.diag[i]*v.q[i][k];
        for (std::size_t t=m.offset[i];t<m.offset[i+1];++t) {
            const Edge& edge=m.edges[t];
            const R coeff=m.strength(edge.code);
            const Row& from=v.q[edge.j];
            for (int k=0;k<b;++k) out[k]+=coeff*from[k];
        }
    };
    if (leg) {
        // A stays inside the capped support exactly. Its two appearances
        // below are full actions, no angular trace needed.
        std::vector<Row> av(rows);
        for (std::size_t i=0;i<rows;++i) {
            apply_inside(i,av[i]);
            check(std::abs(av[i][0])<1.e-12L);
        }
        {
            Orbit<W> qa(m.words,av,b,0);
            for (std::size_t i=0;i<rows;++i) {
                Row projected{};
                if (!qa.apply(m.words[i],projected)) continue;
                outer(1,v.q[i],projected);
                outer(2,av[i],projected);
            }
        }
        // Image uses only m.local and m.u, still the original D, at t=1.
        Image<W> local_d(v);
        stats[6]=local_d.words.size();
        Orbit<W> qd(local_d.words,local_d.rows,b,0);
        for (std::size_t i=0;i<rows;++i) {
            Row right{};
            if (qd.apply(m.words[i],right)) outer(3,av[i],right);
        }
    } else {
        // X on the right via t=0. An unrestricted left X includes every
        // allowed transition from two transferred pairs to three.
        Image<W> local_x(v);
        stats[6]=local_x.words.size();
        Orbit<W> qx(local_x.words,local_x.rows,b,0);
        const std::size_t slots=std::size_t(1)<<(m.n<8 ? 14:19);
        std::vector<X> tags(slots,empty_key);
        std::vector<Row> memo(slots);
        for (std::size_t i=0;i<rows;++i) {
            const X word=m.words[i];
            Row projected{};
            if (qx.apply(word,projected)) {
                Row inside{};
                apply_inside(i,inside);
                outer(1,v.q[i],projected);
                outer(2,inside,projected);
            }
            if (hcount(word)!=m.cap) continue;
            Row extra{};
            for (const auto& rule:m.raising) {
                X y=0;
                R coeff=0;
                if (!rule.apply(word,y,coeff)) continue;
                const auto id=mix(y)&(slots-1);
                if (tags[id]!=y) {
                    // On a cache miss retain a zero row for an absent block.
                    std::fill_n(memo[id].begin(),b,R(0));
                    qx.apply(y,memo[id]);
                    tags[id]=y;
                }
                for (int k=0;k<b;++k) extra[k]+=coeff*memo[id][k];
            }
            outer(2,v.q[i],extra);
        }
    }
    for (int j=0;j<count;++j) {
        R x=acc[j].total;
        check(std::isfinite(x));
        dst[j]=double(x);
        dst[j+count]=double(x-R(dst[j]));
        check(R(dst[j])+R(dst[j+count])==x);
    }
}
}

extern "C" int contact_moments(int n,int leg,double* dst,std::size_t len,
                               std::uint64_t* stats,std::size_t nstats) {
    try {
        if (n<3 || n>16 || (leg!=0 && leg!=1) || !dst ||
            !stats || nstats!=7 || LDBL_MANT_DIG<64) return 2;
        Model m(n,0,leg);
        std::size_t cols=m.cols;
        if (len!=2*(cols+(3+leg)*cols*cols)) return 3;
        if (cols<=8) response<8>(m,leg,dst,stats);
        else if (cols<=24) response<24>(m,leg,dst,stats);
        else if (cols<=40) response<40>(m,leg,dst,stats);
        else response<56>(m,leg,dst,stats);
        return 0;
    } catch (...) {return 1;}
}
