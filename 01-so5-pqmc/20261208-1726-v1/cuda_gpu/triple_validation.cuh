#pragma once
#include "plan_validation.cuh"
#include <array>

namespace dqcuda {
struct TripleEntry {
    dq_cuda_triple_channel_desc desc;
    int offset, pure_index;
};

struct HostTriplePlan {
    int n, width, pure_count=0, max_ra=0, max_rb=0;
    bool onebody=false;
    // SVD slots 0 and 1 are (m,2) and (1,2).
    std::array<int,2> ranks{};
    std::array<bool,2> exclusions{};
    std::array<int,4> singlet_ranks{};
    std::vector<TripleEntry> entries;
    std::vector<dq_cuda_triple_term> terms;
    std::vector<PlanComplex> matrices;

    HostTriplePlan(int nn, const dq_cuda_triple_plan& p): n(nn),width(p.width) {
        plan_require(n>0 && n<INT_MAX/4 && 4LL*n*n<=INT_MAX && p.count>0 &&
                     p.count<=width && width<=INT_MAX/3 && p.channels && p.nterms>=0 &&
                     (!p.nterms || p.terms) && p.nmatrices>=0 && (!p.nmatrices || p.matrices),
                     "invalid triple plan dimensions");
        int d=2*n;
        size_t dd=size_t(d)*d;
        plan_require(size_t(p.nmatrices)<=matrices.max_size()/dd,"triple matrix size overflow");
        matrices.resize(size_t(p.nmatrices)*dd);
        auto* bytes=static_cast<const unsigned char*>(p.matrices);
        for (int k=0;k<p.nmatrices;++k) for (int r=0;r<d;++r) for (int c=0;c<d;++c) {
            auto& target=matrices[size_t(k)*dd+r+size_t(c)*d];
            std::memcpy(&target,bytes+(size_t(k)*dd+size_t(r)*d+c)*sizeof(target),sizeof(target));
            plan_require(std::isfinite(target.x) && std::isfinite(target.y),"nonfinite triple matrix");
        }
        if (p.nterms) terms.assign(p.terms,p.terms+p.nterms);
        for (const auto& t:terms)
            plan_require(t.late>=0 && t.late<p.nmatrices && t.mid>=0 && t.mid<p.nmatrices &&
                         t.early>=0 && t.early<p.nmatrices && std::isfinite(t.real) &&
                         std::isfinite(t.imag),"invalid triple term");
        int offset=0;
        for (int k=0;k<p.count;++k) {
            const auto& s=p.channels[k];
            plan_require(std::isfinite(s.scale) && (s.component==0 || s.component==1) &&
                         s.width>0 && s.width<=width-offset && s.first_term>=0 &&
                         s.nterms>=0 && s.first_term<=p.nterms-s.nterms,"invalid triple descriptor");
            int index=-1;
            if (s.opcode==1) {
                plan_require(s.rank1>=1 && s.rankm>=1 && s.rank1<=d-s.rankm &&
                             s.width==1 && s.conjugate_sign==1 && !s.nterms,"invalid pure triple");
                int ra=std::max(s.rank1,s.rankm), rb=std::min(s.rank1,s.rankm);
                int edge=s.rank1>=s.rankm?1:0;
                ranks[edge]=std::max(ranks[edge],ra);
                exclusions[edge]|=rb<=2;
                max_ra=std::max(max_ra,ra); max_rb=std::max(max_rb,rb);
                index=pure_count++;
            } else if (s.opcode==2) {
                auto sign=[](int x){return x==-1 || x==1;};
                plan_require((s.kind==0 || s.kind==1) && s.nterms>0 && s.width==1+2LL*s.nterms &&
                             sign(s.sm) && sign(s.s1) && sign(s.s2) && sign(s.conjugate_sign),
                             "invalid one-body triple");
                onebody=true;
            } else {
                plan_require(s.opcode==3 && s.kind>=0 && s.kind<=3 && s.rank1>=1 &&
                             s.rank1<=d && s.width==1 && !s.nterms && s.conjugate_sign==1 &&
                             (s.kind!=1 || n>=3) && (s.kind!=2 || n>=5) && (s.kind!=3 || n>=2),
                             "invalid pair-singlet triple");
                ranks[1]=std::max(ranks[1],s.rank1);
                exclusions[1]|=s.rank1>1;
                singlet_ranks[s.kind]=std::max(singlet_ranks[s.kind],s.rank1);
            }
            entries.push_back({s,offset,index}); offset+=s.width;
        }
        plan_require(offset==width,"triple output width mismatch");
    }
};
}
