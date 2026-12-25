#pragma once
// CUDA-independent descriptor compiler. The public matrix ABI is row-major.
// All uploaded operators, including materialized harmonic bands, are column-major.
#include "engine.h"
#include <algorithm>
#include <climits>
#include <cmath>
#include <cstring>
#include <limits>
#include <map>
#include <stdexcept>
#include <tuple>
#include <vector>

namespace dqcuda {
inline void plan_require(bool condition, const char* message) {
    if (!condition) throw std::invalid_argument(message);
}
struct PlanComplex { double x, y; };
struct PairTensorTerm { int q, p; double weight; };
struct TensorSpan { size_t first; int count; };
struct OperatorEntry {
    dq_cuda_channel_desc desc{};
    int offset = 0, spin_index = -1;
    std::vector<int> left, right;
    // Multiplet-major, then ascending M; offsets index HostOperatorPlan::terms.
    std::vector<TensorSpan> tensors;
};
struct HostOperatorPlan {
    int n, width, max_rank = 0, spin_count = 0;
    bool legacy = false, insertions = false, gevp = false;
    unsigned families = 0;
    std::vector<OperatorEntry> entries;
    std::vector<PlanComplex> matrices;
    std::vector<PairTensorTerm> terms;
    // CSR inverse of the orbital partner map. A nonzero coefficient at (q,x)
    // belongs to row (q,partner[q,x]); no symmetry of those coefficients is assumed.
    std::vector<int> inverse_offsets, inverse_orbitals;

    HostOperatorPlan(const dq_cuda_tables& t, const dq_cuda_operator_plan& p)
        : n(t.n), width(p.width) {
        plan_require(n > 0 && n <= INT_MAX/2 && 4LL*n*n <= INT_MAX &&
                     p.count > 0 && width > 0 && width <= INT_MAX/3 &&
                     p.count <= width && p.channels && p.lmax >= 0 && p.lmax < INT_MAX/2 &&
                     p.nmatrices >= 0 && (!p.nmatrices || p.matrices), "invalid operator plan");
        const int d = 2*n;
        const size_t dd = size_t(d)*d;
        plan_require(size_t(p.nmatrices) <= matrices.max_size()/dd,
                     "operator matrix storage size overflow");
        matrices.resize(size_t(p.nmatrices)*dd);
        // memcpy avoids imposing an effective C++ type on caller-owned complex128.
        const auto* bytes = static_cast<const unsigned char*>(p.matrices);
        for (int i=0; i<p.nmatrices; ++i)
            for (int r=0; r<d; ++r)
                for (int col=0; col<d; ++col) {
                    PlanComplex a;
                    std::memcpy(&a, bytes+((size_t(i)*d+r)*d+col)*sizeof(a), sizeof(a));
                    plan_require(std::isfinite(a.x) && std::isfinite(a.y),
                                 "nonfinite operator matrix");
                    matrices[size_t(i)*dd+r+size_t(col)*d] = a;
                }

        std::map<std::tuple<int,int,int>,std::vector<int>> band_ids;
        auto components = [&](int first, const dq_cuda_channel_desc& s) {
            int count = s.avg_spatial ? 2*s.ell+1 : 1;
            if (first >= 0) {
                plan_require(first <= p.nmatrices-count, "matrix component range outside plan");
                std::vector<int> ids;
                for (int j=0; j<count; ++j) ids.push_back(first+j);
                return ids;
            }
            plan_require(p.bands && (s.valley_sign == 1 || s.valley_sign == -1),
                         "missing angular bands or invalid valley sign");
            auto key = std::make_tuple(s.ell,s.avg_spatial,s.valley_sign);
            auto existing = band_ids.find(key);
            if (existing != band_ids.end()) return existing->second;
            plan_require(size_t(p.lmax+1) <= std::numeric_limits<size_t>::max()/
                         sizeof(double)/size_t(n)/size_t(p.lmax+1), "angular band storage overflow");
            std::vector<int> ids;
            for (int diff=0; diff<=(s.avg_spatial ? s.ell : 0); ++diff)
                for (int trans=0; trans<=(diff!=0); ++trans) {
                    size_t base = matrices.size();
                    plan_require(base/dd < INT_MAX && dd <= matrices.max_size()-base,
                                 "generated matrix storage overflow");
                    ids.push_back(int(base/dd));
                    matrices.resize(base+dd);
                    const double* band = p.bands+(size_t(s.ell)*(p.lmax+1)+diff)*n;
                    for (int orb=0; orb<n-diff; ++orb) {
                        plan_require(std::isfinite(band[orb]), "nonfinite angular band");
                        for (int valley=0; valley<2; ++valley) {
                            int lo=2*orb+valley, hi=lo+2*diff;
                            matrices[base+(trans?lo:hi)+size_t(trans?hi:lo)*d] =
                                {band[orb]*(valley?s.valley_sign:1),0.};
                        }
                    }
                }
            band_ids.emplace(key,ids);
            return ids;
        };
        int offset=0;
        for (int ch=0; ch<p.count; ++ch) {
            entries.emplace_back();
            auto& e=entries.back();
            e.desc=p.channels[ch]; e.offset=offset;
            const auto& s=e.desc;
            plan_require(s.opcode>=OP_SPIN_FLIP_1BODY && s.opcode<=OP_PAIR_STRESS_GEVP &&
                         std::isfinite(s.scale) && (s.component==0 || s.component==1) &&
                         (s.avg_spatial==0 || s.avg_spatial==1) && s.left_matrix>=-1 &&
                         s.left_matrix<p.nmatrices && s.right_matrix>=-1 &&
                         s.right_matrix<p.nmatrices && s.legacy_slot>=-1,
                         "invalid operator descriptor");
            int expected=1;
            if (s.opcode==OP_PAIR_SINGLET_BLOCK) {
                int k=1+(n>=3)+(n>=5);
                expected=k*k;
            }
            if (s.opcode==OP_PAIR_STRESS_GEVP) {
                const int k=1+(n>=4);
                const int nm=s.avg_spatial?5:1;
                plan_require(n>=2 && s.ell>=0 && s.ell<=4 && s.scale==1. &&
                             s.legacy_slot==-1 && s.left_matrix>=0 && s.right_matrix==-1 &&
                             s.left_matrix<=p.nmatrices-k*nm, "invalid pair stress GEVP descriptor");
                expected=k*k;
                gevp=true;
                for (int j=0; j<k; ++j)
                    for (int m=0; m<nm; ++m) {
                        const int M=s.avg_spatial?m-2:s.ell-2, J=n-1-2*j;
                        const int first=j?2*n-1:0;
                        plan_require(first+2*J<t.modes, "pair tensor exceeds physics mode table");
                        const PlanComplex* a=matrices.data()+size_t(s.left_matrix+j*nm+m)*dd;
                        long double norm=0.;
                        size_t begin=terms.size();
                        for (int q=0; q<d; ++q)
                            for (int v=0; v<d; ++v) {
                                auto w=a[q+size_t(v)*d];
                                plan_require(w.y==0., "pair tensor coefficients must be finite real");
                                if (w.x==0.) continue;
                                plan_require(q<=2*J && v<=2*J && q-v==M,
                                             "pair tensor has invalid magnetic support");
                                norm+=static_cast<long double>(w.x)*w.x;
                                terms.push_back({first+q,first+v,w.x});
                            }
                        plan_require(std::abs(norm-1.L)<1e-12L, "pair tensor must have unit norm");
                        plan_require(M!=0 || a[2*J+size_t(2*J)*d].x>0.,
                                     "pair tensor M=0 must use the positive quadrupole convention");
                        e.tensors.push_back({begin,int(terms.size()-begin)});
                    }
            }
            if (s.legacy_slot>=0) {
                int i=s.legacy_slot;
                bool valid=false;
                if (i<=4)
                    valid=s.opcode==OP_SPIN_FLIP_1BODY && s.ell==(i<=2?i:i-2) &&
                          s.valley_sign==(i<=2?-1:1) && s.scale==1. && s.avg_spatial==int(t.avg);
                else if (i<=7)
                    valid=s.opcode==OP_DIAG_1BODY && s.ell==i-5 && s.valley_sign==(i==7?1:-1) &&
                          s.spin_sign==(i==7?1:-1) && s.scale==1. && !s.avg_spatial;
                else if (i==8) valid=s.opcode==OP_SPIN_RAISING_PURE && s.rank==2 && s.scale==2.;
                else if (i==9)
                    valid=s.opcode==OP_SPIN_RAISING_INSERTED && s.rank==2 && s.ell==1 &&
                          s.valley_sign==-1 && s.scale==1. && s.avg_spatial==int(t.avg);
                else if (i==10) valid=s.opcode==OP_PAIR_SINGLET_BLOCK && s.scale==1.;
                else if (i==19) valid=s.opcode==OP_PAIR_STRESS && s.scale==1.;
                plan_require(valid && !s.component && s.left_matrix==-1 && s.right_matrix==-1,
                             "legacy slot does not match operator descriptor");
                families|=i<8?1u:(i<10?2u:4u);
            } else if (s.opcode==OP_PAIR_SINGLET_BLOCK || s.opcode==OP_PAIR_STRESS) {
                plan_require(s.component==0, "pair-family imaginary output is not implemented");
                families|=4u;
            } else if (s.opcode>=OP_SPIN_RAISING_PURE && s.opcode<=OP_SPIN_RAISING_CUSTOM_MATRIX) {
                plan_require(s.rank>=1 && s.rank<=d, "operator rank must lie in 1..2N");
                if (s.opcode==OP_SPIN_RAISING_PURE)
                    plan_require(s.ell>=0 && s.ell<INT_MAX/2, "invalid spin-raising angular degree");
                max_rank=std::max(max_rank,s.rank);
                insertions|=s.opcode!=OP_SPIN_RAISING_PURE;
                e.spin_index=spin_count++;
            }
            if (s.legacy_slot<0 && (s.opcode<=OP_DIAG_1BODY ||
                    s.opcode==OP_SPIN_RAISING_INSERTED || s.opcode==OP_SPIN_RAISING_CUSTOM_MATRIX)) {
                plan_require(s.ell>=0 && s.ell<=p.lmax,"angular degree outside plan");
                if (s.opcode==OP_DIAG_1BODY)
                    plan_require(s.spin_sign==1 || s.spin_sign==-1,"invalid diagonal spin sign");
                e.left=components(s.left_matrix,s);
                e.right=components(s.right_matrix,s);
            }
            plan_require(s.width==expected && s.width<=width-offset,"operator channel width mismatch");
            offset+=s.width;
        }
        plan_require(offset==width,"operator plan output width mismatch");
        legacy=families!=0;
        if (gevp) compile_inverse(t);
    }
private:
    void compile_inverse(const dq_cuda_tables& t) {
        plan_require(t.pair && t.partner && t.modes>0 && t.modes<=INT_MAX/n,
                     "missing or oversized pair coefficient table");
        int rows=t.modes*n;
        inverse_offsets.assign(size_t(rows)+1,0);
        for (int i=0; i<rows; ++i) {
            int b=t.partner[i];
            plan_require(std::isfinite(t.pair[i]) && b>=0 && b<n, "invalid pair coefficient table");
            if (t.pair[i]!=0.) ++inverse_offsets[(i/n)*n+b+1];
        }
        for (int i=0; i<rows; ++i) inverse_offsets[i+1]+=inverse_offsets[i];
        inverse_orbitals.resize(inverse_offsets.back());
        auto next=inverse_offsets;
        for (int i=0; i<rows; ++i)
            if (t.pair[i]!=0.) inverse_orbitals[next[(i/n)*n+t.partner[i]]++]=i%n;
    }
};
} // namespace dqcuda
