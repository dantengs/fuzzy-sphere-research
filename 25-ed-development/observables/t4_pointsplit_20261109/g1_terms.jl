# Gate 1: Terms of Φ^u_lm, direct four-flavour SphereObs vs the two-segment CoupleDecomps expansion
# (the logic of Tcc qg_terms_gate, generalised to every SO(4) component u, rank l and component m).
# usage: jl.sh g1_terms.jl N [all]     ("all": every one of the 14 weight components and every m)
include(raw"X:\research\fuzzy sphere\DQCP\fuzzysphere_template_src\src\Tcc.jl")
using .Tcc, FuzzifiED, LinearAlgebra, Printf
include(joinpath(@__DIR__, "pointsplit.jl")); using .PointSplit
FuzzifiED.SilentStd = true
N = parse(Int, ARGS[1]); full = length(ARGS) >= 2 && ARGS[2] == "all"
WB = PointSplit.weight_basis()
rho = [StoreComps(GetDensityObs(N, 4, Tcc._Γ5[a])) for a in 1:5]
worst = 0.0; nchk = 0; t0 = time()
for c in PointSplit.BLOCKS
    comps = full ? WB[c] : WB[c][1:1]
    for (M, wt) in comps
        parts, ph = PointSplit.component_parts(N, M)
        dobs = PointSplit.direct_obs(N, M; rho)
        for l in 0:2N-2
            cpd = PointSplit.component_cpd(parts, l)
            ms = full ? (-l:l) : unique([0, l, -l, min(1, l)])
            for m in ms
                d = SimplifyTerms(GetComponent(dobs, l, m) / ph)
                e = isempty(cpd) ? Term[] : PointSplit.expanded_terms(N, cpd, l, m)
                r = PointSplit.terms_error(d, e)
                (isempty(PointSplit.tdict(d)) && isempty(PointSplit.tdict(e))) && continue
                global worst = max(worst, r.error); global nchk += 1
                r.error > 1e-11 && @printf("MISMATCH c=%s w=%s l=%d m=%d err=%.2e terms %d/%d\n", c, wt, l, m, r.error, r.n_direct, r.n_expanded)
            end
        end
        @printf("c=%s weight=%s groups=%d phase=%s  (%.1f s)\n", c, wt, length(parts), round(ph; digits=6), time() - t0)
    end
end
@printf("GATE1 N=%d components=%s checks=%d worst_relative=%.2e  %s\n", N, full ? "all14" : "representatives", nchk, worst, worst < 1e-11 ? "PASS" : "FAIL")
