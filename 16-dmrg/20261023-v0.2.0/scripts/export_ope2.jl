# Export Tcc ope3 operator Terms (four-flavour, M=0 component) for dqcp_dmrg OPE phase 2.
#   source /nfs/work/researcher/Tcc_v0.0.1_20261011/env.sh
#   $JULIA --project=$TCC_PROJECT export_ope2.jl OUTDIR N1 N2 ...
# Writes, per N:
#   singlet_r0_d_N.txt, singlet_r0_p_N.txt   ZhouGenerator.generator_candidates(N; rank=0) (density^2, pair^2)
#   singlet_r2_d_N.txt, singlet_r2_p_N.txt   same, rank 2, M=0 component
#   gamma2_r0_N.txt, gamma2_r2_N.txt         Tcc.gamma2_terms(N, rank), M=0 component
# Conversion: a two-segment CoupleDecomp channel [O1_{l1} x O2_{l2}]_{L} has
#   O_{L,0} = coeff * sum_m <l1 m, l2 -m | L 0> O1_{l1 m} O2_{l2 -m},
# segment orbitals 2o+f -> 4o+(1,3) (segment 1) and 4o+(2,4) (segment 2), as in Tcc._expanded_coupling_terms.
# Gate: the L=0 conversion is compared with Tcc._expanded_coupling_terms (must agree to 1e-12).
include("/nfs/work/researcher/Tcc_v0.0.1_20261011/code_v027/v027/Tcc_v0.0.1/src/Tcc.jl")
using .Tcc, FuzzifiED, Printf
using FuzzifiED.SO3lver
const ZG = Tcc.ZhouGenerator

"""Clebsch-Gordan <j1 m1, j2 m2 | j m> with doubled integer arguments (Racah formula)."""
function cg2(J1, M1, J2, M2, J, M)
    (M1 + M2 == M && abs(M1) <= J1 && abs(M2) <= J2 && abs(M) <= J && abs(J1 - J2) <= J <= J1 + J2) || return 0.0
    f(x) = factorial(big(x))
    a = (J1 + J2 - J) ÷ 2; b = (J1 - J2 + J) ÷ 2; c = (-J1 + J2 + J) ÷ 2
    pre = sqrt(big(J + 1) * f(a) * f(b) * f(c) / f((J1 + J2 + J) ÷ 2 + 1)) *
          sqrt(f((J1 + M1) ÷ 2) * f((J1 - M1) ÷ 2) * f((J2 + M2) ÷ 2) * f((J2 - M2) ÷ 2) * f((J + M) ÷ 2) * f((J - M) ÷ 2))
    s = big(0.0)
    for k in 0:(J1 + J2 + J)
        d = (k, a - k, (J1 - M1) ÷ 2 - k, (J2 + M2) ÷ 2 - k, (J - J2 + M1) ÷ 2 + k, (J - J1 - M2) ÷ 2 + k)
        all(>=(0), d) || continue
        s += (-1)^k / prod(f.(d))
    end
    Float64(pre * s)
end

function coupling_terms(nm, cpds, L2::Int)
    maps = (Dict(2o+f => 4o+(f == 1 ? 1 : 3) for o in 0:nm-1 for f in 1:2),
            Dict(2o+f => 4o+(f == 1 ? 2 : 4) for o in 0:nm-1 for f in 1:2))
    out = Term[]
    for cpd in cpds
        size(cpd.ch, 2) == 2 || error("expected two segments")
        j1, j2, jt = cpd.ch[1, 1], cpd.ch[1, 2], cpd.ch[2, 2]
        jt == L2 || error("channel total 2L=$jt, expected $L2")
        for m in -j1:2:j1
            abs(m) <= j2 || continue
            cg = cg2(j1, m, j2, -m, L2, 0)
            cg == 0 && continue
            t1 = cpd.amd[1] === :Identity ? one(Terms) : RelabelOrbs(GetComponent(cpd.amd[1], j1/2, m/2), maps[1])
            t2 = cpd.amd[2] === :Identity ? one(Terms) : RelabelOrbs(GetComponent(cpd.amd[2], j2/2, -m/2), maps[2])
            append!(out, cpd.coeff * cg * (t1 * t2))
        end
    end
    SimplifyTerms(out)
end

termdict(t) = Dict(Tuple(x.cstr) => x.coeff for x in SimplifyTerms(t))
function maxdiff(a, b)
    da = termdict(a); db = termdict(b)
    maximum((abs(get(da, k, 0im) - get(db, k, 0im)) for k in union(keys(da), keys(db))); init=0.0)
end

function write_terms(path, t, header)
    open(path, "w") do io
        println(io, "# ", header)
        for x in SimplifyTerms(t)
            @printf(io, "%.17g %.17g", real(x.coeff), imag(x.coeff))
            for c in x.cstr; print(io, " ", c); end
            println(io)
        end
    end
    maximum(abs(imag(x.coeff)) for x in t; init=0.0)
end

out = ARGS[1]; mkpath(out)
for N in parse.(Int, ARGS[2:end])
    for rank in (0, 2)
        c = ZG.generator_candidates(N; rank)          # sets FuzzifiED.ObsNormRadSq = N (as in run_ope3)
        for (tag, cp) in (("d", c.density_squared), ("p", c.symplectic_pair_squared))
            t = coupling_terms(N, cp, 2rank)
            if rank == 0
                g = maxdiff(t, Tcc._expanded_coupling_terms(N, cp)); g < 1e-12 || error("L=0 conversion gate failed: $g")
            else
                g = NaN
            end
            im_ = write_terms(joinpath(out, "singlet_r$(rank)_$(tag)_N$(N).txt"), t,
                              "Tcc ZhouGenerator singlet candidate $(tag) rank=$(rank) M=0, N=$(N); L0 gate=$(g)")
            println("N=$N singlet r$rank $tag terms=$(length(t)) gate=$g max|im|=$im_")
        end
        gt = coupling_terms(N, Tcc.gamma2_terms(N, rank)[1], 2rank)
        im_ = write_terms(joinpath(out, "gamma2_r$(rank)_N$(N).txt"), gt, "Tcc gamma2_terms(N=$N, rank=$rank) M=0")
        println("N=$N gamma2 r$rank terms=$(length(gt)) max|im|=$im_")
    end
end
