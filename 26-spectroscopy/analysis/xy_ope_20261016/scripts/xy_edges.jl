# Rank-l edges for the S (O_S) and T14 (Q_G) insertions inside the (0,0) block, L0 low sources -> (0,0) L_l windows.
# 2026-10-16, on top of Tcc v0.2.7 (code_v027).  Q_G rank l is built like ZhouGenerator.generator_candidates:
# SingleSegCouple/ContactCouple with ltot2 = 2l; density part Qd and pairing part Qp are kept as separate terms so the
# relative sign of the pairing part for odd l (generator convention: flip) is checked from data.
# usage: julia xy_edges.jl RUN_TOML OUT_DIR OPE3_DIR [lmax]
include("/nfs/work/researcher/Tcc_v0.0.1_20261011/code_v027/v027/Tcc_v0.0.1/src/Tcc.jl"); using .Tcc, TOML, LinearAlgebra, Printf

@eval Tcc begin
"""[Qd, Qp] such that Q_G^(l) = Qd + s*Qp (s = +1 reproduces tensor_g_fierz_couplings at l = 0)."""
function tensor_g_rank_parts(nm, l; radius2=1.0)
    n = GetDensityObs(nm, 2, Matrix{Float64}(I, 2, 2); norm_r2=1.0)
    Ω = Float64[0 1; 0 0]
    pair = StoreComps(GetPairingObs(nm, 2, Ω; norm_r2=1.0, mom_incr=false))
    Δ = StoreComps(SphereObs(pair.s2, pair.l2m, (l2, m2) -> (isodd(m2 ÷ 2) ? -1 : 1) * pair.get_comp(l2, -m2)))
    q = [0, 0, 0]
    nn = FuzzifiED.SO3lver.AngModes(StoreComps(n * n)); n1 = FuzzifiED.SO3lver.AngModes(StoreComps(n))
    aa = SingleSegCouple(2, 1, nn, 2l, q); bb = SingleSegCouple(2, 2, nn, 2l, q)
    ab = ContactCouple([n, n], zeros(Int, 3, 2), 2l) / sqrt(4π)
    na = SingleSegCouple(2, 1, n1, 2l, q); nb = SingleSegCouple(2, 2, n1, 2l, q)
    pab = ContactCouple([Δ', Δ], [2 -2; 0 0; 0 0], 2l) / sqrt(4π) + ContactCouple([Δ, Δ'], [-2 2; 0 0; 0 0], 2l) / sqrt(4π)
    k = nm / (4π); pref = 4 / (sqrt(20) * radius2^2)
    [pref * (aa + bb - ab - k * (na + nb)), pref * (-2 * pab)]
end
end

const CGT = Dict((0,2,2)=>1.0, (1,2,1)=>0.894427190999916, (1,2,3)=>0.845154254728516, (2,2,2)=>0.670820393249937,
                 (2,2,4)=>0.771516749810460, (3,2,3)=>0.574988908499946, (4,2,4)=>0.521749194749951)
c = Tcc.pipeline_config(TOML.parsefile(ARGS[1])); c["g"] = Tcc.resolved_g(c)
od = abspath(ARGS[2]); o3 = ARGS[3]; lmax = length(ARGS) >= 4 ? parse(Int, ARGS[4]) : 4
mkpath(joinpath(od, "edges")); out = c["out"]; N = c["N"]
rep = TOML.parsefile(joinpath(o3, "ope3.toml")); beta = rep["beta"]; ZT = rep["Z_T"]
named = Dict(m[1] => parse(Float64, m[3]) for m in (split(replace(l, "\"" => ""), ",") for l in readlines(joinpath(o3, "ope3_named.csv"))[2:end]))
t0 = time()
spaces, sha = Tcc.ope3_spaces(c)
println("XYE_START N=$N run=$out threads=$(Threads.nthreads()) load=$(round(time()-t0; digits=1))s"); flush(stdout)
lib = Tcc.SegLibrary(builder=:tiled, tile_width=get(c, "tile", 64), workers=get(c, "workers", Threads.nthreads()), opmat_threads=get(c, "native", 8))
sp0 = spaces isa Tcc.SpaceStore ? Tcc.getspace!(spaces, 0) : spaces[1]; ss = [sp0, sp0]
F = Tcc.tuning_F(Tcc.run_rows(out)); alpha = 2 / (F.EJ - F.E0); E0 = F.E0; Δ(E) = alpha * (E - E0)
W = Dict{Int,Any}(); for l in 0:lmax; w = Tcc._ope3_window(out, l); w === nothing || (W[l] = w); end
cs = Dict(l => Tcc.BuildCompSpace(ss, [2N, 0, 0], 2l) for l in keys(W))
W0 = W[0]; low = [i for i in eachindex(W0.E) if Δ(W0.E[i]) <= 5.0]
pk(Wx, cc) = sort([i for i in eachindex(Wx.E) if Tcc._c2i(Wx.C2[i]) == cc]; by=i -> Wx.E[i])
ivac = pk(W0, 0)[1]; iS = pk(W0, 0)[2]; iphi = pk(W0, 2)[1]; iT = pk(W0, 5)[1]
j(i) = findfirst(==(i), low)
idt(T, S, cols, tag) = (tag=tag, source_sha=S.sha, target_sha=T.sha, basis=sha, cols=collect(cols), version="xyedges-v1")
act = Threads.nthreads(); gates = Dict{String,Any}()
EQ = Dict{Int,Any}(); ES = Dict{Int,Any}()
for l in sort(collect(keys(W)))
    tq = Tcc.with_obs_r2(() -> Tcc.tensor_g_rank_parts(N, l; radius2=Float64(N)), 1.0)
    EQ[l] = Tcc._ope3_edge(od, "tensorGparts_r$(l)_L0low_L$(l)", lib, ss, cs[0], cs[l], tq, 2l, W0, low, W[l],
                           idt(W[l], W0, low, "tensorGparts_$l"); workers=act, image_bytes=16e9).overlaps
    if l >= 1
        ts = Tcc.ope3_terms(N, :singlet, l; cache=get(c, "kk_cache", ""))
        ES[l] = Tcc._ope3_edge(od, "singlet_r$(l)_L0low_L$(l)", lib, ss, cs[0], cs[l], ts, 2l, W0, low, W[l],
                               idt(W[l], W0, low, "singlet_$l"); workers=act, image_bytes=16e9).overlaps
    end
end
# G1: rank-0 Q_G from the new construction (s=+1) vs the stored ope3 edge
q0 = Tcc._checked_load(joinpath(o3, "edges", "tensorG_r0_L0_L0.ckpt")).overlaps[1]
g1 = maximum(abs.(EQ[0][1] + EQ[0][2] - q0[:, low])) / maximum(abs.(q0[:, low]))
gates["G1_rank0_rel_diff"] = g1; @printf("G1 rank0 Q_G new vs stored: rel max diff %.2e\n", g1)
# G2: vacuum -> spin-l primaries of the inserted rep (14 for Q_G, singlet for O_S), both signs of the pairing part
for l in sort(collect(keys(W))); l == 0 && continue
    modes = Tcc._ope3_modes(out, l, W[l], 0.25)
    for s in (1, -1)
        v = EQ[l][1][:, j(ivac)] + s * EQ[l][2][:, j(ivac)]
        idx = pk(W[l], 5); tot = norm(v[idx]); pr = [dot(m.coeff, v) for m in modes if m.c2 == 5]
        r = isempty(pr) ? NaN : norm(pr) / tot
        gates["G2_QG_l$(l)_s$(s)"] = r; @printf("G2 Q_G l=%d s=%+d: |primary overlap|/|14-overlap| = %.3e (n_prim=%d)\n", l, s, r, length(pr))
    end
    if haskey(ES, l)
        v = beta[1] * ES[l][1][:, j(ivac)] + beta[2] * ES[l][2][:, j(ivac)]
        idx = pk(W[l], 0); pr = [dot(m.coeff, v) for m in modes if m.c2 == 0]
        r = isempty(pr) ? NaN : norm(pr) / norm(v[idx]); gates["G2_OS_l$(l)"] = r
        @printf("G2 O_S l=%d: |primary overlap|/|singlet-overlap| = %.3e (n_prim=%d)\n", l, r, length(pr))
    end
end
# G3: Ward ratios for the stress tensor (l=2): lambda_OO stress / lambda_phiphi stress = Delta_O / Delta_phi
if haskey(W, 2)
    ist = pk(W[2], 0)[1]; c2f = Tcc.spin_factor(2); lpp = named["phi_phi_stress_canonical"]
    for s in (1, -1)
        lT = c2f * abs(EQ[2][1][ist, j(iT)] + s * EQ[2][2][ist, j(iT)]) / ZT
        @printf("G3 s=%+d: lambda_TT,stress/lambda_phiphi,stress = %.5f   Delta_T/Delta_phi = %.5f\n", s, lT / lpp, Δ(W0.E[iT]) / Δ(W0.E[iphi]))
        gates["G3_TT_s$(s)"] = lT / lpp
    end
    lS = c2f * abs(beta[1] * ES[2][1][ist, j(iS)] + beta[2] * ES[2][2][ist, j(iS)])
    @printf("G3 O_S: lambda_SS,stress/lambda_phiphi,stress = %.5f   Delta_S/Delta_phi = %.5f\n", lS / lpp, Δ(W0.E[iS]) / Δ(W0.E[iphi]))
    gates["G3_SS"] = lS / lpp; gates["Delta_T_over_phi"] = Δ(W0.E[iT]) / Δ(W0.E[iphi]); gates["Delta_S_over_phi"] = Δ(W0.E[iS]) / Δ(W0.E[iphi])
end
open(io -> TOML.print(io, Dict("N" => N, "run" => out, "alpha" => alpha, "E0" => E0, "low" => low, "gates" => gates)), joinpath(od, "xy_edges.toml"), "w")
println("XYE_DONE seconds=$(round(time()-t0; digits=1)) maxrss_gib=$(round(Sys.maxrss()/2^30; digits=2))")
