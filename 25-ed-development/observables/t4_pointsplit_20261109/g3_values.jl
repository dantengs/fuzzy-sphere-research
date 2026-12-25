# Production route at small N: selection rules, contact sum rule, reverse-operator (hermiticity) check, and the
# point-split OPE ratios for every l and for the kernels; writes results/values_N<N>.csv and gates_N<N>.toml.
# usage: jl.sh g3_values.jl N [lmax]     (default lmax = 2N-2 = every non-zero l)
include(joinpath(@__DIR__, "common.jl"))
using TOML
N = parse(Int, ARGS[1]); g = GTAB[N]; act = Threads.nthreads()
lmax = length(ARGS) >= 2 ? parse(Int, ARGS[2]) : 2N - 2
ls = 0:lmax
fails = String[]; chk(ok, msg) = (ok || push!(fails, msg); println(ok ? "PASS " : "FAIL ", msg))
t0 = time()
st = integer_states(N, g; k=N <= 5 ? 80 : 60)
@printf("N=%d g=%.10f (0,0) L0 dim %d, %d states (%.1f s)\n", N, g, st.D, length(st.E), time() - t0)
n0 = gamma2_matrix(st, N)
WB = PointSplit.weight_basis()
partsZ, _ = PointSplit.component_parts(N, WB[:z][1][1])
QG = st.V' * PointSplit.gram_images(st.lib, st.spaces, st.half, st.cs0, st.V, :z, partsZ, 0; workers=act, N).images
src = named_sources(st, n0, QG)
ids = [src.idx...]; labels = string.(collect(keys(src.idx)))
X = st.V[:, ids] .* src.ph[ids]'
ix = Dict(l => k for (k, l) in enumerate(labels))
E0 = st.E[ids[1]]
println("sources: ", join(["$(labels[k]) E-E0=$(round(st.E[ids[k]] - E0; digits=6)) C2=$(round(st.c2[ids[k]]; digits=6))" for k in eachindex(ids)], " | "))
Gc, dims = block_grams(st, N, X, ls; log=true)
nW = X' * (st.V * n0 * st.V') * X; qW = X' * (st.V * QG * st.V') * X

# ---------------- reverse operator (hermiticity of the two-segment construction) ----------------
function reverse_ratio(c, l)
    M = WB[c][1][1]
    pf, phf = PointSplit.component_parts(N, M); pr, phr = PointSplit.component_parts(N, conj(M))
    ssd = [st.spaces[1], st.spaces[1]]; ssf, qn = PointSplit.target_sector(c, N, st.spaces, st.half)
    csT = BuildCompSpace(ssf, qn, 2l; disp_std=false); csT.dim == 0 && return nothing
    cf = PointSplit.component_cpd(pf, l); cr = PointSplit.component_cpd(pr, l)
    (isempty(cf) || isempty(cr)) && return nothing
    sg, fac = segops_shared!(st.lib, ssd, cf; spaces_f=ssf)
    opf = absorb!(BuildCompOperator(st.cs0, csT, cf, sg, 2l; disp_std=false, num_th=act), fac)
    sg2, fac2 = segops_shared!(st.lib, ssf, cr; spaces_f=ssd)
    opr = absorb!(BuildCompOperator(csT, st.cs0, cr, sg2, 2l; disp_std=false, num_th=act), fac2)
    Y = Tcc.act_block!(zeros(csT.dim, size(X, 2)), opf, X; workers=act)
    Z = Tcc.act_block!(zeros(st.cs0.dim, size(X, 2)), opr, Y; workers=act)
    A = X' * Z; B = Y' * Y                     # <X_i|Φ†Φ X_j> (reduced) vs <χ_i|χ_j>
    k = argmax(abs.(B)); r = A[k] / B[k]
    (ratio=r, dev=maximum(abs, A - r * B) / maximum(abs, B), herm=maximum(abs, A - A') / maximum(abs, A), phase=phr * phf)
end
worst_rev = 0.0; worst_herm = 0.0; revrows = Any[]
for c in PointSplit.BLOCKS, l in ls
    r = reverse_ratio(c, l); r === nothing && continue
    global worst_rev = max(worst_rev, r.dev); global worst_herm = max(worst_herm, r.herm)
    push!(revrows, (c, l, r.ratio, r.dev, r.herm))
    @printf("  reverse c=%s l=%2d  <X|Φ†Φ|Y>/<χ|χ> = %+.12f  (const to %.1e; hermitian to %.1e)\n", c, l, r.ratio, r.dev, r.herm)
end
chk(worst_rev < 1e-10, @sprintf("reverse operator Φ†_l (built from conj(M)) applied to the images: one constant per (block, l) for all source pairs (%.1e)", worst_rev))
chk(worst_herm < 1e-10, @sprintf("<Y|Φ†Φ|X> = <X|Φ†Φ|Y> with Φ† applied as an operator (%.1e)", worst_herm))
revs = Dict((c, l) => rt for (c, l, rt, _, _) in revrows)
rc = [abs(revs[(c, l)]) for c in PointSplit.BLOCKS for l in ls if haskey(revs, (c, l))]
chk(all(l -> length(unique(round.([abs(revs[(c, l)]) for c in PointSplit.BLOCKS if haskey(revs, (c, l))]; sigdigits=10))) == 1, ls),
    "reverse/forward constant is the same for the three blocks at each l (reduced-matrix-element convention only)")

# ---------------- insertions ----------------
Oins(R, l) = PointSplit.insertion(Dict(c => Gc[c][l] for c in PointSplit.BLOCKS), R)
O = Dict((R, l) => Oins(R, l) for R in (55, 14, 1) for l in ls)
# selection rules (relative to the allowed normalisation Z)
v_, S_, vac, T_, T4 = ix["v"], ix["S"], ix["vac"], ix["T"], ix["T4"]
zeros55 = [(vac, vac), (S_, S_), (v_, v_), (vac, S_), (vac, v_), (vac, T_), (S_, T_), (v_, T_), (v_, T4), (S_, v_)]
zeros14 = [(vac, vac), (S_, S_), (vac, S_), (vac, v_), (S_, v_), (vac, T4), (S_, T4), (v_, T_), (v_, T4)]
zeros1 = [(vac, v_), (vac, T_), (vac, T4), (S_, T_), (S_, T4), (v_, T_), (T_, T4)]
sel = Dict{String,Float64}()
for l in ls
    Z55 = abs(O[(55, l)][T4, vac]); Z14 = abs(O[(14, l)][T_, vac]); Z1 = maximum(abs, O[(1, l)])
    sel["55_l$l"] = maximum(abs(O[(55, l)][a, b]) for (a, b) in zeros55) / Z55
    sel["14_l$l"] = maximum(abs(O[(14, l)][a, b]) for (a, b) in zeros14) / Z14
    sel["1_l$l"] = maximum(abs(O[(1, l)][a, b]) for (a, b) in zeros1) / Z1
end
chk(maximum(values(sel)) < 1e-10, @sprintf("SO(5) selection rules (55: <0|0>,<S|S>,<v|v>,<0|S>,<0|v>,<0|T>,<S|T>,<v|T>,<v|T4>,<S|v>; 14: <0|0>,<S|S>,<0|S>,<0|v>,<S|v>,<0|T4>,<S|T4>,<v|T>,<v|T4>; 1: non-singlet <0|X>...) max relative %.1e", maximum(values(sel))))
if lmax == 2N - 2
    contact = sum(O[(55, l)] for l in ls)
    sc = maximum(maximum(abs, O[(55, l)]) for l in ls)
    chk(maximum(abs, contact) / sc < 1e-10, @sprintf("contact sum rule Σ_l O_55,l = ∫ B_55 Q(Ω)Q(Ω) = 0 (no (4,0) at one LLL point): %.1e", maximum(abs, contact) / sc))
end
# Q_G identity: Φ^z_0 is Tcc's Q_G up to a positive factor
qgt = Tcc.with_obs_r2(() -> [tensor_g_fierz_couplings(N; radius2=Float64(N))], 1.0)
sg, fac = segops_shared!(st.lib, [st.spaces[1], st.spaces[1]], qgt[1])
opq = absorb!(BuildCompOperator(st.cs0, st.cs0, qgt[1], sg, 0; disp_std=false, num_th=act), fac)
QT = X' * Tcc.act_block!(zeros(st.cs0.dim, size(X, 2)), opq, X; workers=act)
k = argmax(abs.(qW)); rq = QT[k] / qW[k]
chk(maximum(abs, QT - rq * qW) / maximum(abs, qW) < 1e-11 && rq > 0, @sprintf("Φ^z_0 = %.12f × Tcc tensor_g_fierz_couplings (Q_G) on all named pairs (dev %.1e)", rq, maximum(abs, QT - rq * qW) / maximum(abs, qW)))

# ---------------- OPE ratios ----------------
lam_vvt = BOOT[(1, 1, 2)] * nW[T_, v_] / nW[v_, vac]
ref = Dict("ttt_QG" => BOOT[(2, 2, 2)] * qW[T_, T_] / qW[T_, vac], "ttt4_QG" => BOOT[(2, 2, 4)] * qW[T4, T_] / qW[T_, vac],
           "t4t4t_QG" => BOOT[(4, 4, 2)] * qW[T4, T4] / qW[T_, vac])
@printf("lambda_vvt (Gamma2, absolute) = %.8f ; Q_G route (÷vvt): ttt %.6f ttt4 %.6f t4t4t %.6f\n", lam_vvt,
        ref["ttt_QG"] / lam_vvt, ref["ttt4_QG"] / lam_vvt, ref["t4t4t_QG"] / lam_vvt)
Pl(l, x) = l == 0 ? 1.0 : l == 1 ? x : ((2l - 1) * x * Pl(l - 1, x) - (l - 1) * Pl(l - 2, x)) / l
kernels = Any[("l=$l", Dict(l => 1.0)) for l in ls]
if lmax == 2N - 2
    push!(kernels, ("K1=Σ l(l+1) O_l [local, 2 derivatives]", Dict(l => Float64(l * (l + 1)) for l in ls)))
    push!(kernels, ("K2=Σ [l(l+1)]^2 O_l [local, 4 derivatives]", Dict(l => Float64(l * (l + 1))^2 for l in ls)))
    for (nm, th) in (("θ=π/4", π / 4), ("θ=π/2", π / 2), ("θ=3π/4", 3π / 4), ("θ=π (antipodal)", π))
        push!(kernels, ("point split " * nm, Dict(l => Pl(l, cos(th)) for l in ls)))
    end
end
rows = Any[]
for (nm, w) in kernels
    A = sum(w[l] * O[(55, l)] for l in keys(w)); B = sum(w[l] * O[(14, l)] for l in keys(w))
    Z4 = A[T4, vac]; Z2 = B[T_, vac]
    r = (t4t4t4=BOOT[(4, 4, 4)] * A[T4, T4] / Z4, ttt4_O55=BOOT[(2, 2, 4)] * A[T_, T_] / Z4, st4t4_O55=A[S_, T4] / Z4,
         ttt_O14=BOOT[(2, 2, 2)] * B[T_, T_] / Z2, t4t4t_O14=BOOT[(4, 4, 2)] * B[T4, T4] / Z2, ttt4_O14=BOOT[(2, 2, 4)] * B[T4, T_] / Z2,
         vvt_O14=BOOT[(1, 1, 2)] * B[v_, v_] / Z2, stt_O14=B[S_, T_] / Z2)
    push!(rows, (nm, Z4, Z2, r))
    @printf("%-44s Z_T4=%+.3e Z_T=%+.3e | t4t4t4 %+.5f  ttt4(O55) %+.5f | ttt(O14) %+.5f t4t4t(O14) %+.5f ttt4(O14) %+.5f vvt(O14) %+.5f  (÷vvt)\n",
            nm, Z4, Z2, r.t4t4t4 / lam_vvt, r.ttt4_O55 / lam_vvt, r.ttt_O14 / lam_vvt, r.t4t4t_O14 / lam_vvt, r.ttt4_O14 / lam_vvt, r.vvt_O14 / lam_vvt)
end
mkpath(joinpath(@__DIR__, "results"))
open(joinpath(@__DIR__, "results", "values_N$(N).csv"), "w") do io
    println(io, "N,g,kernel,Z_T4_O55,Z_T_O14,lambda_vvt_abs,t4t4t4,ttt4_O55,st4t4_O55,ttt_O14,t4t4t_O14,ttt4_O14,vvt_O14,stt_O14,ttt_QG,ttt4_QG,t4t4t_QG,convention")
    for (nm, Z4, Z2, r) in rows
        println(io, join(Any[N, g, "\"$nm\"", Z4, Z2, lam_vvt, (r[k] / lam_vvt for k in (:t4t4t4, :ttt4_O55))..., r.st4t4_O55,
                             (r[k] / lam_vvt for k in (:ttt_O14, :t4t4t_O14, :ttt4_O14, :vvt_O14))..., r.stt_O14,
                             ref["ttt_QG"] / lam_vvt, ref["ttt4_QG"] / lam_vvt, ref["t4t4t_QG"] / lam_vvt,
                             "\"bootstrap convention divided by lambda_vvt(Gamma2); XXS-type (st4t4, stt) raw ratio; T4 phase: ttt4_QG>0\""], ','))
    end
end
open(joinpath(@__DIR__, "results", "gates_N$(N).toml"), "w") do io
    TOML.print(io, Dict("N" => N, "g" => g, "lmax" => lmax, "dims" => Dict("$(c)_l$(l)" => d for ((c, l), d) in dims),
        "selection_max_relative" => sel, "reverse_rows" => [[string(c), l, r, d, h] for (c, l, r, d, h) in revrows],
        "energies_minus_E0" => Dict(labels[k] => st.E[ids[k]] - E0 for k in eachindex(ids)), "fails" => fails,
        "seconds" => time() - t0))
end
serialize(joinpath(@__DIR__, "logs", "g3_N$(N).jls"), (; O, labels, E=st.E[ids], c2=st.c2[ids], nW, qW, lam_vvt, dims))
println(isempty(fails) ? "GATE3 N=$N ALL_PASS" : "GATE3 N=$N FAILURES: " * join(fails, "; "))
@printf("total %.1f s\n", time() - t0)
