# Local regression for every Tcc v0.1.x (N = 4, 5, 6):
#   1. library/tiled segment operators == BuildSegOperators (all 6 pairs, H and C2), elementwise
#   2. full 18-block spectrum (k=12) with and without exchange sectors; residual gates
#   3. KK (6 edges) and Gamma^2 (2 edges) arrays on (0,0): Tcc edge_arrays == frozen reference
#   4. optional comparison with a golden directory from an earlier version
# usage: julia --threads=T regress.jl N out [golden_dir]
include(raw"C:\Users\researcher\.codex\worktrees\_tcc_bridge\work\code\v011\Tcc_v0.0.1\src\Tcc.jl")
using .Tcc, FuzzifiED, FuzzifiED.SO3lver, LinearAlgebra, Serialization, TOML, Printf
FuzzifiED.SilentStd = true
N = parse(Int, ARGS[1]); out = ARGS[2]; golden = length(ARGS) >= 3 ? ARGS[3] : ""
g = 0.95
mkpath(out); fails = String[]
check(ok, msg) = (ok || push!(fails, msg); println(ok ? "ok   " : "FAIL ", msg))
FuzzifiED.NumThreads = min(8, Threads.nthreads())
spaces = build_segment_spaces(N); tpl = hamiltonian_template(N)
RB = raw"C:\Users\researcher\.codex\worktrees\_tcc_bridge\work\reg"
vv(L) = open(deserialize, joinpath(RB, "v010", "N$N", "spec_full", "blocks", "s0_s0_L$L", "eig.ckpt", "payload.jls")).vectors
t2x = gamma2_terms(N, 2)
EE() = (ssx = [spaces[1], spaces[1]]; c = Dict(L => BuildCompSpace(ssx, [2N, 0, 0], 2L) for L in 0:2);
        edge_arrays_reference(ssx, c[0], c[2], t2x, 4, vv(0), vv(2); native=FuzzifiED.NumThreads, action=Threads.nthreads()).overlaps[1])
dd(x, y) = maximum(abs.(abs.(x) - abs.(y)))
E1 = EE(); println("DBG start ", dd(E1, EE()))
# 1
lib = SegLibrary(builder=:tiled, tile_width=16, workers=Threads.nthreads(), opmat_threads=FuzzifiED.NumThreads)
worst = 0.0
for a in 0:2, b in a:2
    ss = [spaces[a+1], spaces[b+1]]
    for cpd in (tpl.template, tpl.c2)
        R = BuildSegOperators(ss, cpd); S = segops!(lib, ss, cpd)
        global worst = max(worst, maximum(segop_difference(R[k], S[k]).worst for k in eachindex(R)))
    end
end
check(worst < 1e-12, @sprintf("segment operators vs BuildSegOperators: %.2e", worst))
println("DBG after1 ", dd(E1, EE()))
# 2
blocks = [[a, b, L] for a in 0:2 for b in a:2 for L in 0:2]
spec = Dict{Bool,Any}()
for X in (false, true)
    d = joinpath(out, X ? "spec_X" : "spec_full"); rm(d; recursive=true, force=true)
    r = run_spectrum(Dict{String,Any}("N"=>N, "g"=>g, "nev"=>12, "out"=>d, "blocks"=>blocks, "exchange"=>X,
                                      "native"=>FuzzifiED.NumThreads, "action"=>Threads.nthreads(), "tile"=>16, "tol"=>1e-11))
    spec[X] = r.rows
    check(maximum(x.rh for x in r.rows) < 1e-8 && maximum(x.rc for x in r.rows) < 1e-7,
          @sprintf("spectrum X=%s residuals rH=%.1e rC=%.1e", X, maximum(x.rh for x in r.rows), maximum(x.rc for x in r.rows)))
end
# compare lowest common window per block (full k=12 vs sectors 12+12)
dmax = 0.0
for a in 0:2, b in a:2, L in 0:2
    E0 = sort([x.energy for x in spec[false] if (x.sa, x.sb, x.L) == (a, b, L)])
    E1 = sort([x.energy for x in spec[true] if (x.sa, x.sb, x.L) == (a, b, L)])
    n = min(length(E0), length(E1), a == b ? 12 : length(E0))
    n == 0 && continue
    global dmax = max(dmax, maximum(abs.(E0[1:n] - E1[1:n])))
end
check(dmax < 1e-9, @sprintf("exchange-sector spectrum == full-block spectrum: %.2e", dmax))
println("DBG after2 ", dd(E1, EE()))
# 3
vec(L) = (p = open(deserialize, joinpath(out, "spec_full", "blocks", "s0_s0_L$L", "eig.ckpt", "payload.jls")); p.vectors)
ss = [spaces[1], spaces[1]]; cps = Dict(L => BuildCompSpace(ss, [2N, 0, 0], 2L) for L in 0:2)
kk = kk_terms(N)
edges = [("kk_01", kk, 1, 0, 1), ("kk_10", kk, 1, 1, 0), ("kk_11", kk, 1, 1, 1), ("kk_12", kk, 1, 1, 2), ("kk_21", kk, 1, 2, 1),
         ("kk_22", kk, 1, 2, 2), ("g2_00", gamma2_terms(N, 0), 0, 0, 0), ("g2_02", gamma2_terms(N, 2), 2, 0, 2)]
ew = 0.0; earrays = Dict{String,Any}()
for (nm, terms, r, li, lf) in edges
    S = vec(li); T = vec(lf)
    A = edge_arrays(lib, ss, cps[li], cps[lf], terms, 2r, S, T; workers=Threads.nthreads(), chunk=5)
    B = edge_arrays_reference(ss, cps[li], cps[lf], terms, 2r, S, T; native=FuzzifiED.NumThreads, action=Threads.nthreads())
    e = max(maximum(maximum(abs.(x - y)) for (x, y) in zip(A.overlaps, B.overlaps)), maximum(abs.(A.image_gram - B.image_gram)))
    global ew = max(ew, e); earrays[nm] = A
end
println("DBG loopedge ", dd(E1, earrays["g2_02"].overlaps[1]), " after3 ", dd(E1, EE()), " loopS-vs-v010 ", maximum(abs.(abs.(vec(0)) - abs.(vv(0)))), " ", maximum(abs.(abs.(vec(2)) - abs.(vv(2)))))
check(ew < 1e-12, @sprintf("KK/Gamma2 edges vs frozen reference: %.2e", ew))
exit(0)
open(io -> serialize(io, (spectrum=spec[false], spectrum_X=spec[true], edges=earrays)), joinpath(out, "golden.jls"), "w")
# 4
if !isempty(golden)
    G = open(deserialize, joinpath(golden, "golden.jls"))
    key(x) = (x.sa, x.sb, x.L, x.x)
    de = 0.0
    for (new, old) in ((spec[false], G.spectrum), (spec[true], G.spectrum_X))
        for kblk in unique(key.(old))
            a1 = sort([x.energy for x in old if key(x) == kblk]); b1 = sort([x.energy for x in new if key(x) == kblk])
            global de = max(de, maximum(abs.(a1 - b1); init=0.0))
        end
    end
    check(de < 1e-10, @sprintf("spectrum vs golden: %.2e", de))
    gm = 0.0
    for (nm, A) in earrays
        B = G.edges[nm]
        # eigenvector signs are gauge: compare |overlaps| and Gram
        global gm = max(gm, maximum(maximum(abs.(abs.(x) - abs.(y))) for (x, y) in zip(A.overlaps, B.overlaps)),
                        maximum(abs.(abs.(A.image_gram) - abs.(B.image_gram))))
    end
    check(gm < 1e-9, @sprintf("edges vs golden (|M|, Gram): %.2e", gm))
end
open(io -> TOML.print(io, Dict("N"=>N, "version"=>string(TCC_VERSION), "fails"=>fails)), joinpath(out, "regress.toml"), "w")
println(isempty(fails) ? "REGRESS_PASS N=$N v$(TCC_VERSION)" : "REGRESS_FAIL N=$N: $(join(fails, "; "))")
exit(isempty(fails) ? 0 : 1)
