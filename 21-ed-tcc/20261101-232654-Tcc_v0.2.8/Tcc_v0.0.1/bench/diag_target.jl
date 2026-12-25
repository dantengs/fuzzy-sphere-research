# Diagnose an H/C2 residual failure of a target window: per-column H and C2 residuals of the stored
# attempt before/after resolve_c2!, energy gaps to neighbours, C2 expectation.
# usage: julia diag_target.jl run.toml key k
include(joinpath(@__DIR__, "..", "src", "Tcc.jl"))
using .Tcc, FuzzifiED, FuzzifiED.SO3lver, TOML, Printf, LinearAlgebra
cfg = Tcc.pipeline_config(TOML.parsefile(ARGS[1])); key = ARGS[2]; k = parse(Int, ARGS[3])
out = cfg["out"]; N = cfg["N"]; g = Tcc.resolved_g(cfg)
m = match(r"^s(\d)_s(\d)_L(\d)$", key); a, b, l = parse.(Int, m.captures)
spaces = Tcc._checked_load(joinpath(out, "segment_spaces.ckpt")).spaces
ss = [spaces[a+1], spaces[b+1]]; tpl = hamiltonian_template(N)
lib = SegLibrary(builder=:tiled, tile_width=64, workers=Threads.nthreads(), opmat_threads=8)
sH, fH = segops_shared!(lib, ss, tpl.template); sC, fC = segops_shared!(lib, ss, tpl.c2)
cp = BuildCompSpace(ss, [2N, 0, 0], 2l)
H = absorb!(set_g!(BuildCompOperator(cp, tpl.template, sH; num_th=Threads.nthreads()), tpl, g), fH)
C = absorb!(BuildCompOperator(cp, tpl.c2, sC; num_th=Threads.nthreads()), fC)
w = Tcc._checked_load(joinpath(out, "targets", "attempts", key, "k$k.ckpt"))
E = w.energy; V0 = copy(w.vectors)
report(V, label) = begin
    rh = post_h(H, V, E); c2, rc = post_c(C, V)
    @printf("%s: max rh %.3e  max rc %.3e  columns rh>1e-6: %d  rc>1e-6: %d\n", label, maximum(rh), maximum(rc), count(>(1e-6), rh), count(>(1e-6), rc))
    for i in sortperm(rc; rev=true)[1:min(12, end)]
        gl = i > 1 ? E[i] - E[i-1] : Inf; gr = i < length(E) ? E[i+1] - E[i] : Inf
        @printf("  col %4d E=%.12f x=%+d frozen=%s rh=%.2e c2=%.6f rc=%.2e gap-=%.2e gap+=%.2e\n", i, E[i], w.parity[i],
                hasproperty(w, :frozen) ? w.frozen[i] : "-", rh[i], c2[i], rc[i], gl, gr)
    end
    rh, c2, rc
end
report(V0, "attempt as stored")
V1 = Tcc.resolve_c2!(E, copy(V0), w.parity, C; frozen=hasproperty(w, :frozen) ? w.frozen : nothing)
report(V1, "after resolve_c2! (tol 1e-7)")
if isdefined(Tcc, :polish_c2!)
    E2 = copy(E); V2 = Tcc.resolve_c2!(E2, copy(V0), w.parity, C; frozen=hasproperty(w, :frozen) ? w.frozen : nothing, H=H)
    global E = E2; report(V2, "after resolve_c2! + polish_c2! (v0.1.15)")
    @printf("energy change by polishing: %.2e\n", maximum(abs.(E2 - w.energy)))
end
gaps = diff(E); @printf("smallest gaps: %s\n", join((@sprintf("%.2e", x) for x in sort(gaps)[1:min(10, end)]), " "))
println("orthonormality ", norm(V0' * V0 - I))
