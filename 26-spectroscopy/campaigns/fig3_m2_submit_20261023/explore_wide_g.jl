# explore_wide_g.jl -- diagnostic only: lowest (0,0) L0 states per X sector, energies/C2/residuals/parity at given g.
#   julia --threads=T explore_wide_g.jl N g1,g2,... [k]
const B = "/nfs/work/researcher/Tcc_v0.0.1_20261011"
include(joinpath(B, "code_v027", "v027", "Tcc_v0.0.1", "src", "Tcc.jl"))
using .Tcc
using .Tcc: lowest
using FuzzifiED, FuzzifiED.SO3lver, LinearAlgebra, Printf

N = parse(Int, ARGS[1]); gs = parse.(Float64, split(ARGS[2], ",")); k = length(ARGS) >= 3 ? parse(Int, ARGS[3]) : 16
act = Threads.nthreads()
sp0 = build_segment_spaces(N)[1]; ss = [sp0, sp0]; csp = BuildCompSpace(ss, [2N, 0, 0], 0)
tpl = hamiltonian_template(N); lib = SegLibrary(builder=:tiled, tile_width=64, workers=act, opmat_threads=min(8, act))
sH, fH = segops_shared!(lib, ss, tpl.template); sC, fC = segops_shared!(lib, ss, tpl.c2)
H = BuildCompOperator(csp, tpl.template, sH; num_th=act); C = absorb!(BuildCompOperator(csp, tpl.c2, sC; num_th=act), fC)
perm, sgn = exchange_map(csp); maps, _ = segment_ph_maps(sp0, N); plan = comp_parity(csp, maps, maps)
println("dim=", csp.dim)
for g in gs, x in (1, -1)
    absorb!(set_g!(H, tpl, g), fH); X = ExchangeSector(perm, sgn, x)
    E, V, _ = lowest(reduced_action(H, X; num_th=act), length(X), k, 99; tol=1e-11)
    W = reduce(hcat, [sector_expand!(zeros(csp.dim), X, v) for v in V])
    rh = post_h(H, W, E; workers=act); c2, rc = post_c(C, W; workers=act); pv, pr = parity_values(plan, W)
    println(@sprintf("--- N=%d g=%.3f X=%+d", N, g, x))
    for i in eachindex(E)
        println(@sprintf("  %2d E=%.10f dE=%.2e C2=%.6f rc=%.1e rh=%.1e Pseg=%+.4f pr=%.1e", i, E[i], i > 1 ? E[i] - E[i-1] : 0.0,
                         c2[i], rc[i], rh[i], pv[i], pr[i]))
    end
end
