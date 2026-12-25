# v0.0.8a: many L=0 O(5) scalar singlets from the (Y1,Y2,X)=(+,+,+), p=0 block.
# G3 (H + lambda C2, lambda=1) only isolates singlets below E0 + 2 lambda; for a longer singlet tower
# the projector P_0 onto C2=0 (projected Lanczos, re-projection every step) is used instead.
# usage: julia test_singlets.jl N k out.toml [dense(0|1)]
include(joinpath(@__DIR__, "common_cc.jl"))
include(joinpath(@__DIR__, "projected.jl"))

function main(args)
    n = parse(Int, args[1]); k = parse(Int, args[2]); out = args[3]
    dodense = length(args) >= 4 && args[4] == "1"
    cc_setup!(Threads.nthreads())
    b = cc_block(n, 0, 0, 0, 0; y1=1, y2=1)
    perm, sgn = exchange_map(b.space); sec = ExchangeSector(perm, sgn, 1)
    H = ReducedAction(b.H, sec); C = ReducedAction(b.C, sec); d = length(sec)
    r = Dict{String,Any}("n" => n, "k" => k, "dim" => d, "build_s" => b.t_H + b.t_C)
    vals = c2_values(n)
    pr = projected_lanczos(H, C, d, k, 0.0, vals; s=1, maxdim=min(d, 600), brk=1e-7, cres=1e-6)
    pc = cc_check(H, C, pr.Y, pr.E)
    r["proj"] = Dict{String,Any}("E" => pr.E, "res" => pr.res, "H_calls" => pr.hcalls, "C2_calls" => pr.ccalls,
                                 "seconds" => pr.seconds, "krylov" => pr.krylov, "stop" => pr.stop, "C2" => pc.c2,
                                 "singlets_found" => count(x -> abs(x) < 1e-6, pc.c2))
    # G3 with the same k: how many of its lowest k are singlets?
    g3 = cc_lanczos(PenaltyAction(H, C, 1.0, 0.0), d, k)
    c = cc_check(H, C, g3.V, g3.E)
    r["G3"] = Dict{String,Any}("E_pen" => g3.E, "C2" => c.c2, "calls" => g3.calls, "seconds" => g3.seconds,
                               "singlets_found" => count(x -> abs(x) < 1e-6, c.c2))
    if dodense
        ds = cc_dense_spectrum(H, C, d)
        Es = ds.E[abs.(ds.c2) .< 1e-6]
        r["dense_singlets"] = Es[1:min(k, length(Es))]
        m = min(length(pr.E), length(Es)); r["max_dE_proj_vs_dense"] = m > 0 ? maximum(abs.(pr.E[1:m] - Es[1:m])) : NaN
        m = min(k, length(Es)); r["max_dE_G3_vs_dense"] = maximum(abs.(g3.E[1:m] - Es[1:m]))
        r["dense_singlet_count"] = length(Es)
    end
    println("n=", n, " d=", d, " proj H=", pr.hcalls, " C2=", pr.ccalls, " ", round(pr.seconds; digits=2), "s maxres=",
            isempty(pr.res) ? NaN : maximum(pr.res), " | G3 singlets ", r["G3"]["singlets_found"], "/", k,
            " proj singlets ", r["proj"]["singlets_found"], " stop=", pr.stop,
            dodense ? string(" | dE vs dense proj ", r["max_dE_proj_vs_dense"], " G3 ", r["max_dE_G3_vs_dense"], " (", r["dense_singlet_count"], " singlets)") : "")
    println("E_singlet = ", pr.E)
    r["status"] = "complete"; save_atomic(out, r)
end
main(ARGS)
