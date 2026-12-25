# v0.0.3 correctness: zero-weight placement of phi / T2 / J against their highest-weight blocks, G3 in the
# zero-weight sectors, and the raw OPE through O0 (segment C only) against O+ (o5_v0.0.6 definition).
# usage: julia test_zeroweight.jl N out.toml
include(joinpath(@__DIR__, "common_cc.jl"))
include(joinpath(@__DIR__, "zeroweight.jl"))

labels(E, c2, c) = sort(E[findall(x -> abs(x - c) < 1e-6, c2)])

"""Dense spectrum of the zero-weight sector; returns energies, C2, vectors in the (y1,y2) sub-block."""
function zw_sector(n, L, t)
    blk = cc_block(n, L, 0, 0, t.p; y1=t.y1, y2=t.y2)
    if t.X
        perm, sgn = exchange_map(blk.space)
        sec = ExchangeSector(perm, sgn, 1)
        rH = ReducedAction(blk.H, sec); rC = ReducedAction(blk.C, sec); d = length(sec)
        Hm = cc_dense(rH, d); Cm = cc_dense(rC, d)
        expand = r -> sector_expand!(zeros(blk.dim), sec, r)
    else
        d = blk.dim; Hm = cc_dense(blk.H, d); Cm = cc_dense(blk.C, d); sec = nothing
        expand = identity
    end
    F = eigen(Symmetric((Hm + Hm') / 2)); E = F.values; V = F.vectors; c2 = zeros(length(E))
    for g in energy_clusters(E; tol=1e-8)
        P = V[:, g]' * Cm * V[:, g]; e = eigen(Symmetric((P + P') / 2))
        V[:, g] = V[:, g] * e.vectors; c2[g] = e.values
    end
    (; blk, sec, d, E, c2, V, expand)
end

function hw_block(n, L, name)
    q = name == "phi" ? (1, 0, 1) : name == "T2" ? (2, 0, 0) : (1, 1, 0)
    b = cc_baseline(n, L, q...)
    s = cc_dense_spectrum(b.H, b.C, b.dim)
    (; b, s)
end

function main(args)
    n = parse(Int, args[1]); out = args[2]
    cc_setup!(Threads.nthreads())
    res = Dict{String,Any}("n" => n, "cases" => Any[])
    for (name, Ls) in (("phi", (0, 1, 2)), ("T2", (0, 1)), ("J", (0, 1)))
        for L in Ls
            t = zw_target(name, L)
            hw = hw_block(n, L, name)
            zw = zw_sector(n, L, t)
            Ehw = labels(hw.s.E, hw.s.c2, t.c); Ezw = labels(zw.E, zw.c2, t.c)
            row = Dict{String,Any}("target" => name, "L" => L, "hw_dim" => hw.b.dim, "zw_sector_dim" => zw.d,
                "zw_subblock_dim" => zw.blk.dim, "hw_count" => length(Ehw), "zw_count" => length(Ezw),
                "lists_equal" => length(Ehw) == length(Ezw) && (isempty(Ehw) || maximum(abs.(Ehw - Ezw)) < 1e-9),
                "max_dE" => isempty(Ehw) || length(Ehw) != length(Ezw) ? NaN : maximum(abs.(Ehw - Ezw)),
                "min_C2_in_sector" => minimum(round.(zw.c2); init=Inf), "states_below_target_C2" => count(<(t.c - 0.5), zw.c2))
            # G3 inside the zero-weight sector
            k = min(3, length(Ehw))
            if k >= 1 && zw.d > k + 4
                lambda = max(1.0, 2(Ehw[k] - minimum(zw.E)))
                A = t.two_sided ? Penalty2Action(zw.blk.H, zw.blk.C, lambda, t.c) : PenaltyAction(zw.blk.H, zw.blk.C, lambda, t.c)
                op = zw.sec === nothing ? A : ReducedAction(A, zw.sec)
                try
                    r = cc_lanczos(op, zw.d, k)
                    row["G3"] = Dict("lambda" => lambda, "two_sided" => t.two_sided, "k" => k, "calls" => r.calls,
                                     "max_dE_vs_hw" => maximum(abs.(r.E - Ehw[1:k])))
                catch ex
                    row["G3"] = Dict("lambda" => lambda, "two_sided" => t.two_sided, "k" => k,
                                     "failed" => sprint(showerror, ex))
                end
            end
            push!(res["cases"], row)
            println(name, " L", L, ": hw ", hw.b.dim, " -> zw ", zw.d, "  equal=", row["lists_equal"],
                    " dE=", row["max_dE"], " G3=", get(row, "G3", "-")); flush(stdout)
            save_atomic(out, res)
        end
    end
    # ---- raw OPE at L = 0: O0 in neutral sectors vs O+ through highest-weight blocks
    sS = zw_sector(n, 0, zw_target("T2", 0))          # neutral p=0 (+,+,X+): vacuum, S, T2_0
    sP = zw_sector(n, 0, zw_target("phi", 0))         # neutral p=1 (+,+,X+): phi_0
    pick(s, c, j=1) = s.expand(s.V[:, findall(x -> abs(x - c) < 1e-6, s.c2)[j]])
    vac = pick(sS, 0.0, 1); S = pick(sS, 0.0, 2); T0 = pick(sS, 5.0, 1); P0 = pick(sP, 2.0, 1)
    O0 = build_vector_zero(n).couplings
    up = cc_transition(sS.blk.seg, sS.blk.space, sP.blk.seg, sP.blk.space, O0)      # p0 -> p1
    dn = cc_transition(sP.blk.seg, sP.blk.space, sS.blk.seg, sS.blk.space, O0)      # p1 -> p0
    a0 = dot(P0, up * vac); a1 = dot(P0, up * S); aT = dot(T0, dn * P0)
    adj = abs(dot(vac, dn * P0) - a0)
    # highest-weight route (o5_v0.0.6 operators)
    hP = cc_block(n, 0, 1, 0, 1; y2=1); hT = cc_block(n, 0, 2, 0, 0; y2=1)
    spP = cc_dense_spectrum(hP.H, hP.C, hP.dim); spT = cc_dense_spectrum(hT.H, hT.C, hT.dim)
    vecof(b, c) = (Hm = cc_dense(b.H, b.dim); F = eigen(Symmetric((Hm + Hm') / 2));
                   i = findfirst(j -> begin v = F.vectors[:, j]; abs(dot(v, b.C(v)) - c) < 1e-6 end, 1:b.dim); F.vectors[:, i])
    Pp = vecof(hP, 2.0); Tp = vecof(hT, 5.0)
    Op = build_vector_plus(n).couplings
    upP = cc_transition(sS.blk.seg, sS.blk.space, hP.seg, hP.space, Op)
    upT = cc_transition(hP.seg, hP.space, hT.seg, hT.space, Op)
    b0 = dot(Pp, upP * vac); b1 = dot(Pp, upP * S); bT = dot(Tp, upT * Pp)
    ope = Dict("lambda_S_hw" => abs(b1 / b0), "lambda_S_zw" => abs(a1 / a0),
               "lambda_T2_bootstrap_hw" => abs(bT / b0) / sqrt(2),
               "T2_ratio_zw_over_hw" => abs(aT / a0) / abs(bT / b0), "T2_ratio_expected" => 2 / sqrt(5),
               "norm_ratio_phi0_over_phiplus" => abs(a0) / abs(b0), "O0_adjoint_error" => adj,
               "lambda_T2_bootstrap_zw" => abs(aT / a0) / (2 / sqrt(5)) / sqrt(2))
    res["ope_L0"] = ope
    println("OPE: ", ope); res["status"] = "complete"; save_atomic(out, res)
end
main(ARGS)
