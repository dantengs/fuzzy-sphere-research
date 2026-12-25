# Phase-1 general three-point coefficients from existing ope3 edges (no eigen-solves).  2026-10-16
# (0,0) block = SO(4)-singlet sector = symmetric traceless SO(5) reps k=0..4 (1,5,14,30,55; C2 = k(k+3)/2).
# Insertions: phi (Gamma2 density, rank l -> spinning Y), S (O_S), T14 (Q_G).  KK modes (threshold 0.25) as primaries.
#   lambda_{X phi Y_l} = c_l |<Y|n_l|X>| / (Z_phi CG(kX,1,kY))         (c_l = sqrt((2l+1)!!/l!))
#   lambda_{X S Y}     = (<Y|O_S|X> - delta v0) / Z_S                  (kX = kY)
#   lambda_{X T Y}     = <Y|Q_G|X> / (Z_T CG(kX,2,kY))                 (|kX-kY| in {0,2})
# CG = full contraction of unit zonal tensors (trace convention of ope3; checked vs vvt, TTT, t4 values).
# Off-diagonal entries: |.| (state phases arbitrary).  Diagonal: signed.
# Usage: julia xy_extract.jl OUTDIR N1 N2 ...
include("/nfs/work/researcher/Tcc_v0.0.1_20261011/code_v027/v027/Tcc_v0.0.1/src/Tcc.jl"); using .Tcc, TOML, LinearAlgebra, Printf
const L = "/nfs/work/researcher/Tcc_v0.0.1_20261011"
const CG = Dict((0,1,1)=>1.0, (1,1,2)=>0.894427190999916, (2,1,3)=>0.845154254728516, (3,1,4)=>0.816496580927726,
                (0,2,2)=>1.0, (1,2,1)=>0.894427190999916, (1,2,3)=>0.845154254728516, (2,2,2)=>0.670820393249937,
                (2,2,4)=>0.771516749810460, (3,2,3)=>0.574988908499946, (4,2,4)=>0.521749194749951)
cgf(a, o, b) = get(CG, (min(a, b), o, max(a, b)), NaN)
const KOF = Dict(0=>0, 2=>1, 5=>2, 9=>3, 14=>4)          # C2 -> rank k
const REP = Dict(0=>"1", 1=>"5", 2=>"14", 3=>"30", 4=>"55")
spin_factor(l) = sqrt(prod(1:2:(2l+1)) / factorial(l))
c2i(c) = abs(c - round(c)) < 1e-4 ? round(Int, c) : -1
named(D) = Dict(m[1] => parse(Float64, m[3]) for m in (split(replace(l, "\"" => ""), ",") for l in readlines(joinpath(D, "ope3_named.csv"))[2:end]))

"""window energies/C2 in edge order (from KK projection source_E, matched to block result rows) and KK modes"""
function window(run, l, dim, thr)
    p = joinpath(run, "kk", "projections", "s0_s0_L$(l).ckpt"); isdir(p) || return nothing
    x = Tcc._checked_load(p); length(x.source_E) == dim || (println("  WARN L$l projection dim $(length(x.source_E)) != edge $dim"); return nothing)
    rows = Tcc._checked_load(joinpath(run, "blocks", "s0_s0_L$(l)", "result.ckpt")).rows
    re = [r.energy for r in rows]; rc = [r.c2 for r in rows]
    c2 = map(e -> (j = argmin(abs.(re .- e)); abs(re[j] - e) < 1e-8 ? c2i(rc[j]) : -99), x.source_E)
    any(==(-99), c2) && (println("  WARN L$l: some window energies not found in result rows"); return nothing)
    hit = filter(t -> t[1] == thr, x.threshold_channels); isempty(hit) && return nothing
    modes = Any[]
    for ch in last(only(hit))
        ch.Q === nothing && continue
        haskey(KOF, ch.C2) || continue
        k2 = diag(ch.Q' * ch.K2 * ch.Q)
        for j in axes(ch.Q, 2)
            v = zeros(dim); v[ch.source_ids] = ch.Q[:, j]
            push!(modes, (k=KOF[ch.C2], c2=ch.C2, l=l, mode=j, energy=ch.energies[j], sigmaE=ch.energy_mixing_residual[j], K2=k2[j], coeff=v))
        end
    end
    (E=collect(x.source_E), c2=c2, modes=modes)
end

function main()
    od = ARGS[1]; mkpath(od); Ns = parse.(Int, ARGS[2:end])
    out = ["N,insertion,X_rep,X_l,X_mode,X_Delta,X_K2,X_sigmaE,Y_rep,Y_l,Y_mode,Y_Delta,Y_K2,Y_sigmaE,matrix_element,normalization,CG,c_l,lambda,sign_convention"]
    gate = ["N,check,ours,ope3_named,diff"]
    for n in Ns
        D = "$L/results/ope3_20261012/N$n"; rep = TOML.parsefile(joinpath(D, "ope3.toml")); run = rep["run"]
        alpha = rep["alpha"]; E0 = rep["E0"]; beta = rep["beta"]; v0 = rep["vacuum_expectation_Os"]; ZT = rep["Z_T"]; nrm = rep["phi_normalization"]
        Δ(e) = alpha * (e - E0); nm = named(D)
        ld(f) = Tcc._checked_load(joinpath(D, "edges", f * ".ckpt"))
        g0 = ld("gamma2_r0_L0_L0").overlaps[1]; b0 = ld("singlet_r0_L0_L0").overlaps; q0 = ld("tensorG_r0_L0_L0").overlaps[1]
        OS0 = beta[1] * b0[1] + beta[2] * b0[2]; m0 = size(g0, 1)
        W0 = window(run, 0, m0, 0.25); W0 === nothing && (println("N$n: no usable L0 window"); continue)
        # raw anchors (as ope3): ivac, iS, iphi, iT by C2 and energy
        pick(c) = sort(findall(==(c), W0.c2); by=i -> W0.E[i])
        ivac, iS = pick(0)[1:2]; iphi = pick(2)[1]; iT = pick(5)[1]
        aphi = sign(g0[iphi, ivac]); aS = sign(aphi * g0[iphi, iS]); zs = sign((OS0[iS, iS] - v0) / nm["SSS"])
        # gates against ope3_named (raw basis)
        chk = [("phi_phi_S_Gamma2", abs(g0[iphi, iS]) / (nrm * cgf(1, 1, 0)), abs(nm["phi_phi_S_Gamma2"])),
               ("phi_phi_T14_Gamma2", abs(g0[iphi, iT]) / (nrm * cgf(1, 1, 2)), nm["phi_phi_T14_Gamma2"]),
               ("SSS", (OS0[iS, iS] - v0) / zs, nm["SSS"]), ("STT_singlet_insertion", (OS0[iT, iT] - v0) / zs, nm["STT_singlet_insertion"]),
               ("TTT_trace", q0[iT, iT] / (ZT * cgf(2, 2, 2)), nm["TTT_trace"])]
        gl = Dict{Int,Any}()
        for l in 1:4
            f = joinpath(D, "edges", "gamma2_r$(l)_L0low_L$(l).ckpt"); isdir(f) || continue
            e = Tcc._checked_load(f); Wl = window(run, l, size(e.overlaps[1], 1), 0.25)
            Wl === nothing && (println("  N$n: skip rank $l (no KK window)"); continue)
            gl[l] = (M=e.overlaps[1], scols=e.scols, W=Wl)
        end
        if haskey(gl, 2)
            ist = sort(findall(==(0), gl[2].W.c2); by=i -> gl[2].W.E[i])[1]; jp = findfirst(==(iphi), gl[2].scols)
            push!(chk, ("phi_phi_stress_canonical", spin_factor(2) * abs(gl[2].M[ist, jp]) / nrm, nm["phi_phi_stress_canonical"]))
        end
        bad = false
        for (nmk, a, b) in chk
            push!(gate, "$n,$nmk,$a,$b,$(abs(a - b))"); abs(a - b) > 1e-8 * max(1, abs(b)) && (bad = true; println("  GATE FAIL N$n $nmk ours=$a named=$b"))
        end
        bad && (println("N$n: gate failed, skipped"); continue)
        md = [x for x in W0.modes if Δ(x.energy) <= 6.5]
        lab(x) = (REP[x.k], x.l, x.mode, Δ(x.energy), x.K2, x.sigmaE)
        row(ins, x, y, me, nz, cg, cl, λ, conv) = push!(out, join(Any[n, ins, lab(x)..., lab(y)..., me, nz, cg, cl, λ, conv], ","))
        nforb = 0.0
        for a in eachindex(md), b in a:length(md)
            x = md[a]; y = md[b]; diagp = a == b
            gm = dot(y.coeff, g0 * x.coeff); sm = dot(y.coeff, OS0 * x.coeff); qm = dot(y.coeff, q0 * x.coeff)
            c1 = cgf(x.k, 1, y.k)
            if isnan(c1); nforb = max(nforb, abs(gm) / nrm); else; row("phi", x, y, gm, nrm, c1, 1.0, abs(gm) / (nrm * c1), "abs"); end
            x.k == y.k && row("S", x, y, sm, zs, 1.0, 1.0, diagp ? (sm - v0) / zs : abs(sm) / abs(zs), diagp ? "signed" : "abs")
            c2 = cgf(x.k, 2, y.k)
            isnan(c2) || row("T14", x, y, qm, ZT, c2, 1.0, diagp ? qm / (ZT * c2) : abs(qm) / (ZT * c2), diagp ? "signed(T anchored Z_T>0)" : "abs")
        end
        # spinning Y via Gamma2 rank l, X scalar in the low (Delta<=src_dmax) source set
        for (l, G) in sort(collect(gl); by=first)
            lowset = Set(G.scols); pos = Dict(c => i for (i, c) in enumerate(G.scols))
            for x in md
                out_w = sum(abs2, x.coeff[[i for i in eachindex(x.coeff) if !(i in lowset)]]; init=0.0)
                out_w > 1e-3 && continue
                xc = [x.coeff[c] for c in G.scols]
                for y in G.W.modes
                    c1 = cgf(x.k, 1, y.k); isnan(c1) && continue
                    me = dot(y.coeff, G.M * xc)
                    row("phi_l$(l)", x, y, me, nrm, c1, spin_factor(l), spin_factor(l) * abs(me) / (nrm * c1), "abs")
                end
            end
        end
        println(@sprintf("N%d: L0 primaries=%d  ranks=%s  forbidden(phi,k->k) max=%.2e  rows=%d", n, length(md), string(sort(collect(keys(gl)))), nforb, length(out) - 1))
        flush(stdout)
    end
    open(io -> foreach(l -> println(io, l), out), joinpath(od, "xy_ope_raw.csv"), "w")
    open(io -> foreach(l -> println(io, l), gate), joinpath(od, "xy_gates.csv"), "w")
    println("XY_DONE rows=$(length(out) - 1)")
end
main()
