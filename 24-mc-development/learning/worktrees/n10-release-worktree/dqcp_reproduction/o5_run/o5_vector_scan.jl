#!/usr/bin/env julia

# Independent O(5) Wilson-Fisher extension of the general fuzzy-sphere O(N)
# Hamiltonian in W. Guo, Z. Zhou, T.-C. Wei, and Y.-C. He,
# Phys. Rev. B 114, 065102 (2026), arXiv:2512.02234.
#
# FuzzifiED is used as a generic ED library.  The O(5) model, parameter scan,
# state identification, conformal cost, output format, and finite-size workflow
# in this file were written for this reproduction project.  This is not an
# official O(5) example and the paper did not publish O(5) tuned parameters.

using FuzzifiED
using LinearAlgebra
using Printf

FuzzifiED.ElementType = Float64
FuzzifiED.SilentStd = true

const TARGET_DIMENSIONS = (
    stress = 3.0,
    current = 2.0,
    phi = 0.516985,
    singlet = 1.7182,
    tensor2 = 1.162,
)

const CASIMIR_LABELS = [
    0.0 => "singlet",
    2.0 => "vector",
    3.0 => "A2",
    5.0 => "T2",
    9.0 => "T3",
    14.0 => "T4",
]

near(x, y; atol=2e-4) = abs(real(x) - y) < atol

function parse_cli(args)
    opts = Dict{String,String}(
        "mode" => "scan",
        "nm" => "4",
        "states" => "12",
        "sector-mode" => "highest",
        "u-values" => "0.237,0.247,0.257",
        "h-values" => "-0.126,-0.116,-0.106",
        "outdir" => joinpath(@__DIR__, "results"),
    )
    for arg in args
        startswith(arg, "--") || error("Unknown argument: $arg")
        pair = split(arg[3:end], "="; limit=2)
        length(pair) == 2 || error("Use --name=value syntax: $arg")
        haskey(opts, pair[1]) || error("Unknown option --$(pair[1])")
        opts[pair[1]] = pair[2]
    end
    mode = Symbol(opts["mode"])
    mode in (:scan, :point) || error("--mode must be scan or point")
    sector_mode = Symbol(opts["sector-mode"])
    sector_mode in (:highest, :weyl) || error("--sector-mode must be highest or weyl")
    parse_values(text) = parse.(Float64, split(text, ','))
    u_values = parse_values(opts["u-values"])
    h_values = parse_values(opts["h-values"])
    mode == :point && (length(u_values) == 1 && length(h_values) == 1 ||
        error("point mode needs one U and one h"))
    return (
        mode = mode,
        sector_mode = sector_mode,
        nm = parse(Int, opts["nm"]),
        nstates = parse(Int, opts["states"]),
        u_values = u_values,
        h_values = h_values,
        outdir = abspath(opts["outdir"]),
    )
end

function mat_one(nf, i, j)
    mat = zeros(nf, nf)
    mat[i, j] = 1.0
    return mat
end

function spin_from_l2(l2)
    value = max(real(l2), 0.0)
    ell = round(Int, (-1 + sqrt(1 + 4value)) / 2)
    return near(value, ell * (ell + 1); atol=8e-4) ? ell : -1
end

function casimir_label(c2)
    for (value, label) in CASIMIR_LABELS
        near(c2, value; atol=8e-4) && return label
    end
    return "C2=" * string(round(real(c2); digits=4))
end

"""
Construct the six-flavour O(5) workspace once for a fixed N_orb.

The default basis resolves Ne, Lz, the two SO(5) Cartan charges,
vector-flavour parity, and Ry(pi), then samples the highest weights required
for the target CFT multiplets.  ``sector_mode=:weyl`` is an independent
zero-weight B2-Weyl construction used as a numerical cross-check.
"""
function build_workspace(nm; sector_mode=:highest, highest_weights=nothing,
                         materialize_observables=true)
    nm >= 3 || error("N_orb must be at least 3")
    nf = 6                         # five O(5)-vector + one singlet flavour
    no = nm * nf
    no <= 63 || error("O5 Int64 ED requires 6*N_orb <= 63; use a validated DMRG backend above N=10")
    ne = nm                       # filling nu=1

    qnd = [
        GetNeQNDiag(no),
        GetLz2QNDiag(nm, nf),
        GetFlavQNDiag(nm, nf, Dict(1 => 1, 2 => -1)),
        GetFlavQNDiag(nm, nf, Dict(3 => 1, 4 => -1), 2),
        GetFlavQNDiag(nm, nf, Dict(f => 1 for f in 1:(nf - 1)), 0, 2),
    ]
    ry_qn = GetRotyQNOffd(nm, nf)
    qnf = [
        ry_qn,
        GetFlavPermQNOffd(nm, nf, Dict(1 => 2, 2 => 1)),
        GetFlavPermQNOffd(nm, nf, Dict(3 => 4, 4 => 3)),
        GetFlavPermQNOffd(nm, nf, Dict(1 => 3, 2 => 4, 3 => 1, 4 => 2)),
    ]

    # Transform the two charged flavour pairs to an SO(5) weight basis.  The
    # fifth vector component and sixth (singlet) flavour remain unpaired.
    mat_u = Matrix{ComplexF64}(I, nf, nf)
    for i in (1, 3)
        mat_u[i:(i + 1), i:(i + 1)] = [
            1 / sqrt(2)  1 / sqrt(2)
            im / sqrt(2) -im / sqrt(2)
        ]
    end
    mat_0 = mat_one(nf, nf, nf)
    mat_a = [
        mat_u' * (mat_one(nf, i, j) - mat_one(nf, j, i)) * mat_u
        for i in 1:(nf - 2) for j in (i + 1):(nf - 1)
    ]
    mat_v = [
        mat_u' * (mat_one(nf, i, nf) + mat_one(nf, nf, i)) * mat_u
        for i in 1:(nf - 1)
    ]

    FuzzifiED.ObsNormRadSq = nm
    obs_ne = GetDensityObs(nm, nf)
    obs_v = GetDensityObs.(nm, nf, mat_v)
    density_terms = GetIntegral(obs_ne' * obs_ne)
    gradient_terms = GetIntegral(obs_v' * Laplacian.(obs_v))
    field_terms = GetPolTerms(nm, nf, mat_0)
    l2_terms = GetL2Terms(nm, nf)

    # Appendix D uses T(vector)=1, so C2(vector)=(N-1)/2=2 for O(5).
    c2_terms = 2 * GetC2Terms(nm, nf, mat_a)

    sectors = NamedTuple[]
    cfs = Dict()
    if sector_mode == :highest
        # B2 highest weights needed for the target O(5) multiplets.  Only Ry is
        # imposed off-diagonally, so this route does not assume an O(4)-specific
        # Weyl-sector table.  The tuples are (q1,q2,vector parity).
        default_highest_weights = (
            (0, 0, 0),  # singlets and stress tensor
            (1, 0, 1),  # vector phi and descendants
            (1, 1, 0),  # antisymmetric tensor/current
            (2, 0, 0),  # symmetric traceless rank two
            (4, 0, 0),  # symmetric traceless rank four
        )
        selected_highest_weights = isnothing(highest_weights) ?
            default_highest_weights : highest_weights
        for (q1, q2, parity) in selected_highest_weights
            key = (q1, q2, parity)
            cfs[key] = Confs(no, [ne, 0, q1, q2, parity], qnd)
            for ry in (1, -1)
                basis = Basis(cfs[key], [ry], [ry_qn])
                basis.dim == 0 && continue
                l2mat = materialize_observables ? OpMat(Operator(basis, l2_terms); disp_std=false) : nothing
                c2mat = materialize_observables ? OpMat(Operator(basis, c2_terms); disp_std=false) : nothing
                push!(sectors, (
                    parity=parity, ry=ry, q1=q1, q2=q2,
                    z1=0, z2=0, x=0, basis=basis,
                    l2mat=l2mat, c2mat=c2mat,
                ))
            end
        end
    else
        for parity in (0, 1)
            cfs[(0, 0, parity)] = Confs(no, [ne, 0, 0, 0, parity], qnd)
        end
        weyl_sectors = (
            (1, 1, 1),
            (1, 1, -1),
            (-1, -1, 1),
            (-1, -1, -1),
            (1, -1, 0),
        )
        for parity in (0, 1), ry in (1, -1), (z1, z2, x) in weyl_sectors
            basis = Basis(cfs[(0, 0, parity)], [ry, z1, z2, x], qnf)
            basis.dim == 0 && continue
            l2mat = OpMat(Operator(basis, l2_terms); disp_std=false)
            c2mat = OpMat(Operator(basis, c2_terms); disp_std=false)
            push!(sectors, (
                parity=parity, ry=ry, q1=0, q2=0,
                z1=z1, z2=z2, x=x, basis=basis,
                l2mat=l2mat, c2mat=c2mat,
            ))
        end
    end

    return (
        nm=nm, nf=nf, no=no, ne=ne, sector_mode=sector_mode,
        cfs=cfs, sectors=sectors,
        density_terms=density_terms,
        gradient_terms=gradient_terms,
        field_terms=field_terms,
        l2_terms=l2_terms, c2_terms=c2_terms,
    )
end

function deduplicate_levels(raw; energy_atol=3e-6)
    levels = NamedTuple[]
    for row in sort(raw; by=r -> r.energy)
        idx = findfirst(levels) do level
            abs(row.energy - level.energy) < energy_atol &&
            abs(row.l2 - level.l2) < 8e-4 &&
            abs(row.c2 - level.c2) < 8e-4 &&
            row.vector_parity == level.vector_parity
        end
        if isnothing(idx)
            push!(levels, merge(row, (sector_multiplicity=1,)))
        else
            levels[idx] = merge(levels[idx], (
                sector_multiplicity=levels[idx].sector_multiplicity + 1,
            ))
        end
    end
    return [merge(row, (rank=i,)) for (i, row) in enumerate(levels)]
end

function select_level(levels, ell, c2, parity; index=1)
    candidates = filter(levels) do row
        row.ell == ell && near(row.c2, c2; atol=8e-4) &&
        row.vector_parity == parity
    end
    length(candidates) >= index || return nothing
    return candidates[index]
end

function spectral_cost(energies, targets)
    weights = targets .^ (-2)
    alpha = sum(weights .* energies .* targets) / sum(weights .* energies .^ 2)
    cost = sqrt(sum(weights .* (targets .- alpha .* energies) .^ 2) / sum(weights))
    return alpha, cost
end

function identify_cft_data(levels)
    vacuum = select_level(levels, 0, 0, 0)
    vacuum === nothing && return (valid=false, reason="vacuum missing")
    e0 = vacuum.energy

    phi = select_level(levels, 0, 2, 1)
    singlet = select_level(levels, 0, 0, 0; index=2)
    tensor2 = select_level(levels, 0, 5, 0)
    current = select_level(levels, 1, 3, 0)
    stress = select_level(levels, 2, 0, 0)
    core = (stress, current, phi, singlet, tensor2)
    any(isnothing, core) && return (valid=false, reason="one of T,J,phi,S,T2 is missing")

    core_energies = Float64[
        stress.energy - e0,
        current.energy - e0,
        phi.energy - e0,
        singlet.energy - e0,
        tensor2.energy - e0,
    ]
    core_targets = Float64[
        TARGET_DIMENSIONS.stress,
        TARGET_DIMENSIONS.current,
        TARGET_DIMENSIONS.phi,
        TARGET_DIMENSIONS.singlet,
        TARGET_DIMENSIONS.tensor2,
    ]
    alpha_core, cost_core = spectral_cost(core_energies, core_targets)

    dphi = select_level(levels, 1, 2, 1)
    ds = select_level(levels, 1, 0, 0)
    dt = select_level(levels, 1, 5, 0)
    ddphi = select_level(levels, 2, 2, 1)
    descendants = (dphi, ds, dt, ddphi)

    if any(isnothing, descendants)
        alpha_full, cost_full = alpha_core, NaN
        full_valid = false
    else
        full_energies = vcat(core_energies, Float64[
            dphi.energy - phi.energy,
            ds.energy - singlet.energy,
            dt.energy - tensor2.energy,
            ddphi.energy - phi.energy,
        ])
        full_targets = vcat(core_targets, [1.0, 1.0, 1.0, 2.0])
        alpha_full, cost_full = spectral_cost(full_energies, full_targets)
        full_valid = true
    end

    alpha = full_valid ? alpha_full : alpha_core
    alpha_stress = TARGET_DIMENSIONS.stress / core_energies[1]
    alpha_current = TARGET_DIMENSIONS.current / core_energies[2]
    tensor4 = select_level(levels, 0, 14, 0)
    delta(row) = row === nothing ? NaN : alpha * (row.energy - e0)

    return (
        valid=true,
        reason=full_valid ? "full Appendix-B cost" : "core cost only",
        full_valid=full_valid,
        alpha=alpha,
        alpha_stress=alpha_stress,
        alpha_current=alpha_current,
        alpha_core=alpha_core,
        cost_core=cost_core,
        cost_full=cost_full,
        e0=e0,
        delta_phi=delta(phi),
        delta_s=delta(singlet),
        delta_t2=delta(tensor2),
        delta_j=delta(current),
        delta_stress=delta(stress),
        delta_t4=delta(tensor4),
        delta_phi_stress=alpha_stress * (phi.energy - e0),
        delta_s_stress=alpha_stress * (singlet.energy - e0),
        delta_t2_stress=alpha_stress * (tensor2.energy - e0),
        delta_t4_stress=tensor4 === nothing ? NaN : alpha_stress * (tensor4.energy - e0),
        delta_phi_current=alpha_current * (phi.energy - e0),
        delta_s_current=alpha_current * (singlet.energy - e0),
        delta_t2_current=alpha_current * (tensor2.energy - e0),
        delta_t4_current=tensor4 === nothing ? NaN : alpha_current * (tensor4.energy - e0),
    )
end

function solve_point(workspace, u1, h1; nstates=12)
    h_terms = SimplifyTerms(
        workspace.density_terms - u1 * workspace.gradient_terms + h1 * workspace.field_terms
    )
    raw = NamedTuple[]
    for sector in workspace.sectors
        dim = sector.basis.dim
        count = min(nstates, dim - 2)
        count >= 1 || continue
        hmat = OpMat(Operator(sector.basis, h_terms); disp_std=false)
        energies, states = GetEigensystem(hmat, count; disp_std=false)
        for i in eachindex(energies)
            state = states[:, i]
            l2state = sector.l2mat * state
            c2state = sector.c2mat * state
            l2 = real(state' * l2state)
            c2 = real(state' * c2state)
            l2_residual = norm(l2state - l2 * state)
            c2_residual = norm(c2state - c2 * state)
            push!(raw, (
                energy=real(energies[i]), l2=l2, ell=spin_from_l2(l2),
                c2=c2, representation=casimir_label(c2),
                l2_residual=l2_residual, c2_residual=c2_residual,
                vector_parity=sector.parity, ry=sector.ry,
                charge_q1=sector.q1, charge_q2=sector.q2,
                weyl_z1=sector.z1, weyl_z2=sector.z2, weyl_x=sector.x,
                basis_dimension=dim,
            ))
        end
    end
    levels = deduplicate_levels(raw)
    data = identify_cft_data(levels)
    return levels, data
end

csv_value(x) = string(x)

function write_scan(path, rows)
    mkpath(dirname(path))
    cols = (
        :nm, :u1, :h1, :valid, :full_valid, :alpha,
        :alpha_stress, :alpha_current,
        :cost_core, :cost_full, :delta_phi, :delta_s, :delta_t2,
        :delta_j, :delta_stress, :delta_t4,
        :delta_phi_stress, :delta_s_stress, :delta_t2_stress, :delta_t4_stress,
        :delta_phi_current, :delta_s_current, :delta_t2_current, :delta_t4_current,
        :reason,
    )
    open(path, "w") do io
        println(io, join(string.(cols), ','))
        for row in rows
            println(io, join((csv_value(getproperty(row, c)) for c in cols), ','))
        end
    end
end

function write_spectrum(path, levels, data)
    mkpath(dirname(path))
    cols = (
        :rank, :delta, :energy, :gap, :ell, :l2, :representation, :c2,
        :l2_residual, :c2_residual, :vector_parity, :ry,
        :charge_q1, :charge_q2, :weyl_z1, :weyl_z2, :weyl_x,
        :basis_dimension, :sector_multiplicity,
    )
    open(path, "w") do io
        println(io, join(string.(cols), ','))
        for row in levels
            enriched = merge(row, (
                delta=data.alpha * (row.energy - data.e0),
                gap=row.energy - data.e0,
            ))
            println(io, join((csv_value(getproperty(enriched, c)) for c in cols), ','))
        end
    end
end

function scan(opt)
    mkpath(opt.outdir)
    @printf("Building O(5) workspace for N_orb=%d ...\n", opt.nm)
    workspace = build_workspace(opt.nm; sector_mode=opt.sector_mode)
    @printf("sector construction: %s; total configurations across charge blocks=%d\n",
        string(workspace.sector_mode), sum(cfs.ncf for cfs in values(workspace.cfs)))
    @printf("resolved symmetry sectors: %d; largest block: %d\n",
        length(workspace.sectors), maximum(s.basis.dim for s in workspace.sectors))

    scan_rows = NamedTuple[]
    best = nothing
    best_levels = nothing
    npoints = length(opt.u_values) * length(opt.h_values)
    point = 0
    for u1 in opt.u_values, h1 in opt.h_values
        point += 1
        @printf("[%d/%d] U1=%.6f h1=%.6f ... ", point, npoints, u1, h1)
        levels, data = solve_point(workspace, u1, h1; nstates=opt.nstates)
        if data.valid
            row = merge((nm=opt.nm, u1=u1, h1=h1), data)
            push!(scan_rows, row)
            score = data.full_valid ? data.cost_full : data.cost_core
            @printf("Q=%.6f, alpha=%.6f, Δ=(%.4f, %.4f, %.4f)\n",
                score, data.alpha, data.delta_phi, data.delta_s, data.delta_t2)
            if best === nothing || score < best.score
                best = (score=score, u1=u1, h1=h1, data=data)
                best_levels = levels
            end
        else
            row = (
                nm=opt.nm, u1=u1, h1=h1, valid=false, full_valid=false,
                alpha=NaN, alpha_stress=NaN, alpha_current=NaN,
                cost_core=Inf, cost_full=Inf,
                delta_phi=NaN, delta_s=NaN, delta_t2=NaN,
                delta_j=NaN, delta_stress=NaN, delta_t4=NaN,
                delta_phi_stress=NaN, delta_s_stress=NaN,
                delta_t2_stress=NaN, delta_t4_stress=NaN,
                delta_phi_current=NaN, delta_s_current=NaN,
                delta_t2_current=NaN, delta_t4_current=NaN,
                reason=data.reason,
            )
            push!(scan_rows, row)
            println("invalid: $(data.reason)")
        end
        write_scan(joinpath(opt.outdir, "scan_nm$(opt.nm).csv"), scan_rows)
    end

    best === nothing && error("No valid O(5) point found")
    spectrum_path = joinpath(opt.outdir, "spectrum_nm$(opt.nm).csv")
    write_spectrum(spectrum_path, best_levels, best.data)
    best_path = joinpath(opt.outdir, "best_nm$(opt.nm).csv")
    write_scan(best_path, [merge((nm=opt.nm, u1=best.u1, h1=best.h1), best.data)])

    println()
    @printf("BEST N_orb=%d: U1=%.6f h1=%.6f Q=%.6f (%s)\n",
        opt.nm, best.u1, best.h1, best.score, best.data.reason)
    @printf("alpha=v/R = %.8f\n", best.data.alpha)
    @printf("Δphi=%.6f  ΔS=%.6f  ΔT2=%.6f\n",
        best.data.delta_phi, best.data.delta_s, best.data.delta_t2)
    @printf("ΔJ=%.6f  Δstress=%.6f  ΔT4=%.6f\n",
        best.data.delta_j, best.data.delta_stress, best.data.delta_t4)
    println("scan:     $(joinpath(opt.outdir, "scan_nm$(opt.nm).csv"))")
    println("spectrum: $spectrum_path")
    return best
end

function main(args=ARGS)
    opt = parse_cli(args)
    opt.nstates >= 8 || error("Use at least 8 states per sector for CFT identification")
    scan(opt)
end

abspath(PROGRAM_FILE) == abspath(@__FILE__) && main()
