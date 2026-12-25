#!/usr/bin/env julia

# Small-system reproduction of the SO(5) DQCP spectrum in
# Z. Zhou, L. Hu, W. Zhu, and Y.-C. He, Phys. Rev. X 14, 021044 (2024).
#
# The Hamiltonian and symmetry decomposition follow the MIT-licensed
# FuzzifiED.jl example `examples/so5_dqcp_spectrum.jl` (v1.3.0). This version
# adds command-line options, physical quantum-number labels, and CSV output.

using FuzzifiED
using LinearAlgebra
using Printf

FuzzifiED.ElementType = Float64

function parse_cli(args)
    opts = Dict{String,String}(
        "nm" => "7",
        "states" => "10",
        "u0" => "1.0",
        "v0" => "-0.8717",
        "calibrate" => "current",
        "num-th" => "1",
        "eig-tol" => "1e-8",
        "ncv" => "0",
        "out" => joinpath(@__DIR__, "..", "results", "so5_nm7_spectrum.csv"),
    )
    for arg in args
        startswith(arg, "--") || error("Unknown argument: $arg")
        pair = split(arg[3:end], "="; limit=2)
        length(pair) == 2 || error("Use --name=value syntax: $arg")
        haskey(opts, pair[1]) || error("Unknown option --$(pair[1])")
        opts[pair[1]] = pair[2]
    end
    calibration = Symbol(opts["calibrate"])
    calibration in (:current, :stress) || error("--calibrate must be current or stress")
    return (
        nm = parse(Int, opts["nm"]),
        nstates = parse(Int, opts["states"]),
        u0 = parse(Float64, opts["u0"]),
        v0 = parse(Float64, opts["v0"]),
        calibration = calibration,
        num_th = parse(Int, opts["num-th"]),
        eig_tol = parse(Float64, opts["eig-tol"]),
        ncv = parse(Int, opts["ncv"]),
        out = abspath(opts["out"]),
    )
end

near(x, y; atol=5e-5) = abs(real(x) - y) < atol

function spin_from_l2(l2)
    value = max(real(l2), 0.0)
    candidate = round(Int, (-1 + sqrt(1 + 4value)) / 2)
    return near(value, candidate * (candidate + 1)) ? candidate : -1
end

const CASIMIR_TO_REP = [
    0 => "1",
    2 => "5",
    3 => "10",
    5 => "14",
    6 => "35",
    8 => "35prime",
    9 => "30",
    10 => "81",
    14 => "55",
    20 => "91",
]

function rep_from_c2(c2)
    value = real(c2)
    for (casimir, label) in CASIMIR_TO_REP
        near(value, casimir) && return label
    end
    return "C2=" * string(round(value; digits=5))
end

csv_string(value) = occursin(',', string(value)) ? "\"" * replace(string(value), '"' => "\"\"") * "\"" : string(value)

function write_csv(path, rows)
    mkpath(dirname(path))
    columns = (
        :nm, :u0, :v0, :calibration,
        :rank, :delta, :energy, :energy_gap, :l2, :ell, :c2, :so5_rep,
        :particle_hole, :cartan_x1, :cartan_x2, :exchange_x,
        :rotation_y, :basis_dimension, :zero_weight_multiplicity,
    )
    open(path, "w") do io
        println(io, join(string.(columns), ","))
        for row in rows
            println(io, join((csv_string(getproperty(row, col)) for col in columns), ","))
        end
    end
end

function deduplicate_levels(rows; atol=1e-7)
    levels = NamedTuple[]
    for row in rows
        index = findfirst(levels) do level
            abs(row.energy - level.energy) < atol &&
            abs(row.l2 - level.l2) < 5e-5 &&
            abs(row.c2 - level.c2) < 5e-5 &&
            row.particle_hole == level.particle_hole
        end
        if isnothing(index)
            push!(levels, merge(row, (zero_weight_multiplicity = 1,)))
        else
            levels[index] = merge(levels[index], (
                zero_weight_multiplicity = levels[index].zero_weight_multiplicity + 1,
            ))
        end
    end
    return [merge(row, (rank = rank,)) for (rank, row) in enumerate(levels)]
end

function main(args=ARGS)
    opt = parse_cli(args)
    opt.nm >= 3 || error("nm must be at least 3")
    opt.nstates >= 1 || error("states must be positive")
    opt.num_th >= 1 || error("num-th must be positive")
    opt.ncv >= 0 || error("ncv must be non-negative")
    FuzzifiED.NumThreads = opt.num_th

    nm = opt.nm                    # Number of LLL orbitals, N_orb = 2s + 1
    nf = 4                         # Four fermion flavours form the Sp(2) fundamental
    no = nf * nm                   # Number of fermionic modes
    ne = 2 * nm                    # Half filling

    # Resolve total particle number, Lz, and the two SO(5) Cartan charges.
    qnd = [
        GetNeQNDiag(no),
        GetLz2QNDiag(nm, nf),
        GetFlavQNDiag(nm, nf, Dict(1 => 1, 3 => -1)),
        GetFlavQNDiag(nm, nf, Dict(2 => 1, 4 => -1), 2),
    ]

    # Resolve particle-hole P, three flavour permutations, and Ry(pi).
    qnf = [
        GetParityQNOffd(nm, nf, [3, 4, 1, 2], Dict(1 => -1, 2 => -1)),
        GetFlavPermQNOffd(nm, nf, [[1, 3]], Dict(1 => -1)),
        GetFlavPermQNOffd(nm, nf, [[2, 4]], Dict(2 => -1)),
        GetFlavPermQNOffd(nm, nf, [2, 1, 4, 3]),
        GetRotyQNOffd(nm, nf),
    ]

    # Work at Ne=2*Nm, Lz=0, and zero SO(5) Cartan charges.
    cfs = Confs(no, [ne, 0, 0, 0], qnd)

    # Package sign convention: negative v0 creates the attractive pairing term
    # corresponding to positive physical V/U in the paper. The default -0.8717
    # is the N_orb=7 Table-II tuning; --v0=-0.9 gives the official quickstart.
    omega = [i - j == nf / 2 ? 1 : 0 for i in 1:nf, j in 1:nf]
    h_terms = SimplifyTerms(
        GetDenIntTerms(nm, nf, [opt.u0]) +
        GetPairIntTerms(nm, nf, [opt.v0], omega)
    )
    l2_terms = GetL2Terms(nm, nf)
    c2_terms = GetC2Terms(nm, nf, :Sp)

    raw = NamedTuple[]
    sectors = ((1, 1, 1), (1, 1, -1), (1, -1, 0), (-1, -1, 1), (-1, -1, -1))

    println("SO(5) DQCP fuzzy-sphere ED")
    println("Nm=$(nm), Ne=$(ne), flavours=$(nf), U0=$(opt.u0), package V0=$(opt.v0)")
    println("configuration count = $(cfs.ncf)")

    for p in (1, -1), (z1, z2, x) in sectors, ry in (1, -1)
        basis = Basis(cfs, [p, z1, z2, x, ry], qnf)
        basis_dim = basis.dim
        basis_dim == 0 && continue

        hmat = OpMat(Operator(basis, h_terms))
        count = min(opt.nstates, basis_dim)
        energies, states = if basis_dim <= opt.nstates + 2
            decomposition = eigen(Hermitian(Matrix(hmat)))
            decomposition.values, decomposition.vectors
        else
            count = min(opt.nstates, basis_dim - 2)
            ncv = opt.ncv == 0 ? min(max(2 * count, count + 10), basis_dim) : min(opt.ncv, basis_dim)
            GetEigensystem(
                hmat, count;
                tol=opt.eig_tol, ncv=ncv, num_th=opt.num_th,
            )
        end
        l2mat = OpMat(Operator(basis, l2_terms))
        c2mat = OpMat(Operator(basis, c2_terms))

        for i in eachindex(energies)
            l2 = real(states[:, i]' * l2mat * states[:, i])
            c2 = real(states[:, i]' * c2mat * states[:, i])
            push!(raw, (
                energy = real(energies[i]), l2 = l2, ell = spin_from_l2(l2),
                c2 = c2, so5_rep = rep_from_c2(c2), particle_hole = p,
                cartan_x1 = z1, cartan_x2 = z2, exchange_x = x,
                rotation_y = ry, basis_dimension = basis_dim,
            ))
        end
        @printf("sector P=%2d X1=%2d X2=%2d X=%2d Ry=%2d: dim=%d, kept=%d\n",
                p, z1, z2, x, ry, basis_dim, count)
    end

    sort!(raw; by = row -> row.energy)
    isempty(raw) && error("No eigenstates were produced")
    e0 = raw[1].energy

    # Identify the conserved SO(5) current and the stress tensor.
    current_candidates = filter(row -> row.ell == 1 && near(row.c2, 3) && row.particle_hole == 1, raw)
    stress_candidates = filter(row -> row.ell == 2 && near(row.c2, 0) && row.particle_hole == 1, raw)
    isempty(current_candidates) && error("Could not identify the SO(5) current state")
    isempty(stress_candidates) && error("Could not identify the stress tensor state")
    ej = first(current_candidates).energy
    et = first(stress_candidates).energy
    current_scale = (ej - e0) / 2
    stress_scale = (et - e0) / 3
    cylinder_scale = opt.calibration == :current ? current_scale : stress_scale

    sector_rows = [merge((
        nm = nm,
        u0 = opt.u0,
        v0 = opt.v0,
        calibration = string(opt.calibration),
        rank = rank,
        delta = (row.energy - e0) / cylinder_scale,
        energy_gap = row.energy - e0,
        zero_weight_multiplicity = 1,
    ), row) for (rank, row) in enumerate(raw)]
    rows = deduplicate_levels(sector_rows)

    write_csv(opt.out, rows)
    sector_path = endswith(lowercase(opt.out), ".csv") ? opt.out[1:end-4] * "_sector_states.csv" : opt.out * "_sector_states.csv"
    write_csv(sector_path, sector_rows)

    println()
    @printf("vacuum energy E0          = %.12f\n", e0)
    @printf("SO(5)-current energy EJ   = %.12f\n", ej)
    @printf("stress-tensor energy ET   = %.12f\n", et)
    @printf("current scale (EJ-E0)/2   = %.12f\n", current_scale)
    @printf("stress scale (ET-E0)/3    = %.12f\n", stress_scale)
    @printf("selected calibration      = %s\n", string(opt.calibration))
    @printf("check Delta_J, Delta_T    = %.6f, %.6f\n",
            (ej - e0) / cylinder_scale, (et - e0) / cylinder_scale)
    println("unique-level CSV written to $(opt.out)")
    println("all-sector CSV written to $(sector_path)")
    println()
    println("Lowest 20 states: rank, Delta, ell, SO(5) rep, P, E")
    for row in rows[1:min(20, length(rows))]
        @printf("%3d  %9.6f  %2d  %7s  %+2d  % .10f\n",
                row.rank, row.delta, row.ell, row.so5_rep,
                row.particle_hole, row.energy)
    end

    return rows
end

abspath(PROGRAM_FILE) == abspath((@__FILE__)) && main()
