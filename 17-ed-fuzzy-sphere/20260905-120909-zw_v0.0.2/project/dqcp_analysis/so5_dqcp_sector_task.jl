#!/usr/bin/env julia

# One symmetry-sector worker for the N_orb=10 SO(5) DQCP full-spectrum run.
# The 20 workers reproduce the exact zero-Cartan sector decomposition used by
# src/so5_dqcp_spectrum.jl, but persist each sector independently.

using FuzzifiED
using LinearAlgebra
using Printf

FuzzifiED.ElementType = Float64

const DISCRETE_SECTORS = (
    (1, 1, 1),
    (1, 1, -1),
    (1, -1, 0),
    (-1, -1, 1),
    (-1, -1, -1),
)

function parse_cli(args)
    opts = Dict(
        "nm" => "10",
        "states" => "50",
        "u0" => "1.0",
        "v0" => "-0.9437",
        "sector-index" => "1",
        "num-th" => "1",
        "eig-tol" => "1e-8",
        "ncv" => "0",
        "outdir" => joinpath(@__DIR__, "results", "nm10_sectors"),
    )
    for arg in args
        startswith(arg, "--") || error("Unknown argument: $arg")
        pair = split(arg[3:end], '='; limit=2)
        length(pair) == 2 || error("Use --name=value syntax: $arg")
        haskey(opts, pair[1]) || error("Unknown option --$(pair[1])")
        opts[pair[1]] = pair[2]
    end
    result = (
        nm=parse(Int, opts["nm"]),
        nstates=parse(Int, opts["states"]),
        u0=parse(Float64, opts["u0"]),
        v0=parse(Float64, opts["v0"]),
        sector_index=parse(Int, opts["sector-index"]),
        num_th=parse(Int, opts["num-th"]),
        eig_tol=parse(Float64, opts["eig-tol"]),
        ncv=parse(Int, opts["ncv"]),
        outdir=abspath(opts["outdir"]),
    )
    1 <= result.sector_index <= 20 || error("--sector-index must be in 1:20")
    result.nstates >= 1 || error("--states must be positive")
    result.num_th >= 1 || error("--num-th must be positive")
    return result
end

near(x, y; atol=8e-4) = abs(real(x) - y) < atol

function spin_from_l2(l2)
    value = max(real(l2), 0.0)
    candidate = round(Int, (-1 + sqrt(1 + 4value)) / 2)
    return near(value, candidate * (candidate + 1)) ? candidate : -1
end

const CASIMIR_TO_REP = (
    0 => "1", 2 => "5", 3 => "10", 5 => "14", 6 => "35",
    8 => "35prime", 9 => "30", 10 => "81", 14 => "55", 20 => "91",
)

function rep_from_c2(c2)
    for (casimir, label) in CASIMIR_TO_REP
        near(c2, casimir) && return label
    end
    return "C2=" * string(round(real(c2); digits=5))
end

function sector_from_index(index)
    labels = NamedTuple[]
    for p in (1, -1), (z1, z2, x) in DISCRETE_SECTORS, ry in (1, -1)
        push!(labels, (particle_hole=p, cartan_x1=z1, cartan_x2=z2, exchange_x=x, rotation_y=ry))
    end
    return labels[index]
end

function write_csv(path, rows)
    mkpath(dirname(path))
    columns = propertynames(first(rows))
    open(path, "w") do io
        println(io, join(columns, ','))
        for row in rows
            println(io, join((getproperty(row, column) for column in columns), ','))
        end
    end
end

function main(args=ARGS)
    opt = parse_cli(args)
    FuzzifiED.NumThreads = opt.num_th
    nf = 4
    no = nf * opt.nm
    ne = 2 * opt.nm
    sector = sector_from_index(opt.sector_index)

    qnd = [
        GetNeQNDiag(no),
        GetLz2QNDiag(opt.nm, nf),
        GetFlavQNDiag(opt.nm, nf, Dict(1 => 1, 3 => -1)),
        GetFlavQNDiag(opt.nm, nf, Dict(2 => 1, 4 => -1), 2),
    ]
    qnf = [
        GetParityQNOffd(opt.nm, nf, [3, 4, 1, 2], Dict(1 => -1, 2 => -1)),
        GetFlavPermQNOffd(opt.nm, nf, [[1, 3]], Dict(1 => -1)),
        GetFlavPermQNOffd(opt.nm, nf, [[2, 4]], Dict(2 => -1)),
        GetFlavPermQNOffd(opt.nm, nf, [2, 1, 4, 3]),
        GetRotyQNOffd(opt.nm, nf),
    ]
    cfs = Confs(no, [ne, 0, 0, 0], qnd)
    labels = [sector.particle_hole, sector.cartan_x1, sector.cartan_x2, sector.exchange_x, sector.rotation_y]
    basis = Basis(cfs, labels, qnf)
    basis.dim >= 1 || error("Sector $(opt.sector_index) is empty")

    omega = [i - j == nf / 2 ? 1 : 0 for i in 1:nf, j in 1:nf]
    h_terms = SimplifyTerms(
        GetDenIntTerms(opt.nm, nf, [opt.u0]) +
        GetPairIntTerms(opt.nm, nf, [opt.v0], omega)
    )
    hmat = OpMat(Operator(basis, h_terms))
    count = min(opt.nstates, basis.dim)
    energies, states = if basis.dim <= opt.nstates + 2
        decomposition = eigen(Hermitian(Matrix(hmat)))
        decomposition.values, decomposition.vectors
    else
        count = min(opt.nstates, basis.dim - 2)
        ncv = opt.ncv == 0 ? min(max(2 * count, count + 10), basis.dim) : min(opt.ncv, basis.dim)
        GetEigensystem(hmat, count; tol=opt.eig_tol, ncv=ncv, num_th=opt.num_th)
    end
    l2mat = OpMat(Operator(basis, GetL2Terms(opt.nm, nf)))
    c2mat = OpMat(Operator(basis, GetC2Terms(opt.nm, nf, :Sp)))

    rows = NamedTuple[]
    for index in eachindex(energies)
        state = states[:, index]
        l2 = real(state' * l2mat * state)
        c2 = real(state' * c2mat * state)
        push!(rows, (
            nm=opt.nm,
            sector_index=opt.sector_index,
            state_index=index,
            energy=real(energies[index]),
            l2=l2,
            ell=spin_from_l2(l2),
            c2=c2,
            so5_rep=rep_from_c2(c2),
            particle_hole=sector.particle_hole,
            cartan_x1=sector.cartan_x1,
            cartan_x2=sector.cartan_x2,
            exchange_x=sector.exchange_x,
            rotation_y=sector.rotation_y,
            basis_dimension=basis.dim,
            h_residual=norm(hmat * state - energies[index] * state),
        ))
    end

    path = joinpath(opt.outdir, @sprintf("sector_%02d.csv", opt.sector_index))
    write_csv(path, rows)
    @printf(
        "N=%d sector=%d labels=%s dim=%d kept=%d max_residual=%.3e wrote=%s\n",
        opt.nm, opt.sector_index, string(labels), basis.dim, count,
        maximum(row.h_residual for row in rows), path,
    )
end

abspath(PROGRAM_FILE) == abspath(@__FILE__) && main()
