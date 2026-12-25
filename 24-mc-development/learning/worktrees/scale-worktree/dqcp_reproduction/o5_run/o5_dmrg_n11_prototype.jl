#!/usr/bin/env julia

"""
O(5) fuzzy-sphere DMRG prototype for N_orb >= 11.

The ED code resolves five diagonal quantum numbers.  Stock ITensors 0.9 has a
four-QN ceiling, so this driver conserves (Ne, q1, q2, vector parity) and adds
`kappa_lz * (2 Lz)^2` to the variational Hamiltonian.  This selects the Lz=0
member of each integer-spin multiplet without requiring a fifth ITensor QN.
Reported physical energies have the measured penalty subtracted again.

This is deliberately separate from `o5_vector_scan.jl` and from the N=10 ED
Slurm script.  It does not submit jobs.
"""

using FuzzifiED
using ITensors, ITensorMPS
using LinearAlgebra
using Printf
using Serialization

FuzzifiED.ElementType = Float64
LinearAlgebra.BLAS.set_num_threads(1)

include(joinpath(@__DIR__, "o5_vector_scan.jl"))

function parse_dmrg_cli(args)
    opt = Dict(
        "mode" => "inspect",
        "nm" => "11",
        "u1" => "0.197",
        "h1" => "-0.0985",
        "kappa-lz" => "1.0",
        "q1" => "0",
        "q2" => "0",
        "parity" => "0",
        "states" => "1",
        "sweeps" => "4",
        "maxdim" => "256",
        "cutoff" => "1e-8",
        "noise" => "1e-5",
        "weight" => "100.0",
        "resume" => "false",
        "outdir" => joinpath(@__DIR__, "dmrg_results"),
    )
    for arg in args
        startswith(arg, "--") || error("Expected --key=value, got: $arg")
        item = split(arg[3:end], "="; limit=2)
        length(item) == 2 || error("Expected --key=value, got: $arg")
        haskey(opt, item[1]) || error("Unknown option --$(item[1])")
        opt[item[1]] = item[2]
    end
    mode = Symbol(opt["mode"])
    mode in (:inspect, :build, :pilot) || error("--mode must be inspect, build, or pilot")
    parsed = (
        mode=mode,
        nm=parse(Int, opt["nm"]),
        u1=parse(Float64, opt["u1"]),
        h1=parse(Float64, opt["h1"]),
        kappa_lz=parse(Float64, opt["kappa-lz"]),
        q1=parse(Int, opt["q1"]),
        q2=parse(Int, opt["q2"]),
        parity=mod(parse(Int, opt["parity"]), 2),
        nstates=parse(Int, opt["states"]),
        nsweeps=parse(Int, opt["sweeps"]),
        maxdim=parse(Int, opt["maxdim"]),
        cutoff=parse(Float64, opt["cutoff"]),
        noise=parse(Float64, opt["noise"]),
        weight=parse(Float64, opt["weight"]),
        resume=lowercase(opt["resume"]) in ("true", "1", "yes"),
        outdir=abspath(opt["outdir"]),
    )
    parsed.nm >= 3 || error("N_orb must be at least 3")
    parsed.kappa_lz > 0 || error("--kappa-lz must be positive")
    parsed.nstates >= 1 || error("--states must be positive")
    parsed.nsweeps >= 1 || error("--sweeps must be positive")
    parsed.maxdim >= 2 || error("--maxdim must be at least 2")
    parsed.cutoff > 0 || error("--cutoff must be positive")
    return parsed
end

"""Return Terms for Q^2 where Q=sum_o charge[o] n_o."""
function diagonal_charge_square_terms(charge::Vector{Int64})
    terms = Term[]
    for i in eachindex(charge)
        qi = charge[i]
        qi == 0 && continue
        push!(terms, Term(qi^2, Int64[1, i, 0, i]))
        for j in (i + 1):length(charge)
            qj = charge[j]
            qj == 0 && continue
            push!(terms, Term(2qi * qj, Int64[1, i, 0, i, 1, j, 0, j]))
        end
    end
    return SimplifyTerms(terms)
end

"""
Construct the physical terms, Lz penalty, observables, and the four diagonal
QNs used by stock ITensors.
"""
function dmrg_model(opt)
    ws = build_workspace(opt.nm; materialize_sectors=false)
    physical_terms = SimplifyTerms(
        ws.density_terms - opt.u1 * ws.gradient_terms + opt.h1 * ws.field_terms
    )
    lz2_square_terms = diagonal_charge_square_terms(ws.qnd[2].charge)
    variational_terms = SimplifyTerms(
        physical_terms + opt.kappa_lz * lz2_square_terms
    )
    dmrg_qnd = [ws.qnd[1], ws.qnd[3], ws.qnd[4], ws.qnd[5]]
    return (
        ws=ws,
        qnd=dmrg_qnd,
        physical_terms=physical_terms,
        variational_terms=variational_terms,
        lz2_square_terms=lz2_square_terms,
        l2_terms=SimplifyTerms(ws.l2_terms),
        c2_terms=SimplifyTerms(ws.c2_terms),
    )
end

"""
Find a one-particle-per-orbital product state in a requested O(5) weight and
vector-parity sector.  One particle in every Landau orbital makes Lz exactly
zero, so it is also a good starting point for the penalty calculation.
"""
function product_state_flavours(nm::Int, q1_target::Int, q2_target::Int,
                                parity_target::Int)
    # flavour contributions: f1/f2 carry +/-q1, f3/f4 carry +/-q2,
    # f5 is the zero weight of the O(5) vector, f6 is the singlet.
    contrib = ((1, 0, 1), (-1, 0, 1), (0, 1, 1),
               (0, -1, 1), (0, 0, 1), (0, 0, 0))
    paths = Dict{NTuple{3,Int},Vector{Int}}((0, 0, 0) => Int[])
    for _ in 1:nm
        next_paths = Dict{NTuple{3,Int},Vector{Int}}()
        for (key, path) in paths
            for flavour in 1:6
                dq1, dq2, dp = contrib[flavour]
                next_key = (key[1] + dq1, key[2] + dq2, mod(key[3] + dp, 2))
                abs(next_key[1]) <= nm || continue
                abs(next_key[2]) <= nm || continue
                if !haskey(next_paths, next_key)
                    next_paths[next_key] = [path; flavour]
                end
            end
        end
        paths = next_paths
    end
    target = (q1_target, q2_target, mod(parity_target, 2))
    haskey(paths, target) || error(
        "No one-particle-per-orbital product state for sector $target at nm=$nm"
    )
    return paths[target]
end

function product_state_bits(nm::Int, q1::Int, q2::Int, parity::Int)
    flavours = product_state_flavours(nm, q1, q2, parity)
    bits = zeros(Int, 6nm)
    for (m, flavour) in enumerate(flavours)
        bits[(m - 1) * 6 + flavour] = 1
    end
    return bits
end

function measured_charge(bits, qnd)
    value = dot(bits, qnd.charge)
    return qnd.modul == 1 ? value : mod(value, qnd.modul)
end

function verify_product_state(bits, model, opt)
    full = model.ws.qnd
    values = [measured_charge(bits, qn) for qn in full]
    expected = [opt.nm, 0, opt.q1, opt.q2, opt.parity]
    values == expected || error("Initial product-state charges $values != $expected")
    return values
end

function parameter_tag(opt)
    encode(x) = replace(@sprintf("%.8g", x), "." => "p", "-" => "m", "+" => "")
    return "nm$(opt.nm)_u$(encode(opt.u1))_h$(encode(opt.h1))_k$(encode(opt.kappa_lz))"
end

function atomic_serialize(path, object)
    mkpath(dirname(path))
    temporary = path * ".tmp"
    serialize(temporary, object)
    mv(temporary, path; force=true)
    return path
end

function cache_path(opt)
    return joinpath(opt.outdir, "mpo_$(parameter_tag(opt)).jls")
end

function build_mpo_cache(model, opt)
    mkpath(opt.outdir)
    sites = GetSites(model.qnd)
    @printf("building H+kappa*(2Lz)^2 MPO: %d terms\n", length(model.variational_terms))
    t0 = time()
    hvar = MPO(OpSum(model.variational_terms), sites)
    @printf("  done in %.2fs; max link dim=%d\n", time() - t0, maxlinkdim(hvar))

    @printf("building (2Lz)^2 MPO: %d terms\n", length(model.lz2_square_terms))
    lz2sq = MPO(OpSum(model.lz2_square_terms), sites)
    @printf("building L2 MPO: %d terms\n", length(model.l2_terms))
    l2 = MPO(OpSum(model.l2_terms), sites)
    @printf("building C2 MPO: %d terms\n", length(model.c2_terms))
    c2 = MPO(OpSum(model.c2_terms), sites)

    cache = (
        nm=opt.nm, u1=opt.u1, h1=opt.h1, kappa_lz=opt.kappa_lz,
        sites=sites, hvar=hvar, lz2sq=lz2sq, l2=l2, c2=c2,
    )
    path = atomic_serialize(cache_path(opt), cache)
    @printf("MPO cache: %s (%.2f MiB)\n", path, filesize(path) / 2.0^20)
    return cache
end

function load_or_build_cache(model, opt)
    path = cache_path(opt)
    if isfile(path)
        cache = deserialize(path)
        (cache.nm, cache.u1, cache.h1, cache.kappa_lz) ==
            (opt.nm, opt.u1, opt.h1, opt.kappa_lz) ||
            error("MPO cache metadata mismatch: $path")
        return cache
    end
    return build_mpo_cache(model, opt)
end

function sweep_maxdim(opt, sweep)
    ramp = (20, 50, 100, 200, 400, 800)
    return min(opt.maxdim, sweep <= length(ramp) ? ramp[sweep] : opt.maxdim)
end

function run_pilot(model, opt)
    cache = load_or_build_cache(model, opt)
    bits = product_state_bits(opt.nm, opt.q1, opt.q2, opt.parity)
    verify_product_state(bits, model, opt)
    state_strings = string.(bits)
    sector_tag = "q1$(opt.q1)_q2$(opt.q2)_p$(opt.parity)"
    result_dir = joinpath(opt.outdir, parameter_tag(opt), sector_tag)
    mkpath(result_dir)

    completed_states = MPS[]
    rows = NamedTuple[]
    for state_index in 1:opt.nstates
        complete_path = joinpath(result_dir, "state_$(state_index)_complete.jls")
        checkpoint_path = joinpath(result_dir, "state_$(state_index)_checkpoint.jls")
        if opt.resume && isfile(complete_path)
            done = deserialize(complete_path)
            push!(completed_states, done.psi)
            push!(rows, done.row)
            @printf("state %d already complete; resumed\n", state_index)
            continue
        end

        if opt.resume && isfile(checkpoint_path)
            checkpoint = deserialize(checkpoint_path)
            psi = checkpoint.psi
            first_sweep = checkpoint.sweep + 1
            @printf("state %d resumes at sweep %d\n", state_index, first_sweep)
        else
            psi = state_index == 1 ? MPS(cache.sites, state_strings) :
                randomMPS(cache.sites, state_strings; linkdims=min(20, opt.maxdim))
            first_sweep = 1
        end

        variational_energy = NaN
        for sweep in first_sweep:opt.nsweeps
            dim = sweep_maxdim(opt, sweep)
            if isempty(completed_states)
                variational_energy, psi = dmrg(
                    cache.hvar, psi; nsweeps=1, maxdim=[dim],
                    cutoff=[opt.cutoff], noise=[opt.noise], outputlevel=1,
                )
            else
                variational_energy, psi = dmrg(
                    cache.hvar, completed_states, psi; nsweeps=1,
                    maxdim=[dim], cutoff=[opt.cutoff], noise=[opt.noise],
                    weight=opt.weight, outputlevel=1,
                )
            end
            atomic_serialize(checkpoint_path, (
                psi=psi, sweep=sweep, variational_energy=variational_energy,
            ))
        end

        lz2sq = real(inner(psi', cache.lz2sq, psi))
        physical_energy = real(inner(psi', cache.hvar, psi)) - opt.kappa_lz * lz2sq
        l2 = real(inner(psi', cache.l2, psi))
        c2 = real(inner(psi', cache.c2, psi))
        row = (
            state=state_index, physical_energy=physical_energy,
            variational_energy=variational_energy, lz2_square=lz2sq,
            l2=l2, c2=c2, maxlinkdim=maxlinkdim(psi),
        )
        atomic_serialize(complete_path, (psi=psi, row=row))
        isfile(checkpoint_path) && rm(checkpoint_path; force=true)
        push!(completed_states, psi)
        push!(rows, row)
        @printf("state %d: Ephys=%.12g  <(2Lz)^2>=%.3e  L2=%.8g  C2=%.8g  chi=%d\n",
                state_index, physical_energy, lz2sq, l2, c2, maxlinkdim(psi))
    end

    table_path = joinpath(result_dir, "spectrum.tsv")
    open(table_path, "w") do io
        println(io, "state\tphysical_energy\tvariational_energy\tlz2_square\tl2\tc2\tmaxlinkdim")
        for row in rows
            println(io, join((row.state, row.physical_energy, row.variational_energy,
                              row.lz2_square, row.l2, row.c2, row.maxlinkdim), '\t'))
        end
    end
    println("spectrum: $table_path")
    return rows
end

function inspect_model(model, opt)
    bits = product_state_bits(opt.nm, opt.q1, opt.q2, opt.parity)
    values = verify_product_state(bits, model, opt)
    @printf("N_orb=%d, fermion sites=%d\n", opt.nm, model.ws.no)
    @printf("terms: Hphys=%d, Hvar=%d, (2Lz)^2=%d, L2=%d, C2=%d\n",
            length(model.physical_terms), length(model.variational_terms),
            length(model.lz2_square_terms), length(model.l2_terms),
            length(model.c2_terms))
    println("ITensor QNs: " * join((q.name for q in model.qnd), ", "))
    println("initial-state full charges [Ne,Lz2,q1,q2,parity] = $values")
    return nothing
end

function main_dmrg(args=ARGS)
    opt = parse_dmrg_cli(args)
    model = dmrg_model(opt)
    inspect_model(model, opt)
    opt.mode == :inspect && return nothing
    opt.mode == :build && return build_mpo_cache(model, opt)
    return run_pilot(model, opt)
end

abspath(PROGRAM_FILE) == abspath(@__FILE__) && main_dmrg()
