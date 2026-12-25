#!/usr/bin/env julia

# Atomic zero-weight eigensystem worker for the approved N=10 DQCP K batch.
# It computes exactly one spectrum sector (1, 2, or 13).  The companion
# cache-aware K/OPE adapter never calls this worker and never diagonalizes.

using FuzzifiED
using LinearAlgebra
using Printf
using Serialization

include(joinpath(@__DIR__, "dqcp_kk_cache_contract_20260905.jl"))

FuzzifiED.ElementType = Float64

function parse_zero_cache_cli_20260905(args)
    opts = Dict(
        "nm" => "10",
        "states" => "50",
        "u0" => "1.0",
        "v0" => "-0.9437",
        "sector-index" => "1",
        "num-th" => "48",
        "eig-tol" => "1e-8",
        "ncv" => "110",
        "test-mode" => "false",
        "outdir" => "",
    )
    for arg in args
        startswith(arg, "--") || error("unknown argument: $arg")
        pair = split(arg[3:end], '='; limit=2)
        length(pair) == 2 || error("use --name=value syntax: $arg")
        haskey(opts, pair[1]) || error("unknown option --$(pair[1])")
        opts[pair[1]] = pair[2]
    end
    isempty(opts["outdir"]) && error("--outdir is required")
    result = (
        nm=parse(Int, opts["nm"]),
        nstates=parse(Int, opts["states"]),
        u0=parse(Float64, opts["u0"]),
        v0=parse(Float64, opts["v0"]),
        sector_index=parse(Int, opts["sector-index"]),
        num_th=parse(Int, opts["num-th"]),
        eig_tol=parse(Float64, opts["eig-tol"]),
        ncv=parse(Int, opts["ncv"]),
        test_mode=lowercase(opts["test-mode"]) == "true",
        outdir=abspath(opts["outdir"]),
    )
    result.nm >= 4 || error("--nm must be at least 4")
    result.sector_index in (1, 2, 13) || error("--sector-index must be 1, 2, or 13")
    result.nstates >= 4 || error("--states must be at least 4")
    result.num_th >= 1 || error("--num-th must be positive")
    result.eig_tol > 0 || error("--eig-tol must be positive")
    result.ncv >= result.nstates + 2 || error("--ncv must exceed --states by at least two")
    lowercase(opts["test-mode"]) in ("true", "false") || error("--test-mode must be true or false")
    if !result.test_mode
        result.nm == 10 || error("production requires --nm=10")
        result.u0 == 1.0 || error("production requires --u0=1.0")
        result.v0 == -0.9437 || error("production requires --v0=-0.9437")
        result.nstates == 50 || error("production requires --states=50")
    end
    isdir(result.outdir) || error("--outdir must be a pre-created unique run root")
    islink(result.outdir) && error("--outdir may not be a symlink")
    return result
end

function dqcp_zero_qnd_20260905(nm)
    nf = DQCP_KK_NF_20260905
    return [
        GetNeQNDiag(nf * nm),
        GetLz2QNDiag(nm, nf),
        GetFlavQNDiag(nm, nf, Dict(1 => 1, 3 => -1)),
        GetFlavQNDiag(nm, nf, Dict(2 => 1, 4 => -1), 2),
    ]
end

function dqcp_zero_qnf_20260905(nm)
    nf = DQCP_KK_NF_20260905
    return [
        GetParityQNOffd(nm, nf, [3, 4, 1, 2], Dict(1 => -1, 2 => -1)),
        GetFlavPermQNOffd(nm, nf, [[1, 3]], Dict(1 => -1)),
        GetFlavPermQNOffd(nm, nf, [[2, 4]], Dict(2 => -1)),
        GetFlavPermQNOffd(nm, nf, [2, 1, 4, 3]),
        GetRotyQNOffd(nm, nf),
    ]
end

near_zero_cache_20260905(x, y; atol=8e-4) = abs(real(x) - y) < atol

function spin_from_l2_zero_cache_20260905(l2)
    value = max(real(l2), 0.0)
    candidate = round(Int, (-1 + sqrt(1 + 4value)) / 2)
    return near_zero_cache_20260905(value, candidate * (candidate + 1)) ? candidate : -1
end

function hamiltonian_terms_zero_cache_20260905(nm, u0, v0)
    nf = DQCP_KK_NF_20260905
    omega = [i - j == nf / 2 ? 1.0 : 0.0 for i in 1:nf, j in 1:nf]
    return SimplifyTerms(
        GetDenIntTerms(nm, nf, [u0]) + GetPairIntTerms(nm, nf, [v0], omega),
    )
end

function atomic_write_zero_cache_20260905(writer, path)
    ispath(path) && error("refusing to overwrite existing output: $path")
    temporary, io = mktemp(dirname(path); cleanup=false)
    try
        writer(io)
        flush(io)
        close(io)
        ispath(path) && error("refusing to overwrite concurrently created output: $path")
        mv(temporary, path; force=false)
    catch
        isopen(io) && close(io)
        ispath(temporary) && rm(temporary; force=true)
        rethrow()
    end
    return path
end

function write_zero_metadata_20260905(path, payload)
    columns = (
        :schema_version, :model_id, :nm, :nf, :ne, :sector_index,
        :particle_hole, :cartan_x1, :cartan_x2, :exchange_x, :rotation_y,
        :basis_dim, :state_count, :u0, :v0, :eig_tol, :ncv,
        :max_h_residual, :max_l2_residual, :max_c2_residual,
        :max_state_norm_error, :states_file,
    )
    row = (
        schema_version=payload.schema_version,
        model_id=payload.model_id,
        nm=payload.nm,
        nf=payload.nf,
        ne=payload.ne,
        sector_index=payload.sector_index,
        particle_hole=payload.sector.particle_hole,
        cartan_x1=payload.sector.cartan_x1,
        cartan_x2=payload.sector.cartan_x2,
        exchange_x=payload.sector.exchange_x,
        rotation_y=payload.sector.rotation_y,
        basis_dim=payload.basis_dim,
        state_count=payload.state_count,
        u0=payload.u0,
        v0=payload.v0,
        eig_tol=payload.eig_tol,
        ncv=payload.ncv,
        max_h_residual=payload.max_h_residual,
        max_l2_residual=payload.max_l2_residual,
        max_c2_residual=payload.max_c2_residual,
        max_state_norm_error=payload.max_state_norm_error,
        states_file=@sprintf("zero_sector_%02d_states.jls", payload.sector_index),
    )
    atomic_write_zero_cache_20260905(path) do io
        println(io, join(columns, ','))
        println(io, join((getproperty(row, column) for column in columns), ','))
    end
end

function compute_zero_cache_20260905(opt)
    opt.test_mode && @warn "explicit non-production structural run" nm=opt.nm
    nf = DQCP_KK_NF_20260905
    ne = 2 * opt.nm
    qnd = dqcp_zero_qnd_20260905(opt.nm)
    qnf = dqcp_zero_qnf_20260905(opt.nm)
    cfs = Confs(nf * opt.nm, [ne, 0, 0, 0], qnd)
    basis = Basis(cfs, zero_basis_labels_20260905(opt.sector_index), qnf)
    count = min(opt.nstates, basis.dim - 2)
    opt.test_mode || count == 50 || error("N=10 sector did not retain fifty states")
    count >= 4 || error("sector basis is too small: dim=$(basis.dim)")

    hmat = OpMat(Operator(
        basis, hamiltonian_terms_zero_cache_20260905(opt.nm, opt.u0, opt.v0),
    ); num_th=opt.num_th, disp_std=false)
    ncv = min(opt.ncv, basis.dim)
    energies, state_matrix = GetEigensystem(
        hmat, count; tol=opt.eig_tol, ncv=ncv, num_th=opt.num_th, disp_std=false,
    )
    order = sortperm(real.(energies))
    energies = real.(energies[order])
    state_matrix = state_matrix[:, order]
    h_residuals = [begin
        state = state_matrix[:, i]
        image = hmat * state
        norm(image - energies[i] * state)
    end for i in eachindex(energies)]
    h_residuals_relative = [begin
        state = state_matrix[:, i]
        image = hmat * state
        h_residuals[i] / max(norm(image), abs(energies[i]), 1.0)
    end for i in eachindex(energies)]
    hmat = nothing
    GC.gc(true)

    l2mat = OpMat(Operator(basis, GetL2Terms(opt.nm, nf)); num_th=opt.num_th, disp_std=false)
    l2_values = [real(state_matrix[:, i]' * l2mat * state_matrix[:, i]) for i in eachindex(energies)]
    l2_residuals = [
        norm(l2mat * state_matrix[:, i] - l2_values[i] * state_matrix[:, i])
        for i in eachindex(energies)
    ]
    l2mat = nothing
    GC.gc(true)

    c2mat = OpMat(Operator(basis, GetC2Terms(opt.nm, nf, :Sp)); num_th=opt.num_th, disp_std=false)
    c2_values = [real(state_matrix[:, i]' * c2mat * state_matrix[:, i]) for i in eachindex(energies)]
    c2_residuals = [
        norm(c2mat * state_matrix[:, i] - c2_values[i] * state_matrix[:, i])
        for i in eachindex(energies)
    ]
    c2mat = nothing
    GC.gc(true)

    norm_errors = [abs(norm(state_matrix[:, i]) - 1) for i in eachindex(energies)]
    maximum(h_residuals) <= 5e-7 || error("absolute H residual gate failed")
    maximum(norm_errors) <= 1e-8 || error("state normalization gate failed")
    sector = zero_sector_labels_20260905(opt.sector_index)
    levels = [(
        operator_id=@sprintf("nm%d_zero_s%02d_k%d", opt.nm, opt.sector_index, i),
        state_index=i,
        energy=energies[i],
        ell=spin_from_l2_zero_cache_20260905(l2_values[i]),
        l2=l2_values[i],
        c2=c2_values[i],
        h_residual=h_residuals[i],
        h_residual_relative=h_residuals_relative[i],
        l2_residual=l2_residuals[i],
        c2_residual=c2_residuals[i],
        state=copy(state_matrix[:, i]),
    ) for i in eachindex(energies)]
    payload = (
        schema_version=DQCP_KK_SCHEMA_VERSION_20260905,
        model_id=DQCP_KK_MODEL_ID_20260905,
        cache_kind="zero",
        nm=opt.nm,
        nf=nf,
        ne=ne,
        u0=opt.u0,
        v0=opt.v0,
        sector_index=opt.sector_index,
        sector=sector,
        basis_dim=basis.dim,
        state_count=length(levels),
        eig_tol=opt.eig_tol,
        ncv=ncv,
        max_h_residual=maximum(h_residuals),
        max_h_residual_relative=maximum(h_residuals_relative),
        max_l2_residual=maximum(l2_residuals),
        max_c2_residual=maximum(c2_residuals),
        max_state_norm_error=maximum(norm_errors),
        residual_definition="absolute norm(Hpsi-Epsi); relative residual stored separately",
        levels=levels,
    )
    state_path = joinpath(opt.outdir, @sprintf("zero_sector_%02d_states.jls", opt.sector_index))
    metadata_path = joinpath(opt.outdir, @sprintf("zero_sector_%02d.csv", opt.sector_index))
    atomic_write_zero_cache_20260905(state_path) do io
        serialize(io, payload)
    end
    write_zero_metadata_20260905(metadata_path, payload)
    @printf(
        "zero cache N=%d sector=%d dim=%d states=%d max_H_res=%.3e wrote=%s\n",
        opt.nm, opt.sector_index, basis.dim, length(levels),
        payload.max_h_residual, state_path,
    )
    return payload
end

function zero_cache_main_20260905(args=ARGS)
    opt = parse_zero_cache_cli_20260905(args)
    FuzzifiED.NumThreads = opt.num_th
    return compute_zero_cache_20260905(opt)
end

abspath(PROGRAM_FILE) == abspath(@__FILE__) && zero_cache_main_20260905()
