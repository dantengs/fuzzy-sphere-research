#!/usr/bin/env julia

# Same-basis ARPACK warm starts for the Fitzpatrick generator calculation.
# A cache entry stores one ground state per physical symmetry sector.  It is
# an initial vector only: no completed eigensystem or Krylov workspace is
# restored, so every requested spectrum is still recomputed and checked.

using Random
using Serialization
using SHA

const FITZ_HOTSTART_SCHEMA = 1
const FITZ_HOTSTART_MODEL_SCHEMA = "o5-vector-highest-weight-v1"
const FITZ_BASIS_SOURCE_SHA256 = bytes2hex(sha256(read(joinpath(
    @__DIR__, "o5_vector_scan.jl",
))))
const FITZ_MANIFEST_SHA256 = let project_path = Base.active_project()
    manifest_path = project_path === nothing ? nothing :
        joinpath(dirname(project_path), "Manifest.toml")
    manifest_path !== nothing && isfile(manifest_path) ?
        bytes2hex(sha256(read(manifest_path))) : "missing"
end

fitz_sector_descriptor(sector) = (
    parity=sector.parity, ry=sector.ry, q1=sector.q1, q2=sector.q2,
    z1=sector.z1, z2=sector.z2, x=sector.x,
)

fitz_signed_tag(value) = value < 0 ? "m$(abs(value))" : "p$(value)"

function fitz_sector_tag(sector)
    values = (sector.q1, sector.q2, sector.parity, sector.ry,
              sector.z1, sector.z2, sector.x)
    names = ("q1", "q2", "p", "ry", "z1", "z2", "x")
    return join((name * fitz_signed_tag(value)
                 for (name, value) in zip(names, values)), '_')
end

fitz_float_bits_tag(value) =
    string(reinterpret(UInt64, Float64(value)); base=16, pad=16)

function fitz_seed_path(checkpoint_dir, workspace, sector)
    filename = @sprintf(
        "nm%d_%s_canonical_ground.jls", workspace.nm, fitz_sector_tag(sector),
    )
    return joinpath(checkpoint_dir, "canonical_seeds", filename)
end

function fitz_basis_metadata_fingerprint(workspace, sector, dim)
    description = join((
        FITZ_HOTSTART_MODEL_SCHEMA,
        string(VERSION),
        string(Base.pkgversion(FuzzifiED)),
        string(FuzzifiED.ElementType),
        string(workspace.nm), string(workspace.nf), string(workspace.no),
        string(workspace.ne), string(workspace.sector_mode),
        string(sector.parity), string(sector.ry), string(sector.q1),
        string(sector.q2), string(sector.z1), string(sector.z2),
        string(sector.x), string(dim),
    ), '|')
    return bytes2hex(sha256(codeunits(description)))
end

function fitz_preserve_previous(path)
    isfile(path) || return nothing
    backup = path * ".previous"
    isfile(backup) && rm(backup; force=true)
    try
        Base.Filesystem.hardlink(path, backup)
    catch
        cp(path, backup; force=true)
    end
    return backup
end

"""Write a seed atomically and retain one recoverable previous generation."""
function fitz_atomic_serialize(path, payload)
    directory = dirname(path)
    mkpath(directory)
    temporary = tempname(directory)
    try
        open(temporary, "w") do io
            serialize(io, payload)
            flush(io)
        end
        backup = fitz_preserve_previous(path)
        if Sys.iswindows() && isfile(path)
            rm(path; force=true)
        end
        try
            mv(temporary, path; force=true)
        catch
            if !isfile(path) && backup !== nothing && isfile(backup)
                cp(backup, path; force=true)
            end
            rethrow()
        end
    finally
        isfile(temporary) && rm(temporary; force=true)
    end
    return path
end

function fitz_read_serialized(path)
    failures = String[]
    for candidate in (path, path * ".previous")
        isfile(candidate) || continue
        try
            return open(deserialize, candidate)
        catch err
            push!(failures, "$candidate: $(sprint(showerror, err))")
        end
    end
    error("Could not read warm-start seed $path: $(join(failures, "; "))")
end

function fitz_safe_conf_id(cfs::Confs, configuration::Int64)
    configuration < 0 && return 0
    id = GetConfId(cfs, configuration)
    return 1 <= id <= cfs.ncf && cfs.conf[id] == configuration ? id : 0
end

"""
Save one physical configuration amplitude per symmetry-basis group.

These canonical coordinates survive deterministic changes of group ordering,
sign, and phase when the same Basis is rebuilt in another process or node.
"""
function write_fitz_ground_seed(path, workspace, sector, point, basis, state)
    started = time_ns()
    length(state) == basis.dim || error("state/basis dimension mismatch")
    representative_confs = fill(typemin(Int64), basis.dim)
    representative_amplitudes = zeros(ComplexF64, basis.dim)
    for id in eachindex(basis.cfs.conf)
        group = basis.cfgr[id]
        group >= 1 || continue
        if representative_confs[group] == typemin(Int64)
            representative_confs[group] = basis.cfs.conf[id]
            representative_amplitudes[group] = state[group] * basis.cffac[id]
        end
    end
    all(!=(typemin(Int64)), representative_confs) ||
        error("could not choose a representative for every basis group")
    payload = (
        kind=:o5_fitz_canonical_ground_seed,
        schema=FITZ_HOTSTART_SCHEMA,
        model_schema=FITZ_HOTSTART_MODEL_SCHEMA,
        basis_source_sha256=FITZ_BASIS_SOURCE_SHA256,
        manifest_sha256=FITZ_MANIFEST_SHA256,
        basis_metadata_fingerprint=fitz_basis_metadata_fingerprint(
            workspace, sector, basis.dim,
        ),
        sector=fitz_sector_descriptor(sector),
        basis_dimension=basis.dim,
        source_point=(u1=Float64(point.u1), h1=Float64(point.h1)),
        representative_confs=representative_confs,
        representative_amplitudes=representative_amplitudes,
    )
    fitz_atomic_serialize(path, payload)
    return (
        bytes=filesize(path),
        seconds=(time_ns() - started) / 1e9,
    )
end

function load_fitz_ground_seed(path, workspace, sector, basis)
    started = time_ns()
    miss() = (state=nothing, bytes=0,
              seconds=(time_ns() - started) / 1e9, source_point=nothing)
    (isfile(path) || isfile(path * ".previous")) || return miss()
    payload = try
        fitz_read_serialized(path)
    catch err
        @warn "Ignoring unreadable Fitzpatrick warm-start seed" path exception=(err, catch_backtrace())
        return miss()
    end
    required = (
        :kind, :schema, :model_schema, :basis_metadata_fingerprint,
        :sector, :basis_dimension, :source_point, :representative_confs,
        :representative_amplitudes,
    )
    missing = [name for name in required if !hasproperty(payload, name)]
    if !isempty(missing)
        @warn "Ignoring Fitzpatrick seed with missing fields" path missing
        return miss()
    end
    provenance_valid =
        (!hasproperty(payload, :basis_source_sha256) ||
         payload.basis_source_sha256 == FITZ_BASIS_SOURCE_SHA256) &&
        (!hasproperty(payload, :manifest_sha256) ||
         payload.manifest_sha256 == FITZ_MANIFEST_SHA256)
    valid = (
        payload.kind == :o5_fitz_canonical_ground_seed &&
        payload.schema == FITZ_HOTSTART_SCHEMA &&
        payload.model_schema == FITZ_HOTSTART_MODEL_SCHEMA &&
        payload.sector == fitz_sector_descriptor(sector) &&
        payload.basis_dimension == basis.dim &&
        provenance_valid &&
        payload.basis_metadata_fingerprint ==
            fitz_basis_metadata_fingerprint(workspace, sector, basis.dim)
    )
    if !valid
        @warn "Ignoring incompatible Fitzpatrick warm-start seed" path
        return miss()
    end
    if !hasproperty(payload, :basis_source_sha256) ||
       !hasproperty(payload, :manifest_sha256)
        @warn "Loading legacy Fitzpatrick seed without source provenance; it will be upgraded on write" path
    end
    confs = payload.representative_confs
    amplitudes = payload.representative_amplitudes
    if !(confs isa AbstractVector && amplitudes isa AbstractVector &&
         length(confs) == basis.dim == length(amplitudes) &&
         all(value -> value isa Integer, confs) &&
         all(value -> value isa Number && isfinite(value), amplitudes))
        @warn "Ignoring malformed Fitzpatrick warm-start seed arrays" path
        return miss()
    end
    state = zeros(ComplexF64, basis.dim)
    seen = falses(basis.dim)
    for (configuration, amplitude) in zip(confs, amplitudes)
        id = fitz_safe_conf_id(basis.cfs, Int64(configuration))
        if id == 0
            @warn "Canonical representative absent from rebuilt Confs" path configuration
            return miss()
        end
        group = basis.cfgr[id]
        if group < 1 || seen[group]
            @warn "Canonical representatives no longer map one-to-one" path group
            return miss()
        end
        coefficient = basis.cffac[id]
        if abs(coefficient) <= 1e-14
            @warn "Canonical representative has zero coefficient" path configuration
            return miss()
        end
        state[group] = amplitude / coefficient
        seen[group] = true
    end
    all(seen) || begin
        @warn "Canonical seed did not cover rebuilt Basis" path
        return miss()
    end
    state_norm = norm(state)
    imaginary_norm = norm(imag.(state))
    if !(isfinite(state_norm) && state_norm > 0 &&
         imaginary_norm <= 5e-11 * max(state_norm, 1.0))
        @warn "Canonical seed rebuilt as zero, non-finite, or genuinely complex" path
        return miss()
    end
    result = real.(state)
    result ./= norm(result)
    return (
        state=result,
        bytes=isfile(path) ? filesize(path) : filesize(path * ".previous"),
        seconds=(time_ns() - started) / 1e9,
        source_point=payload.source_point,
    )
end

function prepare_fitz_solver_seed!(state, workspace, sector, point, relative_noise)
    isempty(state) && error("Cannot prepare an empty solver seed")
    all(isfinite, state) || error("initvec contains non-finite values")
    state_norm = norm(state)
    isfinite(state_norm) && state_norm > 0 ||
        error("initvec has zero or non-finite norm")
    state ./= state_norm
    if relative_noise > 0
        material = join((
            fitz_basis_metadata_fingerprint(workspace, sector, length(state)),
            fitz_float_bits_tag(point.u1), fitz_float_bits_tag(point.h1),
        ), '|')
        digest = bytes2hex(sha256(codeunits(material)))
        rng = Random.Xoshiro(parse(UInt64, digest[1:16]; base=16))
        scale = relative_noise / sqrt(length(state))
        for index in eachindex(state)
            state[index] += scale * randn(rng)
        end
        state ./= norm(state)
    end
    return state
end

function fitz_effective_ncv(requested, count, dim)
    value = requested == 0 ? min(max(2 * count, count + 10), dim) :
                             min(requested, dim)
    value >= count + 2 || error(
        "ncv must be at least two larger than nstates=$count; got $value",
    )
    return value
end

"""
FuzzifiED 1.3.0 can let native `*neupd` write one scratch eigenvector beyond
the Julia wrapper's `dim * nstates` allocation.  Keep that extra column alive
and return only the requested physical eigenvectors.
"""
function safe_fitz_get_eigensystem(
    mat::OpMat{Float64}, nst::Integer;
    tol::Real=1e-8, ncv::Integer=0,
    initvec::AbstractVector{<:Real}=Float64[],
    num_th::Integer=FuzzifiED.NumThreads,
    disp_std::Bool=!FuzzifiED.SilentStd,
)
    dim = Int(mat.dimd)
    count = Int(nst)
    count >= 1 || error("eigenstate count must be at least one")
    count <= dim - 2 || error(
        "safe native ARPACK needs nstates <= dim-2; got $count for dim=$dim",
    )
    eigen_ncv = fitz_effective_ncv(Int(ncv), count, dim)
    tolerance = Float64(tol)
    threads = Int64(num_th)
    display = Int64(disp_std ? 1 : 0)
    native_count = Int64(count)
    native_ncv = Int64(eigen_ncv)
    initial = Vector{Float64}(initvec)
    isempty(initial) || length(initial) == dim || error(
        "initvec length $(length(initial)) does not match matrix dimension $dim",
    )
    eigval = Vector{Float64}(undef, count + 1)
    eigvec_buffer = Matrix{Float64}(undef, dim, count + 1)
    colptr, rowid, elval = mat.colptr, mat.rowid, mat.elval
    GC.@preserve colptr rowid elval initial eigval eigvec_buffer begin
        if isempty(initial)
            @ccall FuzzifiED.Libpath.__diag_re_MOD_diagonalisation_re(
                mat.dimd::Ref{Int64}, mat.sym_q::Ref{Int64}, mat.nel::Ref{Int64},
                colptr::Ref{Int64}, rowid::Ref{Int64}, elval::Ref{Float64},
                native_count::Ref{Int64}, tolerance::Ref{Float64},
                native_ncv::Ref{Int64}, eigval::Ref{Float64},
                eigvec_buffer::Ref{Float64}, threads::Ref{Int64},
                display::Ref{Int64}
            )::Nothing
        else
            @ccall FuzzifiED.Libpath.__diag_re_MOD_diagonalisation_init_re(
                mat.dimd::Ref{Int64}, mat.sym_q::Ref{Int64}, mat.nel::Ref{Int64},
                colptr::Ref{Int64}, rowid::Ref{Int64}, elval::Ref{Float64},
                native_count::Ref{Int64}, tolerance::Ref{Float64},
                native_ncv::Ref{Int64}, initial::Ref{Float64},
                eigval::Ref{Float64}, eigvec_buffer::Ref{Float64},
                threads::Ref{Int64}, display::Ref{Int64}
            )::Nothing
        end
    end
    return eigval[1:count], @view(eigvec_buffer[:, 1:count])
end
