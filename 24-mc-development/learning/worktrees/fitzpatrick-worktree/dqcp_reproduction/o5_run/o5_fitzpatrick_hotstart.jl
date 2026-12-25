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
FuzzifiED 1.3.0 can let native `*neupd` write one scratch eigenvector beyond the
Julia wrapper's `dim * nstates` allocation.  Keep that extra column throughout
the native call, then copy only the requested physical columns into their
long-lived matrix.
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
    # The padded native buffer dies here. Downstream state records share this
    # exact-size matrix instead of copying every column a second time.
    return eigval[1:count], copy(@view eigvec_buffer[:, 1:count])
end

"""
    fitz_resolve_degenerate_eigenvectors!(energies, states, hmat, workspace, sector;
                                         eig_tol=1e-8, num_th=FuzzifiED.NumThreads)

Resolve nonorthogonal ARPACK eigenvectors only inside sorted-energy clusters
whose full diameter is <= max(1e-11, min(1e-8, 0.1*eig_tol)). Cluster SVDs must
have full numerical column rank. Then diagonalize projected L2, and projected
C2 inside equal-L2 subclusters (absolute L2 tolerance 1e-8). All projections
use matrix-free Operators, one action vector at a time; no L2/C2 OpMat is built.
Scratch storage scales with the largest degenerate cluster, not the full
retained eigensystem. Singletons are normalized without mixing.

Both arrays are mutated in place, including native-buffer views. Columns stay
in their original slots; every energy is recomputed from that column's H
Rayleigh quotient. The caller MUST recompute H/label residuals and sort complete
energy/state/label records afterwards. On error, discard the possibly partially
updated arrays. Cross-energy-cluster overlaps >1e-6 fail before mutation; the
final complete overlap check uses the same threshold. No cross-cluster mixing.
"""
function fitz_resolve_degenerate_eigenvectors!(
    energies, states, hmat, workspace, sector;
    eig_tol=1e-8, num_th=FuzzifiED.NumThreads,
)
    started = time_ns()
    require(ok, message) = ok || error("Fitzpatrick degeneracy resolution: " * message)
    require(isfinite(eig_tol) && Float64(eig_tol) > 0 && num_th isa Integer && num_th >= 1,
        "invalid tolerance or thread count")
    require(energies isa AbstractVector && states isa AbstractMatrix &&
        eltype(energies) == Float64 && eltype(states) in (Float64, ComplexF64),
        "expected Float64 energies and Float64/ComplexF64 state matrix")
    dim, count = size(states)
    T = eltype(states)
    require(count == length(energies) && 1 <= count <= dim &&
        sector.basis.dim == dim && hmat isa OpMat{T} && hmat.dimd == hmat.dimf == dim,
        "incompatible energy/state/Hamiltonian/basis dimensions or element types")
    require(all(isfinite, energies) && all(isfinite, states), "nonfinite eigensystem")
    require(hasproperty(workspace, :l2_terms) && hasproperty(workspace, :c2_terms),
        "workspace must provide l2_terms and c2_terms")
    energy_tolerance = max(1e-11, min(1e-8, 0.1 * Float64(eig_tol)))
    l2_tolerance = 1e-8
    function clusters(values, tolerance)
        result = Vector{Int}[]
        for index in sortperm(values)
            # Compare to the cluster minimum, not the preceding eigenvalue:
            # adjacent small gaps must not chain into a wider energy interval.
            if isempty(result) || values[index] - values[first(last(result))] > tolerance
                push!(result, [index])
            else
                push!(last(result), index)
            end
        end
        return result
    end
    energy_clusters = clusters(energies, energy_tolerance)
    cluster_of = zeros(Int, count)
    for (index, members) in enumerate(energy_clusters)
        cluster_of[members] .= index
    end
    norms = [norm(@view states[:, j]) for j in 1:count]
    require(all(value -> isfinite(value) && value > 0, norms), "zero or invalid state norm")
    function overlaps()
        max_all, max_between = 0.0, 0.0
        for j in 2:count, i in 1:(j-1)
            value = abs(dot(@view(states[:, i]), @view(states[:, j]))) / (norms[i]*norms[j])
            max_all = max(max_all, value)
            cluster_of[i] != cluster_of[j] && (max_between = max(max_between, value))
        end
        return max_all, max_between
    end
    max_before, max_between_before = overlaps()
    require(max_between_before <= 1e-6,
        "different energy clusters overlap by $max_between_before (>1e-6); refusing to mix them")

    # A projected matrix needs only one native action vector at a time. Use
    # the complex Operator entry point even for real states, so imaginary
    # leakage is checked rather than silently discarded by its real wrapper.
    function projected_operator(q, terms)
        op = Operator(sector.basis, terms)
        k = size(q, 2)
        small = Matrix{T}(undef, k, k)
        for j in 1:k
            source = ComplexF64.(@view q[:, j])
            action = GC.@preserve op source begin
                *(op, source; num_th=num_th, disp_std=false)
            end
            require(all(isfinite, action), "nonfinite symmetry operator action")
            if T == Float64
                require(norm(imag.(action)) <= 1e-10 * max(norm(action), 1.0),
                    "symmetry action leaves the real representation")
            end
            for i in 1:k
                value = dot(@view(q[:, i]), action)
                small[i, j] = T == Float64 ? real(value) : value
            end
        end
        require(norm(small-small') <= 1e-9 * max(norm(small), 1.0),
            "projected symmetry operator is not Hermitian")
        return eigen(Hermitian((small+small')/2))
    end

    clusters_resolved, states_rotated = 0, 0
    minimum_singular = 1.0
    for indices in energy_clusters
        if length(indices) == 1
            index = only(indices)
            @views states[:, index] ./= norms[index]
            continue
        end
        block = Matrix{T}(states[:, indices])
        for (j, index) in enumerate(indices)
            @views block[:, j] ./= norms[index]
        end
        decomposition = svd!(block; full=false)
        rank_tolerance = max(size(block)...) * eps(Float64) * maximum(decomposition.S)
        require(minimum(decomposition.S) > rank_tolerance,
            "rank-deficient energy cluster $(indices): singular minimum $(minimum(decomposition.S)), threshold $rank_tolerance")
        minimum_singular = min(minimum_singular, minimum(decomposition.S))
        q = decomposition.U
        leigen = projected_operator(q, workspace.l2_terms)
        q = q * leigen.vectors
        for lindices in clusters(leigen.values, l2_tolerance)
            length(lindices) == 1 && continue
            cq = q[:, lindices]
            ceigen = projected_operator(cq, workspace.c2_terms)
            q[:, lindices] = cq * ceigen.vectors
        end
        states[:, indices] = q
        clusters_resolved += 1
        states_rotated += length(indices)
    end

    max_energy_shift = 0.0
    for j in 1:count
        state = Vector{T}(@view states[:, j])
        value_norm = norm(state)
        require(isfinite(value_norm) && value_norm > 0, "invalid resolved state norm")
        state ./= value_norm
        states[:, j] = state
        norms[j] = norm(state)
        hstate = GC.@preserve hmat state begin
            *(hmat, state; num_th=num_th)
        end
        require(all(isfinite, hstate), "nonfinite Hamiltonian action")
        rayleigh = dot(state, hstate) / dot(state, state)
        require(isfinite(rayleigh) && abs(imag(rayleigh)) <= 1e-10 * max(abs(rayleigh), 1.0),
            "nonreal/nonfinite Hamiltonian Rayleigh quotient")
        energy = real(rayleigh)
        max_energy_shift = max(max_energy_shift, abs(energy-energies[j]))
        energies[j] = energy
    end
    max_after, max_between_after = overlaps()
    require(max_after <= 1e-6,
        "resolved eigenstates still overlap by $max_after (>1e-6); refusing cross-cluster repair")
    return (
        max_overlap_before=max_before, max_overlap_after=max_after,
        max_intercluster_overlap_before=max_between_before,
        max_intercluster_overlap_after=max_between_after,
        clusters_resolved=clusters_resolved, states_rotated=states_rotated,
        max_cluster_size=maximum(length, energy_clusters),
        min_cluster_singular_value=minimum_singular,
        energy_cluster_tolerance=energy_tolerance, l2_cluster_tolerance=l2_tolerance,
        max_energy_shift=max_energy_shift, seconds=(time_ns()-started)/1e9,
    )
end
