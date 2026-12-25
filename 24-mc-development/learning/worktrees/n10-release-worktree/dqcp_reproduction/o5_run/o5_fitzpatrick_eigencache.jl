# Completed, bounded low-energy eigensystems for ordinary O(5) continuation.
# Include after o5_vector_scan.jl and o5_fitzpatrick_hotstart.jl.
# No Basis/Confs/Operator/native objects or Julia Serialization are persisted.
# Each state is streamed with its labels; scratch storage is O(dim), not O(dim*nev).

using SHA
using TOML
using LinearAlgebra

const FITZ_EIGENCACHE_SCHEMA = 1
const FITZ_EIGENCACHE_MODEL = "o5-vector-highest-weight-v1"
const FITZ_EIGENCACHE_MAGIC = "O5FITZEC1\n"
const FITZ_EIGENCACHE_HEADER_LIMIT = 1024 * 1024
const FITZ_EIGENCACHE_CHUNK = 8192

_fitz_ec_require(ok, message) = ok || error("Fitzpatrick eigencache: " * message)
_fitz_ec_exists(path) = ispath(path) || islink(path)
_fitz_ec_text(value) = sprint(io -> TOML.print(io, value; sorted=true))
_fitz_ec_digest(value) = bytes2hex(sha256(_fitz_ec_text(value)))
_fitz_ec_filehash(path) = open(io -> bytes2hex(sha256(io)), path, "r")
_fitz_ec_bits(value) = string(reinterpret(UInt64, Float64(value)); base=16, pad=16)
_fitz_ec_marker(path) = path * ".complete.sha256"

# Buffer small structural records before feeding SHA. Never form a giant
# representation/string of a Basis or Hamiltonian.
function _fitz_ec_streamhash(emit)
    ctx, buffer = SHA.SHA2_256_CTX(), IOBuffer()
    function drain(force=false)
        if position(buffer) >= 65536 || force
            SHA.update!(ctx, take!(buffer))
        end
    end
    emit(buffer, drain)
    drain(true)
    return bytes2hex(SHA.digest!(ctx))
end

function _fitz_ec_termhash(terms)
    return _fitz_ec_streamhash() do io, drain
        write(io, Int64(length(terms)))
        for term in terms
            _fitz_ec_require(isfinite(term.coeff), "nonfinite Hamiltonian term")
            write(io, ComplexF64(term.coeff), Int64(length(term.cstr)))
            for value in term.cstr
                write(io, Int64(value))
            end
            drain()
        end
    end
end

"""Validate active coordinates and return canonical representatives in config order.

Only grel[1:grsz[g],g] and cffac at active configurations are read. Inactive
cffac and unused grel slots can contain undefined storage. The structural hash
uses physical configurations and canonical group representatives, so group and
member permutations and a common phase per group leave it unchanged. All active
coefficient ratios and group norms are checked separately in the file protocol.
"""
function _fitz_ec_basis(basis)
    dim, ncf = Int(basis.dim), Int(basis.cfs.ncf)
    confs = basis.cfs.conf
    _fitz_ec_require(dim > 0 && length(confs) == ncf &&
        length(basis.cfgr) == length(basis.cffac) == ncf &&
        length(basis.grsz) == dim && size(basis.grel) == (basis.szz, dim),
        "invalid basis dimensions")
    _fitz_ec_require(all(i -> confs[i] >= 0 &&
        (i == 1 || confs[i-1] < confs[i]), eachindex(confs)),
        "Confs must contain strictly ordered nonnegative configurations")
    reps = fill(ncf + 1, dim)
    seen = falses(ncf)
    for group in 1:dim
        size_g = basis.grsz[group]
        _fitz_ec_require(1 <= size_g <= basis.szz, "invalid basis group size")
        norm2 = 0.0
        for member in 1:size_g
            id = basis.grel[member, group]
            _fitz_ec_require(1 <= id <= ncf && !seen[id] &&
                basis.cfgr[id] == group, "invalid/duplicate active basis member")
            coefficient = basis.cffac[id]
            _fitz_ec_require(isfinite(coefficient) && abs(coefficient) > 1e-14,
                "nonfinite or zero active basis coefficient")
            norm2 += abs2(coefficient)
            reps[group] = min(reps[group], id)
            seen[id] = true
        end
        _fitz_ec_require(abs(norm2 - 1) <= 2e-12, "basis group is not normalized")
    end
    for id in eachindex(confs)
        _fitz_ec_require(seen[id] ? 1 <= basis.cfgr[id] <= dim : basis.cfgr[id] == -1,
            "active configuration coverage is incomplete")
    end
    structure = _fitz_ec_streamhash() do io, drain
        write(io, Int64(dim), Int64(ncf), Int64(basis.cfs.no))
        for id in eachindex(confs)
            group = basis.cfgr[id]
            canonical = group > 0 ? confs[reps[group]] : Int64(-1)
            write(io, Int64(confs[id]), Int64(canonical))
            drain()
        end
    end
    sort!(reps)
    return (representatives=reps, structure_sha256=structure)
end

function _fitz_ec_identity(workspace, sector, point; nstates, eig_tol, ncv)
    _fitz_ec_require(workspace.nf == 6 && workspace.ne == workspace.nm &&
        workspace.no == 6 * workspace.nm && 3 <= workspace.nm <= 10 &&
        workspace.sector_mode == :highest && sector.basis.cfs.no == workspace.no,
        "unsupported physical model/filling/sector mode")
    _fitz_ec_require((sector.q1, sector.q2, sector.parity) in
        ((0, 0, 0), (1, 0, 1), (2, 0, 0), (1, 1, 0)) && sector.ry in (-1, 1) &&
        sector.z1 == sector.z2 == sector.x == 0, "not an ordinary Fitzpatrick sector")
    _fitz_ec_require(nstates isa Integer && !(nstates isa Bool) && nstates >= 2 &&
        ncv isa Integer && !(ncv isa Bool) && ncv >= 0 &&
        eig_tol isa Real && isfinite(eig_tol) && eig_tol > 0 &&
        isfinite(point.u1) && isfinite(point.h1), "invalid count/tolerance/coupling")
    count = min(Int(nstates), Int(sector.basis.dim) - 2)
    _fitz_ec_require(count >= 2, "sector is too small")
    effective_ncv = fitz_effective_ncv(Int(ncv), count, Int(sector.basis.dim))
    project = Base.active_project()
    _fitz_ec_require(project !== nothing && isfile(project), "active Project.toml missing")
    manifest = joinpath(dirname(project), "Manifest.toml")
    _fitz_ec_require(isfile(manifest), "active Manifest.toml missing")
    basis_info = _fitz_ec_basis(sector.basis)
    # Recompute source hashes per request; no include-time stale provenance.
    # Conservatively hash the entire generator: diagonalize_sector currently
    # lives there and defines the residual/label postprocessing contract.
    sources = Dict(name => _fitz_ec_filehash(joinpath(@__DIR__, name)) for name in (
        "o5_vector_scan.jl", "o5_fitzpatrick_hotstart.jl", "o5_fitzpatrick_eigencache.jl",
        "o5_fitzpatrick_generator.jl",
    ))
    identity = Dict{String,Any}(
        "schema" => FITZ_EIGENCACHE_SCHEMA,
        "kind" => "complete-o5-fitzpatrick-eigensystem",
        "model" => FITZ_EIGENCACHE_MODEL,
        "hamiltonian" => "density - u1*gradient + h1*field; nu=1; C2(vector)=2",
        "nm" => Int(workspace.nm), "nf" => 6, "no" => Int(workspace.no),
        "ne" => Int(workspace.ne), "sector_mode" => string(workspace.sector_mode),
        "lz2" => 0,
        "sector" => Dict(string(k) => Int(getproperty(sector, k)) for k in
            (:q1, :q2, :parity, :ry, :z1, :z2, :x)),
        "basis_dimension" => Int(sector.basis.dim),
        "configuration_count" => Int(sector.basis.cfs.ncf),
        "basis_structure_sha256" => basis_info.structure_sha256,
        "julia_version" => string(VERSION),
        "fuzzified_version" => string(Base.pkgversion(FuzzifiED)),
        "fuzzified_element_type" => string(FuzzifiED.ElementType),
        "machine" => Sys.MACHINE, "kernel" => string(Sys.KERNEL),
        "endian_bom" => Int(ENDIAN_BOM),
        "project_sha256" => _fitz_ec_filehash(project),
        "manifest_sha256" => _fitz_ec_filehash(manifest),
        "sources" => sources,
        "terms" => Dict(string(k) => _fitz_ec_termhash(getproperty(workspace, k))
            for k in (:density_terms, :gradient_terms, :field_terms)),
        "u1_bits" => _fitz_ec_bits(point.u1), "h1_bits" => _fitz_ec_bits(point.h1),
        "requested_nstates" => Int(nstates), "state_count" => count,
        "eig_tol_bits" => _fitz_ec_bits(eig_tol),
        "requested_ncv" => Int(ncv), "effective_ncv" => effective_ncv,
        "h_residual_limit" => max(100 * Float64(eig_tol), 1e-9),
    )
    return identity, basis_info
end

"""Create a fresh, persistent cache root; keep its returned path for resumption."""
function create_fitz_eigencache_root(parent)
    mkpath(parent)
    return mktempdir(parent; prefix="fitz-eigensystems-", cleanup=false)
end

"""Identity-specific filename; this read-only operation does not create the root."""
function fitz_eigencache_path(cache_dir, workspace, sector, point; nstates, eig_tol, ncv)
    identity, _ = _fitz_ec_identity(workspace, sector, point; nstates, eig_tol, ncv)
    return joinpath(abspath(cache_dir),
        "nm$(workspace.nm)_$(fitz_sector_tag(sector))_$(_fitz_ec_digest(identity)).fitzec")
end

function _fitz_ec_label(row)
    keys = (:energy, :ell, :l2, :c2, :h_residual, :l2_residual, :c2_residual)
    _fitz_ec_require(all(k -> hasproperty(row, k), keys), "missing eigenstate labels/residuals")
    _fitz_ec_require(row.ell isa Integer, "ell must be an integer")
    for key in keys
        key == :ell && continue
        value = getproperty(row, key)
        _fitz_ec_require(value isa Real && isfinite(value), "invalid $key")
    end
    _fitz_ec_require(row.h_residual >= 0 && row.l2_residual >= 0 && row.c2_residual >= 0,
        "negative residual")
    _fitz_ec_require(row.ell == spin_from_l2(row.l2), "ell and L2 are inconsistent")
    return (energy=Float64(row.energy), ell=Int64(row.ell), l2=Float64(row.l2),
        c2=Float64(row.c2), h_residual=Float64(row.h_residual),
        l2_residual=Float64(row.l2_residual), c2_residual=Float64(row.c2_residual))
end

function _fitz_ec_check_levels(levels, diagnostics, identity)
    count, dim = identity["state_count"], identity["basis_dimension"]
    _fitz_ec_require(length(levels) == count, "incomplete eigenstate count")
    max_residual = 0.0
    for (index, row) in enumerate(levels)
        label = _fitz_ec_label(row)
        _fitz_ec_require(hasproperty(row, :state) && row.state isa AbstractVector &&
            length(row.state) == dim && all(isfinite, row.state), "invalid eigenvector")
        _fitz_ec_require(abs(norm(row.state) - 1) <= 1e-7, "eigenvector is not normalized")
        # Check independence without assembling another dim x count matrix.
        for previous in 1:(index-1)
            _fitz_ec_require(abs(dot(levels[previous].state, row.state)) <= 1e-6,
                "eigenstates are not orthogonal")
        end
        max_residual = max(max_residual, label.h_residual)
    end
    _fitz_ec_require(max_residual <= identity["h_residual_limit"], "Hamiltonian residual rejected")
    for key in (:basis_dimension, :state_count, :max_h_residual)
        _fitz_ec_require(hasproperty(diagnostics, key), "missing diagnostic $key")
    end
    _fitz_ec_require(diagnostics.basis_dimension == dim && diagnostics.state_count == count &&
        diagnostics.max_h_residual == max_residual, "diagnostics do not match states")
    return nothing
end

function _fitz_ec_diagnostics(diagnostics)
    _fitz_ec_require(diagnostics isa NamedTuple, "diagnostics must be a NamedTuple")
    result = Dict{String,Any}()
    for (key, value) in pairs(diagnostics)
        _fitz_ec_require(value isa Union{Bool,Integer,AbstractFloat,AbstractString} &&
            (!(value isa AbstractFloat) || isfinite(value)),
            "diagnostic $key must be a finite primitive scalar")
        result[string(key)] = value
    end
    return result
end

_fitz_ec_namedtuple(d) = (; (Symbol(k) => v for (k, v) in d)...)

function _fitz_ec_basis_records(io, basis, info; loading=false)
    for id in info.representatives
        group = basis.cfgr[id]
        members = sort!(collect(@view basis.grel[1:basis.grsz[group], group]))
        if loading
            _fitz_ec_require(read(io, Int64) == basis.cfs.conf[id] &&
                read(io, Int64) == length(members), "canonical group coverage mismatch")
            _fitz_ec_require(isapprox(read(io, Float64), abs(basis.cffac[id]);
                atol=2e-12, rtol=2e-12), "representative normalization mismatch")
        else
            write(io, Int64(basis.cfs.conf[id]), Int64(length(members)), abs(basis.cffac[id]))
        end
        for member in members
            ratio = basis.cffac[member] / basis.cffac[id]
            if loading
                _fitz_ec_require(read(io, Int64) == basis.cfs.conf[member] &&
                    isapprox(read(io, ComplexF64), ratio; atol=2e-12, rtol=2e-12),
                    "active orbit/configuration coefficient mismatch")
            else
                write(io, Int64(basis.cfs.conf[member]), ComplexF64(ratio))
            end
        end
    end
end

function _fitz_ec_write_state(io, row, basis, reps, ::Type{T}) where T
    label = _fitz_ec_label(row)
    write(io, label.ell)
    for key in (:energy, :l2, :c2, :h_residual, :l2_residual, :c2_residual)
        write(io, getproperty(label, key))
    end
    buffer = Vector{T}(undef, min(length(reps), FITZ_EIGENCACHE_CHUNK))
    for first in 1:length(buffer):length(reps)
        last = min(first + length(buffer) - 1, length(reps))
        for (j, r) in enumerate(first:last)
            id = reps[r]
            amp = row.state[basis.cfgr[id]] * basis.cffac[id]
            buffer[j] = T == Float64 ? real(amp) : amp
        end
        write(io, @view buffer[1:(last-first+1)])
    end
end

function _fitz_ec_read_state(io, basis, reps, ::Type{T}, ::Type{R}) where {T,R}
    ell = read(io, Int64)
    values = ntuple(_ -> read(io, Float64), 6)
    label = (ell=ell, energy=values[1], l2=values[2], c2=values[3],
        h_residual=values[4], l2_residual=values[5], c2_residual=values[6])
    state = Vector{R}(undef, length(reps))
    buffer = Vector{T}(undef, min(length(reps), FITZ_EIGENCACHE_CHUNK))
    for first in 1:length(buffer):length(reps)
        last = min(first + length(buffer) - 1, length(reps))
        read!(io, @view buffer[1:(last-first+1)])
        for (j, r) in enumerate(first:last)
            id = reps[r]
            value = buffer[j] / basis.cffac[id]
            state[basis.cfgr[id]] = R == Float64 ? real(value) : value
        end
    end
    return merge(_fitz_ec_label(label), (state=state,))
end

"""
    write_fitz_eigencache(path, workspace, sector, point, levels, diagnostics;
                         nstates, eig_tol, ncv)

Publish all min(nstates, dim-2) states, never a seed or a partial solve. Call
only with residual-checked output of the fixed physical Hamiltonian. Labels and
vectors are kept paired in caller order (no independent energy sorting).

The directory is the writer-lock scope. Use create_fitz_eigencache_root for a
new run and reuse that path on resume. mkdir acquires one non-stealable writer
lock. Same-directory temporary files are atomically hard-linked into create-only
names, data first, SHA256/size/identity marker last. Existing names, including
incomplete entries, are never replaced. A crash may leave an incomplete entry
or lock: preserve it and use a new root after investigation. No previous-seed
fallback. SHA256 detects corruption; it is not authentication against someone
who can rewrite both the data and marker. Publication requires hard-link support.
"""
function write_fitz_eigencache(path, workspace, sector, point, levels, diagnostics;
                             nstates, eig_tol, ncv)
    started = time_ns()
    identity, info = _fitz_ec_identity(workspace, sector, point; nstates, eig_tol, ncv)
    _fitz_ec_check_levels(levels, diagnostics, identity)
    diag = _fitz_ec_diagnostics(diagnostics)
    basis, reps = sector.basis, info.representatives
    real_storage = all(row -> eltype(row.state) <: Real, levels) &&
        all(id -> iszero(imag(basis.cffac[id])), reps)
    T = real_storage ? Float64 : ComplexF64
    header = _fitz_ec_text(Dict("identity" => identity, "diagnostics" => diag,
        "amplitude_type" => string(T)))
    _fitz_ec_require(ncodeunits(header) <= FITZ_EIGENCACHE_HEADER_LIMIT, "header too large")
    directory = dirname(abspath(path))
    mkpath(directory)
    lock = joinpath(directory, ".fitz-eigencache-writer.lock")
    # mkdir is atomic. Never delete a lock we did not acquire.
    mkdir(lock)
    temporary = String[]
    try
        marker = _fitz_ec_marker(path)
        _fitz_ec_require(!_fitz_ec_exists(path) && !_fitz_ec_exists(marker),
            "entry already exists; publication is create-only")
        data_tmp, data_io = mktemp(directory; cleanup=false)
        push!(temporary, data_tmp)
        try
            write(data_io, FITZ_EIGENCACHE_MAGIC, UInt64(ncodeunits(header)), header)
            _fitz_ec_basis_records(data_io, basis, info)
            for row in levels
                _fitz_ec_write_state(data_io, row, basis, reps, T)
            end
            flush(data_io)
        finally
            close(data_io)
        end
        digest, bytes = _fitz_ec_filehash(data_tmp), filesize(data_tmp)
        marker_tmp, marker_io = mktemp(directory; cleanup=false)
        push!(temporary, marker_tmp)
        try
            println(marker_io, digest, ' ', bytes, ' ', _fitz_ec_digest(identity))
            flush(marker_io)
        finally
            close(marker_io)
        end
        # Unlike a POSIX rename/mv, link fails if the target already exists.
        Base.Filesystem.hardlink(data_tmp, path)
        Base.Filesystem.hardlink(marker_tmp, marker)
        return (path=abspath(path), bytes=bytes, sha256=digest,
            seconds=(time_ns()-started)/1e9)
    finally
        for temp in temporary
            isfile(temp) && rm(temp)
        end
        rm(lock)  # empty, owned directory only; no recursive removal
    end
end

"""
    load_fitz_eigencache(path, workspace, sector, point; nstates, eig_tol, ncv)

Return nothing only when BOTH data and completion marker are absent. Any
partial, corrupt, incompatible or malformed entry throws. Validate SHA256 on
the same open descriptor before parsing primitive records, and again after
reading to reject concurrent in-place tampering. No native objects are loaded.
Reconstruct every column in the rebuilt Basis using physical amplitudes.

The returned (levels, diagnostics) is ready for generator use. Original solver
diagnostics remain in the file; hit timings describe this read, with solver and
seed timings reset to zero. Hamiltonian residuals are the saved checked values;
loading does not construct H or rerun the eigensolver.
"""
function load_fitz_eigencache(path, workspace, sector, point; nstates, eig_tol, ncv)
    started = time_ns()
    marker = _fitz_ec_marker(path)
    !_fitz_ec_exists(path) && !_fitz_ec_exists(marker) && return nothing
    _fitz_ec_require(isfile(path) && !islink(path) && isfile(marker) && !islink(marker),
        "missing data/completion marker or invalid entry type: $path")
    identity, info = _fitz_ec_identity(workspace, sector, point; nstates, eig_tol, ncv)
    _fitz_ec_require(filesize(marker) <= 256, "invalid completion marker size")
    marker_text = read(marker, String)
    parts = split(strip(marker_text))
    _fitz_ec_require(length(parts) == 3 && occursin(r"^[0-9a-f]{64}$", parts[1]) &&
        occursin(r"^[0-9]+$", parts[2]) && parts[3] == _fitz_ec_digest(identity),
        "invalid or mismatched completion marker")
    bytes = tryparse(Int64, parts[2])
    _fitz_ec_require(bytes !== nothing && bytes > 0 && filesize(path) == bytes,
        "data size does not match completion marker")
    levels, diagnostics = open(path, "r") do io
        _fitz_ec_require(bytes2hex(sha256(io)) == parts[1], "data SHA256 mismatch")
        seekstart(io)
        _fitz_ec_require(String(read(io, ncodeunits(FITZ_EIGENCACHE_MAGIC))) ==
            FITZ_EIGENCACHE_MAGIC, "invalid data magic")
        length_header = read(io, UInt64)
        _fitz_ec_require(0 < length_header <= FITZ_EIGENCACHE_HEADER_LIMIT &&
            length_header <= bytes, "invalid header length")
        header = TOML.parse(String(read(io, Int(length_header))))
        _fitz_ec_require(Set(keys(header)) == Set(("identity", "diagnostics", "amplitude_type")) &&
            isequal(header["identity"], identity), "identity/provenance mismatch")
        _fitz_ec_require(header["amplitude_type"] in ("Float64", "ComplexF64"),
            "invalid amplitude type")
        diag = _fitz_ec_namedtuple(header["diagnostics"])
        _fitz_ec_diagnostics(diag)
        basis, reps = sector.basis, info.representatives
        _fitz_ec_basis_records(io, basis, info; loading=true)
        T = header["amplitude_type"] == "Float64" ? Float64 : ComplexF64
        R = T == Float64 && all(id -> iszero(imag(basis.cffac[id])), reps) ?
            Float64 : ComplexF64
        rows = NamedTuple[]
        for _ in 1:identity["state_count"]
            push!(rows, _fitz_ec_read_state(io, basis, reps, T, R))
        end
        _fitz_ec_require(eof(io), "trailing or miscounted state data")
        _fitz_ec_check_levels(rows, diag, identity)
        seekstart(io)
        _fitz_ec_require(bytes2hex(sha256(io)) == parts[1] && read(marker, String) == marker_text,
            "entry changed while being read")
        return rows, diag
    end
    elapsed = (time_ns()-started)/1e9
    diagnostics = merge(diagnostics, (
        eigencache_hit=true, eigencache_read_bytes=bytes, eigencache_read_seconds=elapsed,
        warm_started=false, operator_seconds=0.0, eigensolve_seconds=0.0, label_seconds=0.0,
        seed_read_seconds=0.0, seed_write_seconds=0.0, seed_read_bytes=0, seed_write_bytes=0,
        total_seconds=elapsed,
    ))
    return levels, diagnostics
end
