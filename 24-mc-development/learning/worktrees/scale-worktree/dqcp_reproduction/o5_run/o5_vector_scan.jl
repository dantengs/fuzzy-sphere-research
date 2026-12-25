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
using Random
using Serialization
using SHA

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

# Bump this string whenever the Hamiltonian, sector construction, or basis
# convention changes in a way that invalidates persisted results or vectors.
const O5_ED_MODEL_SCHEMA = "o5-vector-ed-v2"
const O5_ED_CHECKPOINT_SCHEMA = 1
const O5_ED_SOURCE_SHA256 = bytes2hex(sha256(read(@__FILE__)))

near(x, y; atol=2e-4) = abs(real(x) - y) < atol

function parse_cli(args)
    opts = Dict{String,String}(
        "mode" => "scan",
        "nm" => "4",
        "states" => "12",
        "sector-mode" => "highest",
        "selection-cost" => "full",
        "boundary-policy" => "allow",
        "eig-tol" => "1e-8",
        "ncv" => "0",
        "num-th" => "0",
        "u-values" => "0.237,0.247,0.257",
        "h-values" => "-0.126,-0.116,-0.106",
        "outdir" => joinpath(@__DIR__, "results"),
        "checkpoint-dir" => "",
        "resume" => "false",
        "save-seed" => "none",
        "seed-noise" => "1e-6",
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
    selection_cost = Symbol(lowercase(strip(opts["selection-cost"])))
    selection_cost in (:full, :core, :protected) ||
        error("--selection-cost must be full, core, or protected")
    boundary_policy = Symbol(lowercase(strip(opts["boundary-policy"])))
    boundary_policy in (:allow, :warn, :error) ||
        error("--boundary-policy must be allow, warn, or error")
    parse_values(text) = parse.(Float64, split(text, ','))
    function parse_bool(name)
        value = lowercase(strip(opts[name]))
        value in ("true", "1", "yes") && return true
        value in ("false", "0", "no") && return false
        error("--$name must be true or false")
    end
    u_values = parse_values(opts["u-values"])
    h_values = parse_values(opts["h-values"])
    num_th = parse(Int, opts["num-th"])
    num_th == 0 && (num_th = FuzzifiED.NumThreads)
    checkpoint_text = strip(opts["checkpoint-dir"])
    checkpoint_dir = isempty(checkpoint_text) ? nothing : abspath(checkpoint_text)
    resume = parse_bool("resume")
    save_seed = Symbol(lowercase(strip(opts["save-seed"])))
    save_seed in (:none, :ground) || error("--save-seed must be none or ground")
    seed_noise = parse(Float64, opts["seed-noise"])
    seed_noise >= 0 || error("--seed-noise must be non-negative")
    resume && checkpoint_dir === nothing && error("--resume=true needs --checkpoint-dir=PATH")
    save_seed != :none && checkpoint_dir === nothing &&
        error("--save-seed=$(save_seed) needs --checkpoint-dir=PATH")
    mode == :point && (length(u_values) == 1 && length(h_values) == 1 ||
        error("point mode needs one U and one h"))
    return (
        mode = mode,
        sector_mode = sector_mode,
        selection_cost = selection_cost,
        boundary_policy = boundary_policy,
        nm = parse(Int, opts["nm"]),
        nstates = parse(Int, opts["states"]),
        eig_tol = parse(Float64, opts["eig-tol"]),
        ncv = parse(Int, opts["ncv"]),
        num_th = num_th,
        u_values = u_values,
        h_values = h_values,
        outdir = abspath(opts["outdir"]),
        checkpoint_dir = checkpoint_dir,
        resume = resume,
        save_seed = save_seed,
        seed_noise = seed_noise,
    )
end

sector_descriptor(sector) = (
    parity=sector.parity, ry=sector.ry, q1=sector.q1, q2=sector.q2,
    z1=sector.z1, z2=sector.z2, x=sector.x,
)

signed_tag(value) = value < 0 ? "m$(abs(value))" : "p$(value)"

function sector_file_tag(sector)
    values = (sector.q1, sector.q2, sector.parity, sector.ry,
              sector.z1, sector.z2, sector.x)
    names = ("q1", "q2", "p", "ry", "z1", "z2", "x")
    return join((name * signed_tag(value) for (name, value) in zip(names, values)), '_')
end

float_bits_tag(value) = string(reinterpret(UInt64, Float64(value)); base=16, pad=16)

function checkpoint_path(checkpoint_dir, workspace, sector, point)
    filename = @sprintf(
        "nm%d_%s_u%s_h%s.jls", workspace.nm, sector_file_tag(sector),
        float_bits_tag(point.u1), float_bits_tag(point.h1),
    )
    return joinpath(checkpoint_dir, "completed", filename)
end

function seed_path(checkpoint_dir, workspace, sector)
    filename = @sprintf("nm%d_%s_ground.jls", workspace.nm, sector_file_tag(sector))
    return joinpath(checkpoint_dir, "seeds", filename)
end

function run_signature(workspace; nstates, eig_tol, ncv)
    project_path = Base.active_project()
    manifest_path = project_path === nothing ? nothing :
        joinpath(dirname(project_path), "Manifest.toml")
    manifest_sha256 = manifest_path !== nothing && isfile(manifest_path) ?
        bytes2hex(sha256(read(manifest_path))) : "missing"
    return (
        model_schema=O5_ED_MODEL_SCHEMA,
        checkpoint_schema=O5_ED_CHECKPOINT_SCHEMA,
        source_sha256=O5_ED_SOURCE_SHA256,
        manifest_sha256=manifest_sha256,
        julia_version=string(VERSION),
        fuzzified_version=string(Base.pkgversion(FuzzifiED)),
        nm=workspace.nm,
        nf=workspace.nf,
        no=workspace.no,
        ne=workspace.ne,
        sector_mode=workspace.sector_mode,
        nstates=nstates,
        eig_tol=Float64(eig_tol),
        ncv=ncv,
    )
end

function basis_metadata_fingerprint(workspace, sector, dim)
    description = join((
        O5_ED_MODEL_SCHEMA,
        O5_ED_SOURCE_SHA256,
        string(VERSION),
        string(Base.pkgversion(FuzzifiED)),
        string(workspace.nm), string(workspace.nf), string(workspace.no),
        string(workspace.ne), string(workspace.sector_mode),
        string(sector.parity), string(sector.ry), string(sector.q1),
        string(sector.q2), string(sector.z1), string(sector.z2),
        string(sector.x), string(dim),
    ), '|')
    return bytes2hex(sha256(codeunits(description)))
end

function sample_indices(length_of_array; sample_count=1024)
    length_of_array <= sample_count && return collect(1:length_of_array)
    # length_of_array > sample_count guarantees this integer grid is strictly
    # increasing, avoiding an allocation-heavy unique/Dict pass.
    return [1 + div((index - 1) * (length_of_array - 1), sample_count - 1)
            for index in 1:sample_count]
end

"""Stable, bounded-cost hash of the actual FuzzifiED basis representation."""
function basis_sample_fingerprint(basis)
    io = IOBuffer()
    for (owner, fields) in (
        (basis.cfs, (:conf, :lid, :rid)),
        (basis, (:cfgr, :grel, :grsz)),
    )
        for field in fields
            values = getproperty(owner, field)
            serialize(io, (field=field, size=size(values), eltype=string(eltype(values))))
            for index in sample_indices(length(values))
                serialize(io, values[index])
            end
        end
    end
    # Basis() leaves cffac entries with cfgr == -1 uninitialized.  Those
    # configurations are absent from this symmetry sector and the bytes can
    # legitimately differ between processes.  Hash only coefficients that
    # actually define basis coordinates, sampled by group and member.
    serialize(io, (field=:active_cffac, dim=basis.dim, szz=basis.szz))
    for group in sample_indices(basis.dim)
        serialize(io, (group=group, size=basis.grsz[group]))
        for member in 1:basis.grsz[group]
            configuration_index = basis.grel[member, group]
            serialize(io, (
                configuration_index=configuration_index,
                coefficient=basis.cffac[configuration_index],
            ))
        end
    end
    return bytes2hex(sha256(take!(io)))
end

"""Serialize to a temporary file in the destination directory, then rename."""
function preserve_previous(path)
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

function atomic_serialize(path, payload)
    directory = dirname(path)
    mkpath(directory)
    temporary = tempname(directory)
    try
        open(temporary, "w") do io
            serialize(io, payload)
            flush(io)
        end
        backup = preserve_previous(path)
        if Sys.iswindows() && isfile(path)
            # Julia's force=true removes the destination before renaming on
            # Windows.  Keep a recoverable previous generation across that
            # short replacement window.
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

function read_serialized(path, kind)
    candidates = (path, path * ".previous")
    failures = String[]
    for candidate in candidates
        isfile(candidate) || continue
        try
            return open(deserialize, candidate)
        catch err
            push!(failures, "$candidate: $(sprint(showerror, err))")
        end
    end
    details = join(failures, "; ")
    error("Could not read $kind $path: $details")
end

function write_sector_checkpoint(path, signature, workspace, sector, point,
                                 raw_rows, basis, configuration_count;
                                 sample_fingerprint=basis_sample_fingerprint(basis))
    dim = basis.dim
    payload = (
        kind=:o5_sector_point,
        schema=O5_ED_CHECKPOINT_SCHEMA,
        signature=signature,
        sector=sector_descriptor(sector),
        point=(u1=Float64(point.u1), h1=Float64(point.h1)),
        basis_dimension=dim,
        basis_metadata_fingerprint=basis_metadata_fingerprint(workspace, sector, dim),
        basis_sample_fingerprint=sample_fingerprint,
        configuration_count=configuration_count,
        rows=copy(raw_rows),
    )
    atomic_serialize(path, payload)
    return payload
end

function load_sector_checkpoint(path, signature, workspace, sector, point)
    (isfile(path) || isfile(path * ".previous")) || return nothing
    payload = read_serialized(path, "checkpoint")
    getproperty(payload, :kind) == :o5_sector_point ||
        error("Unexpected checkpoint kind in $path")
    getproperty(payload, :schema) == O5_ED_CHECKPOINT_SCHEMA ||
        error("Checkpoint schema mismatch in $path")
    getproperty(payload, :signature) == signature ||
        error("Checkpoint run signature mismatch in $path; use a separate --checkpoint-dir")
    getproperty(payload, :sector) == sector_descriptor(sector) ||
        error("Checkpoint sector mismatch in $path")
    expected_point = (u1=Float64(point.u1), h1=Float64(point.h1))
    getproperty(payload, :point) == expected_point ||
        error("Checkpoint coupling-point mismatch in $path")
    dim = getproperty(payload, :basis_dimension)
    metadata_fingerprint = basis_metadata_fingerprint(workspace, sector, dim)
    getproperty(payload, :basis_metadata_fingerprint) == metadata_fingerprint ||
        error("Checkpoint basis metadata fingerprint mismatch in $path")
    rows = getproperty(payload, :rows)
    all(row -> row.basis_dimension == dim, rows) ||
        error("Checkpoint row dimension mismatch in $path")
    return payload
end

function write_ground_seed(path, workspace, sector, point, basis, state;
                           sample_fingerprint=basis_sample_fingerprint(basis))
    # FuzzifiED exposes exactly one ARPACK initvec, not a block of low states
    # and not the internal Krylov subspace.  This seed is therefore valid only
    # for the identical N_orb and basis ordering certified below; it is never
    # padded or otherwise reused across system sizes.
    dim = length(state)
    payload = (
        kind=:o5_ground_seed,
        schema=O5_ED_CHECKPOINT_SCHEMA,
        basis_dimension=dim,
        basis_metadata_fingerprint=basis_metadata_fingerprint(workspace, sector, dim),
        basis_sample_fingerprint=sample_fingerprint,
        sector=sector_descriptor(sector),
        source_point=(u1=Float64(point.u1), h1=Float64(point.h1)),
        state=Vector{Float64}(state),
    )
    atomic_serialize(path, payload)
    return filesize(path)
end

function load_ground_seed(path, workspace, sector, basis)
    dim = basis.dim
    (isfile(path) || isfile(path * ".previous")) || return nothing
    payload = try
        read_serialized(path, "ground-state seed")
    catch err
        @warn "Ignoring unreadable ground-state seed" path exception=(err, catch_backtrace())
        return nothing
    end
    required = (
        :kind, :schema, :basis_dimension, :basis_metadata_fingerprint,
        :basis_sample_fingerprint, :sector, :source_point, :state,
    )
    missing = [name for name in required if !hasproperty(payload, name)]
    if !isempty(missing)
        @warn "Ignoring ground-state seed with missing fields" path missing
        return nothing
    end
    valid = try
        getproperty(payload, :kind) == :o5_ground_seed &&
        getproperty(payload, :schema) == O5_ED_CHECKPOINT_SCHEMA &&
        getproperty(payload, :sector) == sector_descriptor(sector) &&
        getproperty(payload, :basis_dimension) == dim &&
        getproperty(payload, :basis_metadata_fingerprint) ==
            basis_metadata_fingerprint(workspace, sector, dim) &&
        getproperty(payload, :basis_sample_fingerprint) == basis_sample_fingerprint(basis)
    catch err
        @warn "Ignoring malformed ground-state seed" path exception=(err, catch_backtrace())
        false
    end
    if !valid
        @warn "Ignoring incompatible ground-state seed" path
        return nothing
    end
    state = try
        Vector{Float64}(getproperty(payload, :state))
    catch err
        @warn "Ignoring malformed ground-state seed vector" path exception=(err, catch_backtrace())
        return nothing
    end
    if length(state) != dim || any(value -> !isfinite(value), state)
        @warn "Ignoring invalid ground-state seed vector" path
        return nothing
    end
    state_norm = norm(state)
    if !(isfinite(state_norm) && state_norm > 0)
        @warn "Ignoring zero or non-finite ground-state seed vector" path
        return nothing
    end
    state ./= state_norm
    return state
end

function prepare_solver_seed!(state, workspace, sector, point, relative_noise)
    dim = length(state)
    dim == 0 && error("Cannot prepare an empty solver seed")
    any(value -> !isfinite(value), state) && error("initvec contains non-finite values")
    state_norm = norm(state)
    isfinite(state_norm) && state_norm > 0 || error("initvec has zero or non-finite norm")
    state ./= state_norm
    if relative_noise > 0
        material = join((
            basis_metadata_fingerprint(workspace, sector, dim),
            float_bits_tag(point.u1), float_bits_tag(point.h1),
        ), '|')
        digest = bytes2hex(sha256(codeunits(material)))
        random_seed = parse(UInt64, digest[1:16]; base=16)
        rng = Random.Xoshiro(random_seed)
        scale = relative_noise / sqrt(dim)
        for index in eachindex(state)
            state[index] += scale * randn(rng)
        end
        state ./= norm(state)
    end
    return state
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
Construct the six-flavour O(5) terms and symmetry description for a fixed
N_orb.

The default basis resolves Ne, Lz, the two SO(5) Cartan charges,
vector-flavour parity, and Ry(pi), then samples the highest weights required
for the target CFT multiplets.  ``sector_mode=:weyl`` is an independent
zero-weight B2-Weyl construction used as a numerical cross-check.

Set ``materialize_sectors=false`` for large calculations.  In that mode no
``Confs``, ``Basis``, L2 matrix, or C2 matrix is retained in the workspace;
``solve_points_streaming`` constructs and releases one charge block and one
sector at a time.  The materialized default is kept for the OPE and validation
scripts that need simultaneous access to several sectors.
"""
function build_workspace(nm; sector_mode=:highest, materialize_sectors=true,
                         num_th=FuzzifiED.NumThreads)
    nm >= 3 || error("N_orb must be at least 3")
    nf = 6                         # five O(5)-vector + one singlet flavour
    no = nm * nf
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

    sector_blocks = NamedTuple[]
    if sector_mode == :highest
        # B2 highest weights needed for the target O(5) multiplets.  Only Ry is
        # imposed off-diagonally, so this route does not assume an O(4)-specific
        # Weyl-sector table.  The tuples are (q1,q2,vector parity).
        highest_weights = (
            (0, 0, 0),  # singlets and stress tensor
            (1, 0, 1),  # vector phi and descendants
            (1, 1, 0),  # antisymmetric tensor/current
            (2, 0, 0),  # symmetric traceless rank two
            (4, 0, 0),  # symmetric traceless rank four
        )
        for (q1, q2, parity) in highest_weights
            block_sectors = [
                (
                    parity=parity, ry=ry, q1=q1, q2=q2,
                    z1=0, z2=0, x=0,
                ) for ry in (1, -1)
            ]
            push!(sector_blocks, (
                key=(q1, q2, parity), q1=q1, q2=q2, parity=parity,
                sectors=block_sectors,
            ))
        end
    else
        weyl_sectors = (
            (1, 1, 1),
            (1, 1, -1),
            (-1, -1, 1),
            (-1, -1, -1),
            (1, -1, 0),
        )
        for parity in (0, 1)
            block_sectors = [
                (
                    parity=parity, ry=ry, q1=0, q2=0,
                    z1=z1, z2=z2, x=x,
                )
                for ry in (1, -1) for (z1, z2, x) in weyl_sectors
            ]
            push!(sector_blocks, (
                key=(0, 0, parity), q1=0, q2=0, parity=parity,
                sectors=block_sectors,
            ))
        end
    end

    workspace = (
        nm=nm, nf=nf, no=no, ne=ne, sector_mode=sector_mode,
        qnd=qnd, qnf=qnf, sector_blocks=sector_blocks,
        l2_terms=l2_terms, c2_terms=c2_terms,
        density_terms=density_terms,
        gradient_terms=gradient_terms,
        field_terms=field_terms,
    )
    materialize_sectors || return merge(workspace, (cfs=Dict(), sectors=NamedTuple[]))

    cfs = Dict()
    sectors = NamedTuple[]
    for block in sector_blocks
        cfs[block.key] = Confs(
            no, [ne, 0, block.q1, block.q2, block.parity], qnd;
            num_th=num_th, disp_std=false,
        )
        for sector in block.sectors
            basis = make_basis(workspace, cfs[block.key], sector; num_th=num_th)
            basis.dim == 0 && continue
            l2mat = OpMat(
                Operator(basis, l2_terms); num_th=num_th, disp_std=false
            )
            c2mat = OpMat(
                Operator(basis, c2_terms); num_th=num_th, disp_std=false
            )
            push!(sectors, merge(sector, (
                basis=basis, l2mat=l2mat, c2mat=c2mat,
            )))
        end
    end
    return merge(workspace, (cfs=cfs, sectors=sectors))
end

function make_basis(workspace, cfs, sector; num_th=FuzzifiED.NumThreads)
    if workspace.sector_mode == :highest
        return Basis(
            cfs, [sector.ry], [workspace.qnf[1]];
            num_th=num_th, disp_std=false,
        )
    end
    return Basis(
        cfs, [sector.ry, sector.z1, sector.z2, sector.x], workspace.qnf;
        num_th=num_th, disp_std=false,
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

function relative_spectral_cost(energies, targets)
    ratios = energies ./ targets
    alpha = sum(ratios) / sum(abs2, ratios)
    residuals = alpha .* ratios .- 1.0
    cost = sqrt(sum(abs2, residuals) / length(residuals))
    return alpha, cost, ratios, residuals
end

function selection_score(data, mode)
    mode == :full && return data.full_valid ? data.cost_full : data.cost_core
    mode == :core && return data.cost_core
    mode == :protected && return data.protected_valid ? data.cost_protected : Inf
    error("unknown selection cost: $mode")
end

function check_best_boundary(best_u, best_h, u_values, h_values, policy)
    on_u = best_u == minimum(u_values) || best_u == maximum(u_values)
    on_h = best_h == minimum(h_values) || best_h == maximum(h_values)
    (on_u || on_h) || return (on_u=false, on_h=false)
    message = "selected best point lies on scan boundary: " *
        "U1=$best_u (boundary=$on_u), h1=$best_h (boundary=$on_h)"
    policy == :warn && @warn message
    policy == :error && error(message)
    return (on_u=on_u, on_h=on_h)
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

    protected_core_energies = core_energies[1:2]
    protected_core_targets = Float64[
        TARGET_DIMENSIONS.stress,
        TARGET_DIMENSIONS.current,
    ]
    if any(isnothing, descendants)
        alpha_full, cost_full = alpha_core, NaN
        alpha_protected, _, protected_ratios, protected_residuals = relative_spectral_cost(
            protected_core_energies, protected_core_targets
        )
        cost_protected = NaN
        cost_protected_jt = NaN
        cost_protected_desc = NaN
        protected_energies = vcat(protected_core_energies, fill(NaN, 4))
        protected_ratios = vcat(protected_ratios, fill(NaN, 4))
        protected_residuals = vcat(protected_residuals, fill(NaN, 4))
        protected_gaps = fill(NaN, 4)
        full_valid = false
        protected_valid = false
    else
        descendant_energies = Float64[
            dphi.energy - phi.energy,
            ds.energy - singlet.energy,
            dt.energy - tensor2.energy,
            ddphi.energy - phi.energy,
        ]
        full_energies = vcat(core_energies, descendant_energies)
        full_targets = vcat(core_targets, [1.0, 1.0, 1.0, 2.0])
        alpha_full, cost_full = spectral_cost(full_energies, full_targets)
        protected_energies = vcat(protected_core_energies, descendant_energies)
        protected_targets = vcat(protected_core_targets, [1.0, 1.0, 1.0, 2.0])
        protected_fit = relative_spectral_cost(
            protected_energies, protected_targets
        )
        (alpha_protected, cost_protected, protected_ratios,
         protected_residuals) = protected_fit
        cost_protected_jt = sqrt(sum(abs2, protected_residuals[1:2]) / 2)
        cost_protected_desc = sqrt(sum(abs2, protected_residuals[3:6]) / 4)
        protected_gaps = alpha_protected .* descendant_energies
        full_valid = true
        protected_valid = true
    end

    alpha = full_valid ? alpha_full : alpha_core
    alpha_stress = TARGET_DIMENSIONS.stress / core_energies[1]
    alpha_current = TARGET_DIMENSIONS.current / core_energies[2]
    tensor4 = select_level(levels, 0, 14, 0)
    delta(row) = row === nothing ? NaN : alpha * (row.energy - e0)
    delta_protected(row) = row === nothing ?
        NaN : alpha_protected * (row.energy - e0)

    return (
        valid=true,
        reason=full_valid ? "full Appendix-B cost" : "core cost only",
        full_valid=full_valid,
        protected_valid=protected_valid,
        alpha=alpha,
        alpha_stress=alpha_stress,
        alpha_current=alpha_current,
        alpha_protected=alpha_protected,
        alpha_core=alpha_core,
        cost_core=cost_core,
        cost_full=cost_full,
        cost_protected=cost_protected,
        cost_protected_jt=cost_protected_jt,
        cost_protected_desc=cost_protected_desc,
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
        delta_phi_protected=delta_protected(phi),
        delta_s_protected=delta_protected(singlet),
        delta_t2_protected=delta_protected(tensor2),
        delta_j_protected=delta_protected(current),
        delta_stress_protected=delta_protected(stress),
        delta_t4_protected=delta_protected(tensor4),
        gap_dphi_protected=protected_gaps[1],
        gap_ds_protected=protected_gaps[2],
        gap_dt2_protected=protected_gaps[3],
        gap_ddphi_protected=protected_gaps[4],
        raw_gap_stress=protected_energies[1],
        raw_gap_current=protected_energies[2],
        raw_gap_dphi=protected_energies[3],
        raw_gap_ds=protected_energies[4],
        raw_gap_dt2=protected_energies[5],
        raw_gap_ddphi=protected_energies[6],
        relative_residual_stress=protected_residuals[1],
        relative_residual_current=protected_residuals[2],
        relative_residual_dphi=protected_residuals[3],
        relative_residual_ds=protected_residuals[4],
        relative_residual_dt2=protected_residuals[5],
        relative_residual_ddphi=protected_residuals[6],
    )
end

function effective_ncv(requested, count, dim)
    # FuzzifiED uses the nonsymmetric ARPACK interface, whose valid window is
    # nev + 2 <= ncv <= dim.  ncv == dim is legitimate once the wrapper's
    # separate eigvec-buffer overflow is fixed by safe_get_eigensystem below.
    value = requested == 0 ? min(max(2 * count, count + 10), dim) :
                             min(requested, dim)
    value >= count + 2 || error(
        "ncv must be at least two larger than the requested eigenstate count " *
        "($count); got $value"
    )
    return value
end

"""
Call FuzzifiED's native ARPACK routine with a correctly sized eigenvector
buffer.

FuzzifiED 1.3.0 allocates `dim * nst` entries in its Julia wrapper, while the
bundled Fortran `*neupd` path may write `dim * (nst + 1)` entries.  That
one-column overflow corrupts Julia GC metadata and can crash only at a later
allocation.  Keep the extra native scratch column alive and expose a zero-copy
view of the first `nst` physical eigenvectors.
"""
function safe_get_eigensystem(mat::OpMat{Float64}, nst::Integer;
                              tol::Real=1e-8, ncv::Integer=0,
                              initvec::AbstractVector{<:Real}=Float64[],
                              num_th::Integer=FuzzifiED.NumThreads,
                              disp_std::Bool=!FuzzifiED.SilentStd)
    dim = Int(mat.dimd)
    count = Int(nst)
    count >= 1 || error("eigenstate count must be at least one")
    count <= dim - 2 || error(
        "safe native ARPACK requires nstates <= dim-2; got nstates=$count dim=$dim"
    )
    eigen_ncv = effective_ncv(Int(ncv), count, dim)
    tolerance = Float64(tol)
    threads = Int64(num_th)
    display = Int64(disp_std ? 1 : 0)
    native_count = Int64(count)
    native_ncv = Int64(eigen_ncv)
    initial = Vector{Float64}(initvec)
    isempty(initial) || length(initial) == dim || error(
        "initvec length $(length(initial)) does not match matrix dimension $dim"
    )
    eigval = Vector{Float64}(undef, count + 1)
    # The final column is native scratch space; see the docstring above.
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

function safe_get_eigensystem(mat::OpMat{ComplexF64}, nst::Integer;
                              tol::Real=1e-8, ncv::Integer=0,
                              initvec::AbstractVector{<:Number}=ComplexF64[],
                              num_th::Integer=FuzzifiED.NumThreads,
                              disp_std::Bool=!FuzzifiED.SilentStd)
    dim = Int(mat.dimd)
    count = Int(nst)
    count >= 1 || error("eigenstate count must be at least one")
    count <= dim - 2 || error(
        "safe native ARPACK requires nstates <= dim-2; got nstates=$count dim=$dim"
    )
    eigen_ncv = effective_ncv(Int(ncv), count, dim)
    tolerance = Float64(tol)
    threads = Int64(num_th)
    display = Int64(disp_std ? 1 : 0)
    native_count = Int64(count)
    native_ncv = Int64(eigen_ncv)
    initial = Vector{ComplexF64}(initvec)
    isempty(initial) || length(initial) == dim || error(
        "initvec length $(length(initial)) does not match matrix dimension $dim"
    )
    eigval = Vector{ComplexF64}(undef, count + 1)
    eigvec_buffer = Matrix{ComplexF64}(undef, dim, count + 1)
    colptr, rowid, elval = mat.colptr, mat.rowid, mat.elval
    GC.@preserve colptr rowid elval initial eigval eigvec_buffer begin
        if isempty(initial)
            @ccall FuzzifiED.Libpath.__diag_MOD_diagonalisation(
                mat.dimd::Ref{Int64}, mat.sym_q::Ref{Int64}, mat.nel::Ref{Int64},
                colptr::Ref{Int64}, rowid::Ref{Int64}, elval::Ref{ComplexF64},
                native_count::Ref{Int64}, tolerance::Ref{Float64},
                native_ncv::Ref{Int64}, eigval::Ref{ComplexF64},
                eigvec_buffer::Ref{ComplexF64}, threads::Ref{Int64},
                display::Ref{Int64}
            )::Nothing
        else
            @ccall FuzzifiED.Libpath.__diag_MOD_diagonalisation_init(
                mat.dimd::Ref{Int64}, mat.sym_q::Ref{Int64}, mat.nel::Ref{Int64},
                colptr::Ref{Int64}, rowid::Ref{Int64}, elval::Ref{ComplexF64},
                native_count::Ref{Int64}, tolerance::Ref{Float64},
                native_ncv::Ref{Int64}, initial::Ref{ComplexF64},
                eigval::Ref{ComplexF64}, eigvec_buffer::Ref{ComplexF64},
                threads::Ref{Int64}, display::Ref{Int64}
            )::Nothing
        end
    end
    return eigval[1:count], @view(eigvec_buffer[:, 1:count])
end

function append_sector_spectrum!(raw, basis, sector, l2mat, c2mat, h_terms;
                                 nstates=12, eig_tol=1e-8, ncv=0,
                                 num_th=FuzzifiED.NumThreads,
                                 initvec=nothing, capture_ground=false)
    dim = basis.dim
    count = min(nstates, dim - 2)
    count >= 1 || return capture_ground ? (count=0, ground_state=nothing) : 0
    hmat = OpMat(
        Operator(basis, h_terms); num_th=num_th, disp_std=false
    )
    eigen_ncv = effective_ncv(ncv, count, dim)
    if initvec === nothing
        energies, states = safe_get_eigensystem(
            hmat, count;
            tol=eig_tol, ncv=eigen_ncv, num_th=num_th, disp_std=false,
        )
    else
        length(initvec) == dim || error(
            "initvec length $(length(initvec)) does not match basis dimension $dim"
        )
        any(value -> !isfinite(value), initvec) &&
            error("initvec contains non-finite values")
        initvec_norm = norm(initvec)
        isfinite(initvec_norm) && initvec_norm > 0 ||
            error("initvec has zero or non-finite norm")
        energies, states = safe_get_eigensystem(
            hmat, count;
            tol=eig_tol, ncv=eigen_ncv, initvec=Vector{Float64}(initvec),
            num_th=num_th, disp_std=false,
        )
    end
    for i in eachindex(energies)
        state = states[:, i]
        l2state = l2mat * state
        c2state = c2mat * state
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
    if capture_ground
        return (count=count, ground_state=copy(states[:, 1]))
    end
    return count
end

function solve_point(workspace, u1, h1; nstates=12, eig_tol=1e-8, ncv=0,
                     num_th=FuzzifiED.NumThreads)
    if isempty(workspace.sectors)
        solutions, _ = solve_points_streaming(
            workspace, [(u1=u1, h1=h1)];
            nstates=nstates, eig_tol=eig_tol, ncv=ncv, num_th=num_th,
        )
        return only(solutions)
    end
    h_terms = SimplifyTerms(
        workspace.density_terms - u1 * workspace.gradient_terms + h1 * workspace.field_terms
    )
    raw = NamedTuple[]
    for sector in workspace.sectors
        append_sector_spectrum!(
            raw, sector.basis, sector, sector.l2mat, sector.c2mat, h_terms;
            nstates=nstates, eig_tol=eig_tol, ncv=ncv, num_th=num_th,
        )
    end
    levels = deduplicate_levels(raw)
    data = identify_cft_data(levels)
    return levels, data
end

function resume_payloads(workspace, sector, points, signature;
                         checkpoint_dir=nothing, resume=false)
    payloads = Vector{Any}(undef, length(points))
    fill!(payloads, nothing)
    (resume && checkpoint_dir !== nothing) || return payloads
    for (point_index, point) in enumerate(points)
        path = checkpoint_path(checkpoint_dir, workspace, sector, point)
        payloads[point_index] = load_sector_checkpoint(
            path, signature, workspace, sector, point
        )
    end
    return payloads
end

function solve_streamed_sector!(raw_by_point, workspace, cfs, sector, points;
                                nstates, eig_tol, ncv, num_th,
                                checkpoint_dir=nothing, resume=false,
                                save_seed=:none, signature,
                                seed_noise=1e-6, restored_payloads=nothing)
    sector_started = time()
    restored = restored_payloads === nothing ? resume_payloads(
        workspace, sector, points, signature;
        checkpoint_dir=checkpoint_dir, resume=resume,
    ) : restored_payloads
    if all(payload -> payload !== nothing, restored)
        dim = isempty(restored) ? 0 : restored[1].basis_dimension
        @printf("    sector ry=%+d q=(%d,%d) weyl=(%+d,%+d,%+d): dim=%d, fully restored\n",
            sector.ry, sector.q1, sector.q2, sector.z1, sector.z2, sector.x, dim)
        return (resolved=dim > 0 ? 1 : 0, largest=dim)
    end

    basis = make_basis(workspace, cfs, sector; num_th=num_th)
    dim = basis.dim
    actual_sample_fingerprint = basis_sample_fingerprint(basis)
    for payload in restored
        payload === nothing && continue
        payload.basis_dimension == dim ||
            error("Restored checkpoint dimension does not match reconstructed basis")
        payload.basis_sample_fingerprint == actual_sample_fingerprint ||
            error("Restored checkpoint sample fingerprint does not match reconstructed basis")
    end
    if dim == 0
        @printf("    sector ry=%+d q=(%d,%d) weyl=(%+d,%+d,%+d): dim=0, skipped\n",
            sector.ry, sector.q1, sector.q2, sector.z1, sector.z2, sector.x)
        if checkpoint_dir !== nothing
            for (point_index, point) in enumerate(points)
                restored[point_index] === nothing || continue
                write_sector_checkpoint(
                    checkpoint_path(checkpoint_dir, workspace, sector, point),
                    signature, workspace, sector, point, NamedTuple[], basis, cfs.ncf,
                    sample_fingerprint=actual_sample_fingerprint,
                )
            end
        end
        return (resolved=0, largest=0)
    end

    observables_started = time()
    l2mat = OpMat(
        Operator(basis, workspace.l2_terms); num_th=num_th, disp_std=false
    )
    c2mat = OpMat(
        Operator(basis, workspace.c2_terms); num_th=num_th, disp_std=false
    )
    @printf("    sector ry=%+d q=(%d,%d) weyl=(%+d,%+d,%+d): dim=%d, observables=%.2fs\n",
        sector.ry, sector.q1, sector.q2, sector.z1, sector.z2, sector.x,
        dim, time() - observables_started)

    current_seed = nothing
    seed_file = checkpoint_dir === nothing ? nothing :
        seed_path(checkpoint_dir, workspace, sector)
    if resume && save_seed == :ground
        current_seed = load_ground_seed(seed_file, workspace, sector, basis)
        if current_seed !== nothing
            @printf("      loaded same-basis ground seed: %.2f MiB\n",
                sizeof(current_seed) / 2.0^20)
        end
    end

    for (point_index, point) in enumerate(points)
        if restored[point_index] !== nothing
            @printf("      U1=%.6f h1=%.6f: restored checkpoint, solve skipped\n",
                point.u1, point.h1)
            continue
        end
        point_started = time()
        h_terms = SimplifyTerms(
            workspace.density_terms - point.u1 * workspace.gradient_terms +
            point.h1 * workspace.field_terms
        )
        point_raw = NamedTuple[]
        used_seed = current_seed !== nothing
        used_seed && prepare_solver_seed!(
            current_seed, workspace, sector, point, seed_noise
        )
        result = append_sector_spectrum!(
            point_raw, basis, sector, l2mat, c2mat, h_terms;
            nstates=nstates, eig_tol=eig_tol, ncv=ncv, num_th=num_th,
            initvec=current_seed, capture_ground=(save_seed == :ground),
        )
        count = save_seed == :ground ? result.count : result
        append!(raw_by_point[point_index], point_raw)
        if checkpoint_dir !== nothing
            write_sector_checkpoint(
                checkpoint_path(checkpoint_dir, workspace, sector, point),
                signature, workspace, sector, point, point_raw, basis, cfs.ncf,
                sample_fingerprint=actual_sample_fingerprint,
            )
        end
        if save_seed == :ground && result.ground_state !== nothing
            current_seed = result.ground_state
            seed_bytes = write_ground_seed(
                seed_file, workspace, sector, point, basis, current_seed;
                sample_fingerprint=actual_sample_fingerprint,
            )
            @printf("      ground seed saved: %.2f MiB\n", seed_bytes / 2.0^20)
        end
        @printf("      U1=%.6f h1=%.6f: states=%d, warm_start=%s, solve=%.2fs\n",
            point.u1, point.h1, count,
            used_seed ? "yes" : "no", time() - point_started)
        # append_sector_spectrum! is a separate scope, so its Hamiltonian,
        # eigenvectors, and work arrays are unreachable at this point.
        GC.gc(false)
    end
    @printf("      sector released after %.2fs\n", time() - sector_started)
    return (resolved=1, largest=dim)
end

"""
Solve all coupling points with bounded sector memory.

The loop order is charge block -> symmetry sector -> coupling point.  Thus one
``Confs`` and one ``Basis/L2/C2`` triple are resident at a time, while the
Hamiltonian/eigenvectors for each coupling point are released before the next
point.  Only the small per-state metadata arrays survive until CFT
identification.
"""
function solve_points_streaming(workspace, points; nstates=12, eig_tol=1e-8,
                                ncv=0, num_th=FuzzifiED.NumThreads,
                                checkpoint_dir=nothing, resume=false,
                                save_seed=:none, seed_noise=1e-6)
    FuzzifiED.NumThreads = num_th
    resume && checkpoint_dir === nothing &&
        error("resume=true needs a checkpoint_dir")
    save_seed in (:none, :ground) ||
        error("save_seed must be :none or :ground")
    save_seed != :none && checkpoint_dir === nothing &&
        error("save_seed=$save_seed needs a checkpoint_dir")
    checkpoint_dir !== nothing && mkpath(checkpoint_dir)
    signature = run_signature(workspace; nstates=nstates, eig_tol=eig_tol, ncv=ncv)
    raw_by_point = [NamedTuple[] for _ in points]
    total_configurations = 0
    resolved_sectors = 0
    largest_block = 0
    nblocks = length(workspace.sector_blocks)

    for (block_index, block) in enumerate(workspace.sector_blocks)
        block_started = time()
        restored_by_sector = [
            resume_payloads(
                workspace, sector, points, signature;
                checkpoint_dir=checkpoint_dir, resume=resume,
            ) for sector in block.sectors
        ]
        for payloads in restored_by_sector
            for (point_index, payload) in enumerate(payloads)
                payload === nothing || append!(raw_by_point[point_index], payload.rows)
            end
        end
        block_complete = all(payloads -> all(payload -> payload !== nothing, payloads),
                             restored_by_sector)
        if block_complete
            payloads = [payload for sector_payloads in restored_by_sector
                        for payload in sector_payloads]
            configuration_counts = unique(payload.configuration_count for payload in payloads)
            length(configuration_counts) == 1 ||
                error("Inconsistent configuration counts in restored charge block $(block.key)")
            total_configurations += only(configuration_counts)
            sector_dims = [only(unique(payload.basis_dimension for payload in sector_payloads))
                           for sector_payloads in restored_by_sector]
            resolved_sectors += count(>(0), sector_dims)
            largest_block = max(largest_block, maximum(sector_dims; init=0))
            @printf("  charge block [%d/%d] q=(%d,%d) parity=%d: fully restored, construction skipped\n",
                block_index, nblocks, block.q1, block.q2, block.parity)
            continue
        end
        cfs = Confs(
            workspace.no,
            [workspace.ne, 0, block.q1, block.q2, block.parity],
            workspace.qnd,
            num_th=num_th,
            disp_std=false,
        )
        total_configurations += cfs.ncf
        @printf("  charge block [%d/%d] q=(%d,%d) parity=%d: configurations=%d, construct=%.2fs\n",
            block_index, nblocks, block.q1, block.q2, block.parity,
            cfs.ncf, time() - block_started)
        for (sector_index, sector) in enumerate(block.sectors)
            stat = solve_streamed_sector!(
                raw_by_point, workspace, cfs, sector, points;
                nstates=nstates, eig_tol=eig_tol, ncv=ncv, num_th=num_th,
                checkpoint_dir=checkpoint_dir, resume=resume,
                save_seed=save_seed, signature=signature,
                seed_noise=seed_noise,
                restored_payloads=restored_by_sector[sector_index],
            )
            resolved_sectors += stat.resolved
            largest_block = max(largest_block, stat.largest)
            # The sector helper has returned, so Basis/L2/C2 can be reclaimed
            # while the charge-block Confs remains available for the next Ry or
            # Weyl sector.
            GC.gc(false)
        end
        @printf("  charge block [%d/%d] released after %.2fs\n",
            block_index, nblocks, time() - block_started)
        cfs = nothing
        # Explicitly drop the last strong reference before constructing the
        # next, potentially much larger, charge block.
        GC.gc(true)
    end

    solutions = [begin
        levels = deduplicate_levels(raw)
        (levels, identify_cft_data(levels))
    end for raw in raw_by_point]
    stats = (
        total_configurations=total_configurations,
        resolved_sectors=resolved_sectors,
        largest_block=largest_block,
    )
    return solutions, stats
end

csv_value(x) = string(x)

function write_scan(path, rows)
    mkpath(dirname(path))
    cols = (
        :nm, :u1, :h1, :valid, :full_valid, :protected_valid, :alpha,
        :alpha_stress, :alpha_current, :alpha_protected,
        :cost_core, :cost_full, :cost_protected,
        :cost_protected_jt, :cost_protected_desc,
        :delta_phi, :delta_s, :delta_t2,
        :delta_j, :delta_stress, :delta_t4,
        :delta_phi_stress, :delta_s_stress, :delta_t2_stress, :delta_t4_stress,
        :delta_phi_current, :delta_s_current, :delta_t2_current, :delta_t4_current,
        :delta_phi_protected, :delta_s_protected, :delta_t2_protected,
        :delta_j_protected, :delta_stress_protected, :delta_t4_protected,
        :gap_dphi_protected, :gap_ds_protected,
        :gap_dt2_protected, :gap_ddphi_protected,
        :raw_gap_stress, :raw_gap_current, :raw_gap_dphi,
        :raw_gap_ds, :raw_gap_dt2, :raw_gap_ddphi,
        :relative_residual_stress, :relative_residual_current,
        :relative_residual_dphi, :relative_residual_ds,
        :relative_residual_dt2, :relative_residual_ddphi,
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
        :rank, :delta, :delta_protected, :energy, :gap, :ell, :l2,
        :representation, :c2,
        :l2_residual, :c2_residual, :vector_parity, :ry,
        :charge_q1, :charge_q2, :weyl_z1, :weyl_z2, :weyl_x,
        :basis_dimension, :sector_multiplicity,
    )
    open(path, "w") do io
        println(io, join(string.(cols), ','))
        for row in levels
            enriched = merge(row, (
                delta=data.alpha * (row.energy - data.e0),
                delta_protected=data.alpha_protected * (row.energy - data.e0),
                gap=row.energy - data.e0,
            ))
            println(io, join((csv_value(getproperty(enriched, c)) for c in cols), ','))
        end
    end
end

function scan(opt)
    mkpath(opt.outdir)
    FuzzifiED.NumThreads = opt.num_th
    @printf("Building streamed O(5) term workspace for N_orb=%d ...\n", opt.nm)
    workspace = build_workspace(
        opt.nm;
        sector_mode=opt.sector_mode,
        materialize_sectors=false,
        num_th=opt.num_th,
    )
    @printf("sector construction: %s; selection_cost=%s; eig_tol=%.3e; ncv=%s; num_th=%d\n",
        string(workspace.sector_mode), string(opt.selection_cost), opt.eig_tol,
        opt.ncv == 0 ? "auto" : string(opt.ncv), opt.num_th)

    scan_rows = NamedTuple[]
    best = nothing
    best_levels = nothing
    points = [(u1=u1, h1=h1) for u1 in opt.u_values for h1 in opt.h_values]
    solutions, stats = solve_points_streaming(
        workspace, points;
        nstates=opt.nstates,
        eig_tol=opt.eig_tol,
        ncv=opt.ncv,
        num_th=opt.num_th,
        checkpoint_dir=opt.checkpoint_dir,
        resume=opt.resume,
        save_seed=opt.save_seed,
        seed_noise=opt.seed_noise,
    )
    @printf("streamed summary: total configurations across charge blocks=%d; resolved sectors=%d; largest block=%d\n",
        stats.total_configurations, stats.resolved_sectors, stats.largest_block)

    npoints = length(points)
    for (point_index, (params, solution)) in enumerate(zip(points, solutions))
        u1, h1 = params.u1, params.h1
        levels, data = solution
        @printf("[%d/%d] U1=%.6f h1=%.6f ... ", point_index, npoints, u1, h1)
        if data.valid
            row = merge((nm=opt.nm, u1=u1, h1=h1), data)
            push!(scan_rows, row)
            score = selection_score(data, opt.selection_cost)
            @printf("Q=%.6f, alpha=%.6f, Δ=(%.4f, %.4f, %.4f)\n",
                score, data.alpha, data.delta_phi, data.delta_s, data.delta_t2)
            if best === nothing || score < best.score
                best = (score=score, u1=u1, h1=h1, data=data)
                best_levels = levels
            end
        else
            row = (
                nm=opt.nm, u1=u1, h1=h1, valid=false, full_valid=false,
                protected_valid=false,
                alpha=NaN, alpha_stress=NaN, alpha_current=NaN,
                alpha_protected=NaN,
                cost_core=Inf, cost_full=Inf, cost_protected=Inf,
                cost_protected_jt=Inf, cost_protected_desc=Inf,
                delta_phi=NaN, delta_s=NaN, delta_t2=NaN,
                delta_j=NaN, delta_stress=NaN, delta_t4=NaN,
                delta_phi_stress=NaN, delta_s_stress=NaN,
                delta_t2_stress=NaN, delta_t4_stress=NaN,
                delta_phi_current=NaN, delta_s_current=NaN,
                delta_t2_current=NaN, delta_t4_current=NaN,
                delta_phi_protected=NaN, delta_s_protected=NaN,
                delta_t2_protected=NaN, delta_j_protected=NaN,
                delta_stress_protected=NaN, delta_t4_protected=NaN,
                gap_dphi_protected=NaN, gap_ds_protected=NaN,
                gap_dt2_protected=NaN, gap_ddphi_protected=NaN,
                raw_gap_stress=NaN, raw_gap_current=NaN,
                raw_gap_dphi=NaN, raw_gap_ds=NaN,
                raw_gap_dt2=NaN, raw_gap_ddphi=NaN,
                relative_residual_stress=NaN,
                relative_residual_current=NaN,
                relative_residual_dphi=NaN,
                relative_residual_ds=NaN,
                relative_residual_dt2=NaN,
                relative_residual_ddphi=NaN,
                reason=data.reason,
            )
            push!(scan_rows, row)
            println("invalid: $(data.reason)")
        end
        write_scan(joinpath(opt.outdir, "scan_nm$(opt.nm).csv"), scan_rows)
    end

    best === nothing && error("No valid O(5) point found")
    check_best_boundary(
        best.u1, best.h1, opt.u_values, opt.h_values, opt.boundary_policy
    )
    spectrum_path = joinpath(opt.outdir, "spectrum_nm$(opt.nm).csv")
    write_spectrum(spectrum_path, best_levels, best.data)
    best_path = joinpath(opt.outdir, "best_nm$(opt.nm).csv")
    write_scan(best_path, [merge((nm=opt.nm, u1=best.u1, h1=best.h1), best.data)])

    println()
    @printf("BEST N_orb=%d: U1=%.6f h1=%.6f Q_%s=%.6f (%s)\n",
        opt.nm, best.u1, best.h1, string(opt.selection_cost),
        best.score, best.data.reason)
    @printf("alpha=v/R = %.8f\n", best.data.alpha)
    @printf("Δphi=%.6f  ΔS=%.6f  ΔT2=%.6f\n",
        best.data.delta_phi, best.data.delta_s, best.data.delta_t2)
    @printf("ΔJ=%.6f  Δstress=%.6f  ΔT4=%.6f\n",
        best.data.delta_j, best.data.delta_stress, best.data.delta_t4)
    if opt.selection_cost == :protected
        @printf("alpha_protected=v/R = %.8f\n", best.data.alpha_protected)
        @printf("Δprotected(phi,S,T2)=(%.6f, %.6f, %.6f)\n",
            best.data.delta_phi_protected, best.data.delta_s_protected,
            best.data.delta_t2_protected)
        @printf("Δprotected(J,T,T4)=(%.6f, %.6f, %.6f)\n",
            best.data.delta_j_protected, best.data.delta_stress_protected,
            best.data.delta_t4_protected)
    end
    println("scan:     $(joinpath(opt.outdir, "scan_nm$(opt.nm).csv"))")
    println("spectrum: $spectrum_path")
    return best
end

function main(args=ARGS)
    opt = parse_cli(args)
    opt.nstates >= 8 || error("Use at least 8 states per sector for CFT identification")
    opt.eig_tol > 0 || error("--eig-tol must be positive")
    opt.ncv >= 0 || error("--ncv must be zero (auto) or positive")
    opt.ncv == 0 || opt.ncv >= opt.nstates + 2 ||
        error("--ncv must be at least --states+2 (or use zero for auto)")
    opt.num_th >= 1 || error("--num-th must be at least 1")
    if opt.checkpoint_dir !== nothing
        @printf("checkpoint_dir=%s; resume=%s; save_seed=%s\n",
            opt.checkpoint_dir, string(opt.resume), string(opt.save_seed))
        opt.save_seed == :ground &&
            @printf("seed_noise=%.3e (deterministic relative perturbation)\n", opt.seed_noise)
    end
    scan(opt)
end

abspath(PROGRAM_FILE) == abspath(@__FILE__) && main()
