#!/usr/bin/env julia

# Run exactly one O(5) symmetry sector.  The resulting per-point files are
# independent, atomic checkpoints which can be merged by o5_merge_sectors.jl.

include(joinpath(@__DIR__, "o5_vector_scan.jl"))
include(joinpath(@__DIR__, "o5_cross_n_seed.jl"))
using .O5CrossNSeed

const O5_SECTOR_PART_FORMAT = "o5-sector-part-v2"
const O5_SECTOR_PIPELINE_SCHEMA = "o5-sector-pipeline-v2"
const O5_SECTOR_WORKER_SOURCE_SHA256 = bytes2hex(sha256(read(@__FILE__)))
const O5_CROSS_N_SOURCE_SHA256 = bytes2hex(sha256(read(
    joinpath(@__DIR__, "o5_cross_n_seed.jl")
)))

const SECTOR_PART_COLUMNS = (
    :nm, :sector_mode, :sector_index, :point_index, :u1, :h1,
    :energy, :l2, :ell, :c2, :representation,
    :l2_residual, :c2_residual, :vector_parity, :ry,
    :charge_q1, :charge_q2, :weyl_z1, :weyl_z2, :weyl_x,
    :basis_dimension,
)

function parse_bool(text)
    value = lowercase(text)
    value in ("true", "1", "yes") && return true
    value in ("false", "0", "no") && return false
    error("expected true or false, got $text")
end

function parse_sector_cli(args)
    opts = Dict{String,String}(
        "nm" => "4",
        "sector-mode" => "highest",
        "sector-index" => "0",
        "states" => "12",
        "eig-tol" => "1e-8",
        "ncv" => "0",
        "num-th" => "0",
        "u-values" => "0.237,0.247,0.257",
        "h-values" => "-0.126,-0.116,-0.106",
        "outdir" => joinpath(@__DIR__, "results_sectorized"),
        "force" => "false",
        "list" => "false",
        "save-ground" => "false",
        "seed-noise" => "1e-6",
        "cross-n-checkpoint-dir" => "",
        "cross-n-relative-sign" => "1.0",
    )
    for arg in args
        startswith(arg, "--") || error("Unknown argument: $arg")
        pair = split(arg[3:end], '='; limit=2)
        length(pair) == 2 || error("Use --name=value syntax: $arg")
        haskey(opts, pair[1]) || error("Unknown option --$(pair[1])")
        opts[pair[1]] = pair[2]
    end
    sector_mode = Symbol(opts["sector-mode"])
    sector_mode in (:highest, :weyl) || error("--sector-mode must be highest or weyl")
    parse_values(text) = parse.(Float64, split(text, ','))
    num_th = parse(Int, opts["num-th"])
    num_th == 0 && (num_th = FuzzifiED.NumThreads)
    result = (
        nm=parse(Int, opts["nm"]),
        sector_mode=sector_mode,
        sector_index=parse(Int, opts["sector-index"]),
        nstates=parse(Int, opts["states"]),
        eig_tol=parse(Float64, opts["eig-tol"]),
        ncv=parse(Int, opts["ncv"]),
        num_th=num_th,
        u_values=parse_values(opts["u-values"]),
        h_values=parse_values(opts["h-values"]),
        outdir=abspath(opts["outdir"]),
        force=parse_bool(opts["force"]),
        list=parse_bool(opts["list"]),
        save_ground=parse_bool(opts["save-ground"]),
        seed_noise=parse(Float64, opts["seed-noise"]),
        cross_n_checkpoint_dir=isempty(strip(opts["cross-n-checkpoint-dir"])) ?
            nothing : abspath(strip(opts["cross-n-checkpoint-dir"])),
        cross_n_relative_sign=parse(Float64, opts["cross-n-relative-sign"]),
    )
    result.nstates >= 1 || error("--states must be positive")
    result.eig_tol > 0 || error("--eig-tol must be positive")
    result.ncv >= 0 || error("--ncv must be zero (auto) or positive")
    result.ncv == 0 || result.ncv >= result.nstates + 2 ||
        error("--ncv must be at least --states+2 (or use zero for auto)")
    result.num_th >= 1 || error("--num-th must be at least 1")
    result.cross_n_relative_sign != 0 ||
        error("--cross-n-relative-sign must be nonzero")
    result.seed_noise >= 0 || error("--seed-noise must be non-negative")
    return result
end

function flattened_sectors(workspace)
    result = NamedTuple[]
    for (block_index, block) in enumerate(workspace.sector_blocks)
        for (within_block, sector) in enumerate(block.sectors)
            push!(result, (
                block_index=block_index,
                within_block=within_block,
                block=block,
                sector=sector,
            ))
        end
    end
    return result
end

function print_sector_manifest(workspace)
    println("sector_index\tblock_index\twithin_block\tq1\tq2\tparity\try\tz1\tz2\tx")
    for (sector_index, entry) in enumerate(flattened_sectors(workspace))
        sector = entry.sector
        println(join((
            sector_index, entry.block_index, entry.within_block,
            sector.q1, sector.q2, sector.parity, sector.ry,
            sector.z1, sector.z2, sector.x,
        ), '\t'))
    end
end

function part_directory(opt)
    return joinpath(
        opt.outdir,
        "sector_parts",
        "nm$(opt.nm)_$(opt.sector_mode)",
        @sprintf("sector_%02d", opt.sector_index),
    )
end

point_csv_path(opt, point_index) =
    joinpath(part_directory(opt), @sprintf("point_%04d.csv", point_index))
point_done_path(opt, point_index) =
    joinpath(part_directory(opt), @sprintf("point_%04d.done", point_index))

function worker_run_signature(workspace, opt)
    return merge(run_signature(
        workspace;
        nstates=opt.nstates, eig_tol=opt.eig_tol, ncv=opt.ncv,
    ), (
        pipeline_schema=O5_SECTOR_PIPELINE_SCHEMA,
        sector_worker_sha256=O5_SECTOR_WORKER_SOURCE_SHA256,
        cross_n_source_sha256=O5_CROSS_N_SOURCE_SHA256,
        seed_noise=Float64(opt.seed_noise),
        cross_n_checkpoint_dir=opt.cross_n_checkpoint_dir === nothing ?
            "none" : abspath(opt.cross_n_checkpoint_dir),
        cross_n_relative_sign=Float64(opt.cross_n_relative_sign),
    ))
end

signature_value(value::Float64) = "f64:" * float_bits_tag(value)
signature_value(value::Symbol) = "symbol:" * string(value)
signature_value(value) = string(typeof(value), ':', value)

function signature_text(signature)
    return join((
        string(name) * "=" * signature_value(getproperty(signature, name))
        for name in propertynames(signature)
    ), '\n')
end

signature_sha256(signature) = bytes2hex(sha256(codeunits(signature_text(signature))))

file_sha256(path) = bytes2hex(sha256(read(path)))

function read_marker_metadata(path)
    metadata = Dict{String,String}()
    for (line_number, line) in enumerate(readlines(path))
        pair = split(line, '='; limit=2)
        length(pair) == 2 || error("malformed completion marker $path:$line_number")
        haskey(metadata, pair[1]) && error("duplicate key $(pair[1]) in $path")
        metadata[pair[1]] = pair[2]
    end
    return metadata
end

function atomic_write(writer, path)
    mkpath(dirname(path))
    temporary = path * ".tmp.$(getpid())"
    try
        open(temporary, "w") do io
            writer(io)
            flush(io)
        end
        mv(temporary, path; force=true)
    catch
        isfile(temporary) && rm(temporary; force=true)
        rethrow()
    end
    return path
end

function write_sector_part(path, rows, opt, point_index, point)
    atomic_write(path) do io
        println(io, join(string.(SECTOR_PART_COLUMNS), ','))
        for row in rows
            enriched = merge((
                nm=opt.nm,
                sector_mode=string(opt.sector_mode),
                sector_index=opt.sector_index,
                point_index=point_index,
                u1=point.u1,
                h1=point.h1,
            ), row)
            println(io, join((csv_value(getproperty(enriched, col)) for col in SECTOR_PART_COLUMNS), ','))
        end
    end
end

function write_done_marker(path, csv_path, opt, point_index, point, entry, rows,
                           signature)
    sector = entry.sector
    csv_digest = file_sha256(csv_path)
    atomic_write(path) do io
        println(io, "format=$O5_SECTOR_PART_FORMAT")
        println(io, "run_signature_sha256=$(signature_sha256(signature))")
        for name in propertynames(signature)
            println(io, "run_$(name)=$(signature_value(getproperty(signature, name)))")
        end
        println(io, "csv_sha256=$csv_digest")
        println(io, "nm=$(opt.nm)")
        println(io, "sector_mode=$(opt.sector_mode)")
        println(io, "sector_index=$(opt.sector_index)")
        println(io, "point_index=$point_index")
        println(io, "u1=$(point.u1)")
        println(io, "h1=$(point.h1)")
        println(io, "q1=$(sector.q1)")
        println(io, "q2=$(sector.q2)")
        println(io, "parity=$(sector.parity)")
        println(io, "ry=$(sector.ry)")
        println(io, "rows=$(length(rows))")
    end
end

function checkpoint_complete(opt, point_index, point, entry, signature)
    csv_path = point_csv_path(opt, point_index)
    done_path = point_done_path(opt, point_index)
    isfile(csv_path) && isfile(done_path) || return false
    try
        metadata = read_marker_metadata(done_path)
        required = (
            "format", "run_signature_sha256", "csv_sha256", "nm",
            "sector_mode", "sector_index", "point_index", "u1", "h1",
            "q1", "q2", "parity", "ry", "rows",
        )
        all(key -> haskey(metadata, key), required) || error("missing required keys")
        metadata["format"] == O5_SECTOR_PART_FORMAT || error("format mismatch")
        metadata["run_signature_sha256"] == signature_sha256(signature) ||
            error("run signature mismatch")
        for name in propertynames(signature)
            key = "run_$(name)"
            haskey(metadata, key) || error("missing run signature field $key")
            metadata[key] == signature_value(getproperty(signature, name)) ||
                error("run signature field mismatch: $key")
        end
        metadata["csv_sha256"] == file_sha256(csv_path) || error("CSV hash mismatch")
        sector = entry.sector
        parse(Int, metadata["nm"]) == opt.nm || error("N_orb mismatch")
        metadata["sector_mode"] == string(opt.sector_mode) || error("sector mode mismatch")
        parse(Int, metadata["sector_index"]) == opt.sector_index || error("sector index mismatch")
        parse(Int, metadata["point_index"]) == point_index || error("point index mismatch")
        parse(Float64, metadata["u1"]) == point.u1 || error("U1 mismatch")
        parse(Float64, metadata["h1"]) == point.h1 || error("h1 mismatch")
        parse(Int, metadata["q1"]) == sector.q1 || error("q1 mismatch")
        parse(Int, metadata["q2"]) == sector.q2 || error("q2 mismatch")
        parse(Int, metadata["parity"]) == sector.parity || error("parity mismatch")
        parse(Int, metadata["ry"]) == sector.ry || error("Ry mismatch")
        data_rows = max(length(readlines(csv_path)) - 1, 0)
        parse(Int, metadata["rows"]) == data_rows || error("row count mismatch")
        return true
    catch err
        @warn "Ignoring stale or damaged sector checkpoint; recomputing" csv_path done_path exception=(err, catch_backtrace())
        return false
    end
end

"""
Classify an already-computed eigensystem while keeping only one observable
matrix resident at a time.  Keeping this phase separate from the eigensolver
also lets the regression tests compare the phased and conventional
classification paths on exactly the same vectors (including a degenerate
ARPACK cutoff subspace).
"""
function classify_eigensystem_low_memory(workspace, basis, sector,
                                         energies, states; num_th)
    dim = basis.dim
    size(states, 1) == dim || error("eigenvector/basis dimension mismatch")
    size(states, 2) == length(energies) || error("energy/eigenvector count mismatch")
    l2_values = zeros(Float64, length(energies))
    l2_residuals = zeros(Float64, length(energies))
    l2_started = time()
    let l2mat = OpMat(
            Operator(basis, workspace.l2_terms);
            num_th=num_th, disp_std=false
        )
        for i in eachindex(energies)
            state = view(states, :, i)
            l2state = Base.:*(l2mat, Vector{Float64}(state); num_th=num_th)
            l2 = real(dot(state, l2state))
            l2_values[i] = l2
            l2_residuals[i] = norm(l2state - l2 * state)
        end
    end
    @printf("      L2 classify=%.2fs; releasing L2 before C2\n", time() - l2_started)
    GC.gc(false)

    c2_values = zeros(Float64, length(energies))
    c2_residuals = zeros(Float64, length(energies))
    c2_started = time()
    let c2mat = OpMat(
            Operator(basis, workspace.c2_terms);
            num_th=num_th, disp_std=false
        )
        for i in eachindex(energies)
            state = view(states, :, i)
            c2state = Base.:*(c2mat, Vector{Float64}(state); num_th=num_th)
            c2 = real(dot(state, c2state))
            c2_values[i] = c2
            c2_residuals[i] = norm(c2state - c2 * state)
        end
    end
    @printf("      C2 classify=%.2fs\n", time() - c2_started)

    raw = NamedTuple[]
    for i in eachindex(energies)
        l2, c2 = l2_values[i], c2_values[i]
        push!(raw, (
            energy=real(energies[i]), l2=l2, ell=spin_from_l2(l2),
            c2=c2, representation=casimir_label(c2),
            l2_residual=l2_residuals[i], c2_residual=c2_residuals[i],
            vector_parity=sector.parity, ry=sector.ry,
            charge_q1=sector.q1, charge_q2=sector.q2,
            weyl_z1=sector.z1, weyl_z2=sector.z2, weyl_x=sector.x,
            basis_dimension=dim,
        ))
    end
    return raw
end

"""
Solve and classify one sector/point without keeping H, L2, and C2 resident at
the same time.  The eigenvectors survive the three phases, but each large
OpMat becomes unreachable and is collected before the next is constructed.
"""
function solve_sector_point_low_memory(workspace, basis, sector, point;
                                       nstates, eig_tol, ncv, num_th,
                                       initvec=nothing)
    dim = basis.dim
    count = min(nstates, dim - 2)
    count >= 1 || return (rows=NamedTuple[], ground_state=nothing)
    h_terms = SimplifyTerms(
        workspace.density_terms - point.u1 * workspace.gradient_terms +
        point.h1 * workspace.field_terms
    )

    h_started = time()
    energies, states = let hmat = OpMat(
            Operator(basis, h_terms); num_th=num_th, disp_std=false
        )
        if initvec === nothing
            safe_get_eigensystem(
                hmat, count;
                tol=eig_tol,
                ncv=effective_ncv(ncv, count, dim),
                num_th=num_th,
                disp_std=false,
            )
        else
            length(initvec) == dim || error(
                "initial vector length $(length(initvec)) does not match basis dimension $dim"
            )
            safe_get_eigensystem(
                hmat, count;
                tol=eig_tol,
                ncv=effective_ncv(ncv, count, dim),
                initvec=Vector{Float64}(initvec),
                num_th=num_th,
                disp_std=false,
            )
        end
    end
    @printf("      H eigensystem=%.2fs; releasing H before observables\n",
        time() - h_started)
    GC.gc(false)

    raw = classify_eigensystem_low_memory(
        workspace, basis, sector, energies, states; num_th=num_th
    )
    return (rows=raw, ground_state=copy(states[:, 1]))
end

function worker_checkpoint_root(opt)
    return joinpath(opt.outdir, "worker_checkpoints")
end

function canonical_seed_path(checkpoint_root, workspace, sector)
    filename = @sprintf(
        "nm%d_%s_canonical_ground.jls", workspace.nm, sector_file_tag(sector)
    )
    return joinpath(checkpoint_root, "canonical_seeds", filename)
end

function worker_seed_path(opt, workspace, sector)
    return canonical_seed_path(worker_checkpoint_root(opt), workspace, sector)
end

"""
Save a state in a gauge/permutation-independent coordinate system.

For every symmetry-basis group, persist one representative bit configuration
and its physical configuration amplitude.  On a rebuilt Basis this amplitude
is divided by the new `cffac`, correctly transporting arbitrary group signs,
phases, and ordering changes without storing the full configuration vector.
"""
function write_canonical_ground_seed(path, workspace, sector, point, basis, state)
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
        kind=:o5_canonical_ground_seed,
        schema=O5_ED_CHECKPOINT_SCHEMA,
        model_schema=O5_ED_MODEL_SCHEMA,
        basis_metadata_fingerprint=basis_metadata_fingerprint(
            workspace, sector, basis.dim
        ),
        sector=sector_descriptor(sector),
        basis_dimension=basis.dim,
        source_point=(u1=Float64(point.u1), h1=Float64(point.h1)),
        representative_confs=representative_confs,
        representative_amplitudes=representative_amplitudes,
    )
    atomic_serialize(path, payload)
    return filesize(path)
end

function load_canonical_ground_seed(path, workspace, sector, basis)
    (isfile(path) || isfile(path * ".previous")) || return nothing
    payload = try
        read_serialized(path, "canonical ground-state seed")
    catch err
        @warn "Ignoring unreadable canonical ground seed" path exception=(err, catch_backtrace())
        return nothing
    end
    required = (
        :kind, :schema, :model_schema, :basis_metadata_fingerprint,
        :sector, :basis_dimension, :source_point, :representative_confs,
        :representative_amplitudes,
    )
    missing = [name for name in required if !hasproperty(payload, name)]
    if !isempty(missing)
        @warn "Ignoring canonical ground seed with missing fields" path missing
        return nothing
    end
    valid = (
        getproperty(payload, :kind) == :o5_canonical_ground_seed &&
        getproperty(payload, :schema) == O5_ED_CHECKPOINT_SCHEMA &&
        getproperty(payload, :model_schema) == O5_ED_MODEL_SCHEMA &&
        getproperty(payload, :sector) == sector_descriptor(sector) &&
        getproperty(payload, :basis_dimension) == basis.dim &&
        getproperty(payload, :basis_metadata_fingerprint) ==
            basis_metadata_fingerprint(workspace, sector, basis.dim)
    )
    if !valid
        @warn "Ignoring incompatible canonical ground seed" path
        return nothing
    end
    confs = getproperty(payload, :representative_confs)
    amplitudes = getproperty(payload, :representative_amplitudes)
    if !(confs isa AbstractVector && amplitudes isa AbstractVector &&
         all(value -> value isa Integer, confs) &&
         all(value -> value isa Number && isfinite(value), amplitudes))
        @warn "Ignoring malformed canonical ground seed arrays" path
        return nothing
    end
    length(confs) == basis.dim == length(amplitudes) || begin
        @warn "Ignoring malformed canonical ground seed" path
        return nothing
    end
    state = zeros(ComplexF64, basis.dim)
    seen = falses(basis.dim)
    for (configuration, amplitude) in zip(confs, amplitudes)
        id = O5CrossNSeed.safe_conf_id(basis.cfs, configuration)
        id > 0 || begin
            @warn "Canonical representative absent from rebuilt Confs" path configuration
            return nothing
        end
        group = basis.cfgr[id]
        group >= 1 || begin
            @warn "Canonical representative absent from rebuilt Basis" path configuration
            return nothing
        end
        seen[group] && begin
            @warn "Canonical representatives no longer map one-to-one" path group
            return nothing
        end
        coefficient = basis.cffac[id]
        abs(coefficient) > 1e-14 || begin
            @warn "Canonical representative has zero coefficient" path configuration
            return nothing
        end
        state[group] = amplitude / coefficient
        seen[group] = true
    end
    all(seen) || begin
        @warn "Canonical seed did not cover rebuilt Basis" path
        return nothing
    end
    imaginary_norm = norm(imag.(state))
    state_norm = norm(state)
    imaginary_norm <= 5e-11 * max(state_norm, 1.0) || begin
        @warn "Canonical seed rebuilt as genuinely complex" path imaginary_norm
        return nothing
    end
    result = real.(state)
    result_norm = norm(result)
    isfinite(result_norm) && result_norm > 0 || begin
        @warn "Canonical seed rebuilt as zero/non-finite" path
        return nothing
    end
    result ./= result_norm
    return result
end

function matching_source_entry(source_workspace, target_sector)
    target = sector_descriptor(target_sector)
    for entry in flattened_sectors(source_workspace)
        sector_descriptor(entry.sector) == target && return entry
    end
    return nothing
end

"""Load a same-N worker seed, or construct an N-2 -> N singlet-pair seed."""
function initial_worker_seed(opt, workspace, basis, sector;
                             source_workspace_builder=build_workspace)
    same_n_path = worker_seed_path(opt, workspace, sector)
    same_n_seed = load_canonical_ground_seed(
        same_n_path, workspace, sector, basis
    )
    if same_n_seed !== nothing
        @printf("  loaded same-N ground seed: %s (%.2f MiB)\n",
            same_n_path, sizeof(same_n_seed) / 2.0^20)
        return same_n_seed
    end
    opt.cross_n_checkpoint_dir === nothing && return nothing
    source_nm = workspace.nm - 2
    source_nm >= 3 || return nothing
    try
        source_workspace = source_workspace_builder(
            source_nm;
            sector_mode=workspace.sector_mode,
            materialize_sectors=false,
            num_th=opt.num_th,
        )
        entry = matching_source_entry(source_workspace, sector)
        if entry === nothing
            @warn "No matching N-2 sector for cross-N seed" source_nm sector
            return nothing
        end
        block, source_sector = entry.block, entry.sector
        source_cfs = Confs(
            source_workspace.no,
            [source_workspace.ne, 0, block.q1, block.q2, block.parity],
            source_workspace.qnd;
            num_th=opt.num_th,
            disp_std=false,
        )
        source_basis = if source_workspace.sector_mode == :highest
            Basis(source_cfs, [source_sector.ry], [source_workspace.qnf[1]];
                  num_th=opt.num_th, disp_std=false)
        else
            Basis(
                source_cfs,
                [source_sector.ry, source_sector.z1, source_sector.z2, source_sector.x],
                source_workspace.qnf;
                num_th=opt.num_th, disp_std=false,
            )
        end
        source_path = canonical_seed_path(
            opt.cross_n_checkpoint_dir, source_workspace, source_sector
        )
        source_state = load_canonical_ground_seed(
            source_path, source_workspace, source_sector, source_basis
        )
        if source_state === nothing
            # Backward-compatible fallback for scanner checkpoints.  The
            # strict basis fingerprint prevents unsafe coordinate reuse.
            source_path = seed_path(
                opt.cross_n_checkpoint_dir, source_workspace, source_sector
            )
            source_state = load_ground_seed(
                source_path, source_workspace, source_sector, source_basis
            )
        end
        if source_state === nothing
            @warn "N-2 ground seed unavailable; using random ARPACK start" source_path
            return nothing
        end
        seed, diagnostics = embed_state_n_to_nplus2(
            source_basis, source_state, basis;
            nf=workspace.nf,
            relative_sign=opt.cross_n_relative_sign,
            output_type=Float64,
            target_secd=[workspace.ne, 0, sector.q1, sector.q2, sector.parity],
            target_qnd=workspace.qnd,
        )
        @printf("  cross-N seed N=%d->%d: norm_before=%.6e absent=%d/%d\n",
            source_nm, workspace.nm,
            diagnostics.projected_norm_before_normalization,
            diagnostics.absent_from_target_sector, diagnostics.attempted)
        return seed
    catch err
        err isa InterruptException && rethrow()
        @warn "Cross-N seed construction failed; using random ARPACK start" source_nm target_nm=workspace.nm exception=(err, catch_backtrace())
        return nothing
    finally
        # build_workspace sets this package global; restore the target value
        # before target Hamiltonian/operator construction resumes.
        FuzzifiED.ObsNormRadSq = workspace.nm
    end
end

function run_sector(opt)
    # FuzzifiED uses OpenMP internally.  Its default is initialized from the
    # number of Julia threads, so set it explicitly when Julia itself is kept
    # single-threaded to avoid nested/thread-pool oversubscription.
    FuzzifiED.NumThreads = opt.num_th
    LinearAlgebra.BLAS.set_num_threads(1)
    workspace = build_workspace(
        opt.nm;
        sector_mode=opt.sector_mode,
        materialize_sectors=false,
        num_th=opt.num_th,
    )
    entries = flattened_sectors(workspace)
    if opt.list
        print_sector_manifest(workspace)
        return nothing
    end
    1 <= opt.sector_index <= length(entries) ||
        error("--sector-index must be in 1:$(length(entries)) for $(opt.sector_mode)")

    entry = entries[opt.sector_index]
    signature = worker_run_signature(workspace, opt)
    points = [(u1=u1, h1=h1) for u1 in opt.u_values for h1 in opt.h_values]
    pending = [
        index for index in eachindex(points)
        if opt.force || !checkpoint_complete(
            opt, index, points[index], entry, signature
        )
    ]
    if isempty(pending)
        @printf("sector %d: all %d point checkpoints already complete; nothing to do\n",
            opt.sector_index, length(points))
        return nothing
    end

    block, sector = entry.block, entry.sector
    @printf("N_orb=%d sector [%d/%d], block=%d q=(%d,%d) parity=%d ry=%+d, pending=%d/%d\n",
        opt.nm, opt.sector_index, length(entries), entry.block_index,
        sector.q1, sector.q2, sector.parity, sector.ry,
        length(pending), length(points))

    block_started = time()
    cfs = Confs(
        workspace.no,
        [workspace.ne, 0, block.q1, block.q2, block.parity],
        workspace.qnd,
        num_th=opt.num_th,
        disp_std=false,
    )
    @printf("  configurations=%d, construct=%.2fs\n", cfs.ncf, time() - block_started)
    basis = if workspace.sector_mode == :highest
        Basis(cfs, [sector.ry], [workspace.qnf[1]];
              num_th=opt.num_th, disp_std=false)
    else
        Basis(cfs, [sector.ry, sector.z1, sector.z2, sector.x], workspace.qnf;
              num_th=opt.num_th, disp_std=false)
    end
    dim = basis.dim
    @printf("  basis dimension=%d\n", dim)

    current_seed = dim > 0 ? initial_worker_seed(opt, workspace, basis, sector) : nothing

    for point_index in pending
        point = points[point_index]
        point_started = time()
        solver_seed = current_seed === nothing ? nothing : copy(current_seed)
        if solver_seed !== nothing && min(opt.nstates, dim - 2) > 1
            prepare_solver_seed!(
                solver_seed, workspace, sector, point, opt.seed_noise
            )
        end
        result = if dim > 0
            solve_sector_point_low_memory(
                workspace, basis, sector, point;
                nstates=opt.nstates,
                eig_tol=opt.eig_tol,
                ncv=opt.ncv,
                num_th=opt.num_th,
                initvec=solver_seed,
            )
        else
            (rows=NamedTuple[], ground_state=nothing)
        end
        raw = result.rows
        current_seed = result.ground_state
        if opt.save_ground && current_seed !== nothing
            write_canonical_ground_seed(
                worker_seed_path(opt, workspace, sector),
                workspace, sector, point, basis, current_seed,
            )
        end
        csv_path = point_csv_path(opt, point_index)
        done_path = point_done_path(opt, point_index)
        write_sector_part(csv_path, raw, opt, point_index, point)
        write_done_marker(
            done_path, csv_path, opt, point_index, point, entry, raw, signature
        )
        @printf("  point [%d/%d] U1=%.6f h1=%.6f: states=%d, %.2fs, checkpoint=%s\n",
            point_index, length(points), point.u1, point.h1,
            length(raw), time() - point_started, csv_path)
        GC.gc(false)
    end
    return nothing
end

function sector_main(args=ARGS)
    opt = parse_sector_cli(args)
    run_sector(opt)
end

abspath(PROGRAM_FILE) == abspath(@__FILE__) && sector_main()
