#!/usr/bin/env julia

# Cache-aware, blockwise N=10 DQCP K-dagger-K and projected phi-phi OPE.
# SCIENCE/RESOURCE INVARIANT: this file contains no eigensolver call and never
# includes the zero-cache worker.  All state vectors come from the exact,
# cross-directory SHA-256 cache index materialized below.

include(joinpath(@__DIR__, "..", "dqcp_k_projection", "dqcp_projected_ope.jl"))
include(joinpath(@__DIR__, "dqcp_kk_cache_contract_20260905.jl"))
using Serialization

function parse_bool_cached_20260905(name, raw)
    value = lowercase(strip(raw))
    value in ("true", "false") || error("--$name must be true or false")
    return value == "true"
end

function parse_cached_cli_20260905(args)
    opts = Dict(
        "nm" => "10", "u0" => "1.0", "v0" => "-0.9437",
        "cache-config" => "", "zero1-root" => "", "zero2-root" => "",
        "zero13-root" => "", "num-th" => "48", "k2-threshold" => "0.25",
        "include-gradient" => "false", "max-fit-condition" => "1e5",
        "outdir" => "",
    )
    for arg in args
        startswith(arg, "--") || error("unknown argument: $arg")
        pair = split(arg[3:end], '='; limit=2)
        length(pair) == 2 || error("use --name=value syntax: $arg")
        haskey(opts, pair[1]) || error("unknown option --$(pair[1])")
        opts[pair[1]] = pair[2]
    end
    all(!isempty(opts[name]) for name in (
        "cache-config", "zero1-root", "zero2-root", "zero13-root", "outdir",
    )) || error("cache config, three zero roots and outdir are required")
    result = (
        nm=parse(Int, opts["nm"]), u0=parse(Float64, opts["u0"]),
        v0=parse(Float64, opts["v0"]), cache_config=abspath(opts["cache-config"]),
        zero1_root=abspath(opts["zero1-root"]), zero2_root=abspath(opts["zero2-root"]),
        zero13_root=abspath(opts["zero13-root"]), num_th=parse(Int, opts["num-th"]),
        k2_threshold=parse(Float64, opts["k2-threshold"]),
        include_gradient=parse_bool_cached_20260905("include-gradient", opts["include-gradient"]),
        max_fit_condition=parse(Float64, opts["max-fit-condition"]),
        outdir=abspath(opts["outdir"]),
    )
    result.nm == 10 || error("cached production adapter requires --nm=10")
    result.u0 == 1.0 && result.v0 == -0.9437 || error("wrong N10 Hamiltonian")
    result.num_th == 48 || error("approved adapter requires --num-th=48")
    result.k2_threshold == 0.25 || error("baseline K2 threshold must be 0.25")
    !result.include_gradient || error("approved initial batch excludes the gradient candidate")
    result.max_fit_condition == 1e5 || error("approved fit-condition ceiling is 1e5")
    isdir(result.outdir) && !islink(result.outdir) || error("outdir must be a pre-created run root")
    return result
end

function atomic_write_cached_20260905(writer, path)
    ispath(path) && error("refusing to overwrite output: $path")
    temporary, io = mktemp(dirname(path); cleanup=false)
    try
        writer(io)
        flush(io)
        close(io)
        ispath(path) && error("output appeared concurrently: $path")
        mv(temporary, path; force=false)
    catch
        isopen(io) && close(io)
        ispath(temporary) && rm(temporary; force=true)
        rethrow()
    end
    return path
end

function write_rows_cached_20260905(path, rows)
    isempty(rows) && error("cannot write empty table: $path")
    columns = propertynames(first(rows))
    atomic_write_cached_20260905(path) do io
        println(io, join(columns, ','))
        for row in rows
            println(io, join((getproperty(row, column) for column in columns), ','))
        end
    end
end

function read_one_csv_row_cached_20260905(path)
    lines = readlines(path)
    length(lines) == 2 || error("expected one CSV row: $path")
    names = Symbol.(split(lines[1], ','))
    values = split(lines[2], ','; keepempty=true)
    length(names) == length(values) || error("malformed CSV: $path")
    return Dict(names .=> values)
end

function meta_dict_cached_20260905(path)
    result = Dict{String, String}()
    for line in readlines(path)
        pair = split(line, '='; limit=2)
        length(pair) == 2 || error("malformed metadata line in $path")
        haskey(result, pair[1]) && error("duplicate metadata key $(pair[1])")
        result[pair[1]] = pair[2]
    end
    return result
end

function manifest_dict_cached_20260905(path)
    result = Dict{String, String}()
    for line in readlines(path)
        pair = split(strip(line); limit=2)
        length(pair) == 2 || error("malformed SHA manifest: $path")
        hash, name = pair
        is_sha256_20260905(hash) || error("invalid SHA in $path")
        basename(name) == name || error("manifest path must be a basename")
        haskey(result, name) && error("duplicate manifest file $name")
        result[name] = hash
    end
    return result
end

function validate_zero_gate_cached_20260905(root, sector_index)
    parent = "/nfs/work/researcher/fuzzy_sphere_so5_dqcp_20260830/results"
    dirname(root) == parent || error("zero root is not a direct results child")
    occursin(r"^clusterseu_prod_20260905_kk_n10_zero_s(01|02|13)$", basename(root)) ||
        error("untrusted zero root name: $root")
    isdir(root) && !islink(root) || error("invalid zero root: $root")
    for name in ("VALIDATED", "SUCCESS", "sha256.txt", "launch.meta", "exit.meta")
        path = joinpath(root, name)
        isfile(path) && !islink(path) && filesize(path) > 0 || error("missing zero gate file $path")
    end
    read(joinpath(root, "VALIDATED"), String) == read(joinpath(root, "SUCCESS"), String) ||
        error("zero completion markers disagree")
    launch = meta_dict_cached_20260905(joinpath(root, "launch.meta"))
    exit_meta = meta_dict_cached_20260905(joinpath(root, "exit.meta"))
    launch["kind"] == "zero" && parse(Int, launch["sector"]) == sector_index ||
        error("zero launch identity mismatch")
    launch["nm"] == "10" || error("zero launch N mismatch")
    exit_meta["exit_code"] == "0" && exit_meta["validation_status"] == "PASS" ||
        error("zero predecessor did not validate")
    exit_meta["kind"] == "zero" && parse(Int, exit_meta["sector"]) == sector_index ||
        error("zero exit identity mismatch")
    manifest_path = joinpath(root, "sha256.txt")
    manifest_hash = sha256_file_20260905(manifest_path)
    success = meta_dict_cached_20260905(joinpath(root, "SUCCESS"))
    success["status"] == "PASS" && success["manifest_sha256"] == manifest_hash ||
        error("zero SUCCESS marker is not bound to sha256.txt")
    entries = manifest_dict_cached_20260905(manifest_path)
    state_file = "zero_sector_$(lpad(sector_index, 2, '0'))_states.jls"
    metadata_file = "zero_sector_$(lpad(sector_index, 2, '0')).csv"
    for file in keys(entries)
        sha256_file_20260905(joinpath(root, file)) == entries[file] ||
            error("zero manifest verification failed for $file")
    end
    haskey(entries, state_file) && haskey(entries, metadata_file) ||
        error("zero manifest lacks state or metadata output")
    return (
        schema_version=1, model_id=DQCP_KK_MODEL_ID_20260905, nm=10,
        cache_kind="zero", sector_index=sector_index,
        role=sector_index == 1 ? "singlet_source" : sector_index == 2 ?
            "singlet_target" : "phi00",
        root=root, state_file=state_file, state_sha256=entries[state_file],
        metadata_file=metadata_file, metadata_sha256=entries[metadata_file],
    )
end

function read_weight11_config_cached_20260905(path)
    isfile(path) && !islink(path) || error("invalid weight11 cache config")
    lines = readlines(path)
    length(lines) == 9 || error("weight11 cache config must have header plus eight rows")
    Tuple(split_tsv_line_20260905(lines[1])) == DQCP_CACHE_INDEX_COLUMNS_20260905 ||
        error("weight11 cache header mismatch")
    rows = NamedTuple[]
    for line in lines[2:end]
        values = split_tsv_line_20260905(line)
        length(values) == length(DQCP_CACHE_INDEX_COLUMNS_20260905) || error("malformed weight11 row")
        dict = Dict(Symbol(name) => value for (name, value) in zip(DQCP_CACHE_INDEX_COLUMNS_20260905, values))
        parse(Int, dict[:schema_version]) == 1 || error("wrong weight11 schema")
        dict[:model_id] == DQCP_KK_MODEL_ID_20260905 || error("wrong weight11 model")
        parse(Int, dict[:nm]) == 10 && dict[:cache_kind] == "weight11" || error("wrong weight11 identity")
        index = parse(Int, dict[:sector_index])
        weight11_sector_labels_20260905(index)
        root = normpath(dict[:root])
        isabspath(root) && isdir(root) && !islink(root) || error("invalid weight11 root: $root")
        state_path = normpath(joinpath(root, dict[:state_file]))
        metadata_path = normpath(joinpath(root, dict[:metadata_file]))
        dirname(state_path) == root && dirname(metadata_path) == root || error("weight11 files must be direct children")
        sha256_file_20260905(state_path) == dict[:state_sha256] || error("weight11 state hash mismatch sector $index")
        sha256_file_20260905(metadata_path) == dict[:metadata_sha256] || error("weight11 metadata hash mismatch sector $index")
        push!(rows, (
            schema_version=1, model_id=dict[:model_id], nm=10, cache_kind="weight11",
            sector_index=index, role=dict[:role], root=root,
            state_file=dict[:state_file], state_sha256=dict[:state_sha256],
            metadata_file=dict[:metadata_file], metadata_sha256=dict[:metadata_sha256],
        ))
    end
    sort([row.sector_index for row in rows]) == collect(1:8) || error("weight11 sector set is not 1:8")
    return sort(rows; by=row -> row.sector_index)
end

function write_resolved_index_cached_20260905(opt)
    rows = read_weight11_config_cached_20260905(opt.cache_config)
    append!(rows, [
        validate_zero_gate_cached_20260905(opt.zero1_root, 1),
        validate_zero_gate_cached_20260905(opt.zero2_root, 2),
        validate_zero_gate_cached_20260905(opt.zero13_root, 13),
    ])
    sort!(rows; by=row -> (row.cache_kind, row.sector_index))
    path = joinpath(opt.outdir, "cache_index.tsv")
    atomic_write_cached_20260905(path) do io
        println(io, join(DQCP_CACHE_INDEX_COLUMNS_20260905, '\t'))
        for row in rows
            println(io, join((getproperty(row, Symbol(name)) for name in DQCP_CACHE_INDEX_COLUMNS_20260905), '\t'))
        end
    end
    return path
end

function normalize_level_cached_20260905(level)
    state_index = hasproperty(level, :state_index) ? level.state_index : level.index
    return (
        index=state_index,
        state_index=state_index,
        energy=Float64(level.energy),
        ell=Int(level.ell),
        l2=Float64(level.l2),
        c2=Float64(level.c2),
        h_residual=Float64(level.h_residual),
        state=level.state,
    )
end

function expected_cache_role_cached_20260905(kind, sector_index)
    if kind == "zero"
        return Dict(1 => "singlet_source", 2 => "singlet_target", 13 => "phi00")[sector_index]
    end
    return Dict(
        1 => "tensor_source", 2 => "tensor_target_current",
        3 => "indexed_unused_initial_scope", 4 => "indexed_unused_initial_scope",
        5 => "indexed_unused_initial_scope", 6 => "indexed_unused_initial_scope",
        7 => "phi_source", 8 => "phi_target",
    )[sector_index]
end

function validate_payload_pair_cached_20260905(record)
    record.role == expected_cache_role_cached_20260905(record.cache_kind, record.sector_index) ||
        error("cache role is not approved for $(record.cache_kind) sector $(record.sector_index)")
    full = open(deserialize, record.state_path)
    if record.cache_kind == "zero"
        full.schema_version == 1 && full.model_id == DQCP_KK_MODEL_ID_20260905 || error("zero payload identity mismatch")
        full.cache_kind == "zero" && full.nm == 10 && full.nf == 4 && full.ne == 20 || error("zero payload model mismatch")
        full.u0 == 1.0 && full.v0 == -0.9437 || error("zero payload Hamiltonian mismatch")
        full.sector_index == record.sector_index || error("zero payload sector mismatch")
        full.sector == zero_sector_labels_20260905(record.sector_index) || error("zero payload labels mismatch")
        full.state_count == 50 && length(full.levels) == 50 || error("zero payload count mismatch")
        metadata = read_one_csv_row_cached_20260905(record.metadata_path)
        required_metadata = (
            :nm, :nf, :ne, :u0, :v0, :sector_index, :particle_hole,
            :cartan_x1, :cartan_x2, :exchange_x, :rotation_y, :basis_dim,
            :state_count, :max_h_residual, :max_state_norm_error, :states_file,
        )
        all(haskey(metadata, field) for field in required_metadata) || error("zero metadata fields are incomplete")
        parse(Int, metadata[:nm]) == 10 && parse(Int, metadata[:nf]) == 4 &&
            parse(Int, metadata[:ne]) == 20 && parse(Int, metadata[:sector_index]) == record.sector_index ||
            error("zero metadata identity mismatch")
        parse(Float64, metadata[:u0]) == 1.0 && parse(Float64, metadata[:v0]) == -0.9437 ||
            error("zero metadata Hamiltonian mismatch")
        labels = zero_sector_labels_20260905(record.sector_index)
        (parse(Int, metadata[:particle_hole]), parse(Int, metadata[:cartan_x1]),
         parse(Int, metadata[:cartan_x2]), parse(Int, metadata[:exchange_x]),
         parse(Int, metadata[:rotation_y])) == Tuple(values(labels)) || error("zero metadata labels mismatch")
        parse(Int, metadata[:basis_dim]) == full.basis_dim && parse(Int, metadata[:state_count]) == 50 ||
            error("zero metadata schema mismatch")
        metadata[:states_file] == record.state_file || error("zero metadata states_file mismatch")
        metadata_residual = parse(Float64, metadata[:max_h_residual])
        metadata_norm_error = parse(Float64, metadata[:max_state_norm_error])
        isfinite(metadata_residual) && 0 <= metadata_residual <= 5e-7 ||
            error("zero metadata residual gate failed")
        isfinite(metadata_norm_error) && 0 <= metadata_norm_error <= 1e-8 ||
            error("zero metadata norm gate failed")
        isapprox(metadata_residual, full.max_h_residual; atol=1e-14, rtol=1e-10) ||
            error("zero metadata/full residual diagnostic mismatch")
        isapprox(metadata_norm_error, full.max_state_norm_error; atol=1e-14, rtol=1e-10) ||
            error("zero metadata/full norm diagnostic mismatch")
    else
        compact = open(deserialize, record.metadata_path)
        full.nm == 10 && compact.nm == 10 || error("weight11 N mismatch")
        full.u0 == 1.0 && compact.u0 == 1.0 && full.v0 == -0.9437 && compact.v0 == -0.9437 ||
            error("weight11 Hamiltonian mismatch")
        full.sector_index == record.sector_index && compact.sector_index == record.sector_index ||
            error("weight11 sector mismatch")
        expected = weight11_sector_labels_20260905(record.sector_index)
        full.sector == expected && compact.sector == expected || error("weight11 labels mismatch")
        full.basis_dim == compact.basis_dim || error("weight11 basis dimension mismatch")
        length(full.levels) == 50 && compact.ncv == 110 && compact.h_nnz > 0 ||
            error("weight11 cache state-count/Krylov/operator schema mismatch")
        by_index = Dict(level.state_index => level for level in full.levels)
        length(by_index) == length(full.levels) || error("duplicate full state_index")
        for level in full.levels
            level.operator_id == "nm10_w11_s$(record.sector_index)_k$(level.state_index)" ||
                error("full cached level operator/state identity mismatch")
        end
        candidate_indices = [candidate.state_index for candidate in compact.candidates]
        length(unique(candidate_indices)) == length(candidate_indices) || error("duplicate compact candidate state_index")
        for candidate in compact.candidates
            candidate.target in ("phi", "current", "tensor") || error("invalid compact candidate target")
            haskey(by_index, candidate.state_index) || error("compact candidate absent from full states")
            level = by_index[candidate.state_index]
            level.energy == candidate.energy && level.ell == candidate.ell &&
                level.l2 == candidate.l2 && level.c2 == candidate.c2 &&
                level.h_residual == candidate.h_residual ||
                error("compact/full candidate labels differ")
            relative_agreement_20260905(norm(level.state - candidate.state), 0.0) <= 1e-12 ||
                error("compact/full candidate state identity differs")
        end
    end
    levels = normalize_level_cached_20260905.(full.levels)
    indices = [level.state_index for level in levels]
    sort(indices) == collect(1:length(levels)) && length(unique(indices)) == length(indices) ||
        error("full cache state_index is not unique contiguous 1:n")
    issorted(level.energy for level in levels) || error("full cache energies are not sorted")
    all(level -> length(level.state) == full.basis_dim, levels) || error("cached vector dimension mismatch")
    all(level -> isfinite(level.energy) && isfinite(level.l2) && isfinite(level.c2) &&
        isfinite(level.h_residual) && 0 <= level.h_residual <= 5e-7 &&
        all(isfinite, level.state), levels) || error("nonfinite/invalid cached level")
    maximum(level.h_residual for level in levels) <= 5e-7 || error("cached absolute H residual gate failed")
    maximum(abs(norm(level.state) - 1) for level in levels) <= 1e-8 || error("cached state norm gate failed")
    return full, levels
end

function validate_all_cache_payloads_cached_20260905(records)
    rows = NamedTuple[]
    for record in records
        full, levels = validate_payload_pair_cached_20260905(record)
        push!(rows, (
            model_id=record.model_id, nm=record.nm, cache_kind=record.cache_kind,
            sector_index=record.sector_index, role=record.role, root=record.root,
            state_file=record.state_file, state_sha256=record.state_sha256,
            metadata_file=record.metadata_file, metadata_sha256=record.metadata_sha256,
            basis_dim=full.basis_dim, state_count=length(levels),
            max_h_residual=maximum(level.h_residual for level in levels),
            max_state_norm_error=maximum(abs(norm(level.state) - 1) for level in levels),
            payload_status="hash_schema_state_identity_validated",
        ))
        full = nothing
        levels = nothing
        GC.gc(true)
    end
    return rows
end

function load_levels_cached_20260905(records, kind, sector_index)
    record = cache_record_20260905(records, kind, sector_index)
    full, levels = validate_payload_pair_cached_20260905(record)
    return levels, full.basis_dim
end

function make_zero_basis_cached_20260905(cfs00, qnf00, sector_index)
    return Basis(cfs00, zero_basis_labels_20260905(sector_index), qnf00)
end

function make_weight11_basis_cached_20260905(cfs11, qnf11, sector_index)
    return Basis(cfs11, weight11_basis_labels_20260905(sector_index), qnf11)
end

function assert_basis_cached_20260905(basis, basis_dim, levels, label)
    basis.dim == basis_dim || error("$label reconstructed basis dimension mismatch")
    all(level -> length(level.state) == basis.dim, levels) || error("$label vector/basis mismatch")
end

function selected_orthogonality_cached_20260905(levels; ell, c2)
    selected = filter(level -> level.ell == ell && near(level.c2, c2), levels)
    isempty(selected) && error("empty selected orthogonality set ell=$ell c2=$c2")
    gram = Matrix{ComplexF64}(undef, length(selected), length(selected))
    for i in eachindex(selected), j in eachindex(selected)
        gram[i, j] = selected[i].state' * selected[j].state
    end
    return norm(gram - I)
end

function scalar_k2_analysis_cached_20260905(
    terms, source_sector, target_sector, source_levels, target_levels, c2,
    primary_count; threshold=0.25, channel="",
)
    kk_wigner_eckart_factor_20260905(0) == 3.0 || error("scalar Wigner--Eckart convention changed")
    target_ceiling = maximum(level.energy for level in target_levels)
    scalars_all = sort(filter(level -> level.ell == 0 && near(level.c2, c2), source_levels); by=level -> level.energy)
    scalars = filter(level -> level.energy < target_ceiling - 1e-8, scalars_all)
    vectors = sort(filter(level -> level.ell == 1 && near(level.c2, c2), target_levels); by=level -> level.energy)
    length(scalars) >= primary_count || error("$channel has too few scalar states")
    isempty(vectors) && error("$channel has no vector targets")
    operator = Operator(source_sector.basis, target_sector.basis, terms; red_q=1)
    lambda = Matrix{ComplexF64}(undef, length(vectors), length(scalars))
    for j in eachindex(scalars)
        image = operator * scalars[j].state
        for i in eachindex(vectors)
            lambda[i, j] = vectors[i].energy < scalars[j].energy - 1e-10 ? vectors[i].state' * image : 0
        end
    end
    audit = scalar_kk_matrix_20260905(lambda)
    decomposition = eigen(Hermitian(audit.matrix))
    order = sortperm(real.(decomposition.values))
    values = real.(decomposition.values[order])
    eigenvectors = decomposition.vectors[:, order]
    threshold_count = count(value -> value <= threshold, values)
    threshold_count >= primary_count || error("$channel baseline primary-count gate failed")
    keep_count = min(max(threshold_count, primary_count), length(scalars))
    q = eigenvectors[:, 1:keep_count]
    hdiag = Diagonal([level.energy for level in scalars])
    hdecomp = eigen(Hermitian(q' * hdiag * q))
    horder = sortperm(real.(hdecomp.values))
    coefficients = q * hdecomp.vectors[:, horder]
    projected = [begin
        coeff = coefficients[:, i]
        energy = real(hdecomp.values[horder[i]])
        energy2 = real(coeff' * hdiag * hdiag * coeff)
        (
            index=i, energy=energy, energy_variance=max(energy2 - energy^2, 0.0),
            k2=real(coeff' * audit.matrix * coeff),
            dominant_raw_index=argmax(abs2.(coeff)),
            dominant_raw_weight=maximum(abs2.(coeff)), coefficients=coeff,
        )
    end for i in 1:keep_count]
    rows = NamedTuple[]
    for i in eachindex(values)
        coeff = eigenvectors[:, i]
        energy = real(coeff' * hdiag * coeff)
        energy2 = real(coeff' * hdiag * hdiag * coeff)
        dominant = maximum(abs2.(coeff))
        classification = values[i] <= threshold ? (dominant >= 0.8 ? "primary_supported" : "mixed") : "descendant_dominated"
        push!(rows, (
            model_id=MODEL_ID, channel=channel, c2=c2, mode_index=i, k2=values[i],
            energy=energy, energy_variance=max(energy2 - energy^2, 0.0),
            dominant_raw_index=argmax(abs2.(coeff)), dominant_raw_weight=dominant,
            raw_mixing_magnitude=join(abs2.(coeff), ';'),
            raw_mixing_real=join(real.(coeff), ';'), raw_mixing_imag=join(imag.(coeff), ';'),
            below_threshold=values[i] <= threshold, classification=classification,
        ))
    end
    sensitivity = [(
        model_id=MODEL_ID, nm=10, channel=channel, threshold=t,
        count_below=count(value -> value <= t, values), required_primary_count=primary_count,
        baseline=t == threshold,
        threshold_sensitive=length(unique([count(value -> value <= u, values) for u in (0.125, 0.25, 0.5)])) > 1,
        closure_margin=target_ceiling - maximum(level.energy for level in scalars),
        closure_status="retained_target_window_positive",
    ) for t in (0.125, 0.25, 0.5)]
    return (
        rows=rows, sensitivity=sensitivity, projected=projected, scalar_levels=scalars,
        k2_matrix=audit.matrix, retained_projector=q * q', threshold_count=threshold_count,
        keep_count=keep_count, accepted=true, kept_max=values[keep_count],
        discarded_min=keep_count < length(values) ? values[keep_count + 1] : Inf,
        scalar_count=length(scalars), vector_count=length(vectors),
        target_ceiling=target_ceiling,
        closure_margin=target_ceiling - maximum(level.energy for level in scalars),
        hermiticity_error=audit.hermiticity_error,
        minimum_eigenvalue=audit.minimum_eigenvalue,
    )
end

function slim_modes_cached_20260905(projection, materialized)
    return [(
        mode_index=mode.index, energy=mode.energy, energy_variance=mode.energy_variance,
        k2=mode.k2, dominant_raw_index=mode.dominant_raw_index,
        dominant_raw_weight=mode.dominant_raw_weight,
        raw_state_indices=[level.state_index for level in projection.scalar_levels],
        coefficients=ComplexF64.(materialized[i].coefficients),
    ) for (i, mode) in enumerate(projection.projected)]
end

function project_channel_cached_20260905(
    records, kind, cfs, qnf, source_index, target_index, c2, primary_count,
    selected_terms, channel,
)
    kind in ("zero", "weight11") || error("invalid channel cache kind")
    source_levels, source_dim = load_levels_cached_20260905(records, kind, source_index)
    target_levels, target_dim = load_levels_cached_20260905(records, kind, target_index)
    source_basis = kind == "zero" ? make_zero_basis_cached_20260905(cfs, qnf, source_index) :
        make_weight11_basis_cached_20260905(cfs, qnf, source_index)
    target_basis = kind == "zero" ? make_zero_basis_cached_20260905(cfs, qnf, target_index) :
        make_weight11_basis_cached_20260905(cfs, qnf, target_index)
    assert_basis_cached_20260905(source_basis, source_dim, source_levels, "$channel source")
    assert_basis_cached_20260905(target_basis, target_dim, target_levels, "$channel target")
    projection = scalar_k2_analysis_cached_20260905(
        selected_terms, (basis=source_basis,), (basis=target_basis,), source_levels,
        target_levels, c2, primary_count; threshold=0.25, channel=channel,
    )
    diagnostics = projection_diagnostics(projection)
    materialized = [materialize_projected_state(projection, index) for index in 1:length(projection.projected)]
    return (
        modes=slim_modes_cached_20260905(projection, materialized), materialized=materialized,
        rows=projection.rows, sensitivity=projection.sensitivity,
        projection_diagnostics=diagnostics,
        hermiticity_error=projection.hermiticity_error,
        minimum_eigenvalue=projection.minimum_eigenvalue,
        closure_margin=projection.closure_margin,
        kept_max=projection.kept_max, discarded_min=projection.discarded_min,
        source_levels=source_levels, target_levels=target_levels,
        source_basis=source_basis, target_basis=target_basis,
    )
end

function raw_levels_for_mode_cached_20260905(levels, mode)
    by_index = Dict(level.state_index => level for level in levels)
    all(haskey(by_index, index) for index in mode.raw_state_indices) || error("projection raw index absent from cache")
    return [by_index[index] for index in mode.raw_state_indices]
end

function transform_audits_cached_20260905(
    operators, phi00, singlet_levels, singlet_modes, singlet_states,
    phi_levels, phi_modes, phi_state, tensor_levels, tensor_modes, tensor_states,
    current,
)
    vacuum_coeff = singlet_modes[1].coefficients
    singlet_coeff = singlet_modes[2].coefficients
    phi_coeff = phi_modes[1].coefficients
    tensor_coeff = tensor_modes[1].coefficients
    tprime_coeff = tensor_modes[2].coefficients

    even_amplitudes = ComplexF64[
        phi00.state' * operators.even_to_phi00 * level.state for level in singlet_levels
    ]
    normalization_direct = phi00.state' * operators.even_to_phi00 * singlet_states[1].state
    singlet_direct = phi00.state' * operators.even_to_phi00 * singlet_states[2].state
    normalization_transformed = sum(vacuum_coeff .* even_amplitudes)
    singlet_transformed = sum(singlet_coeff .* even_amplitudes)

    current_amplitudes = ComplexF64[
        level.state' * operators.current_to_phi * current.state for level in phi_levels
    ]
    current_direct = phi_state.state' * operators.current_to_phi * current.state
    current_transformed = sum(conj.(phi_coeff) .* current_amplitudes)

    tensor_matrix = Matrix{ComplexF64}(undef, length(phi_levels), length(tensor_levels))
    for i in eachindex(phi_levels), j in eachindex(tensor_levels)
        tensor_matrix[i, j] = phi_levels[i].state' * operators.tensor_to_phi * tensor_levels[j].state
    end
    tensor_direct = phi_state.state' * operators.tensor_to_phi * tensor_states[1].state
    tprime_direct = phi_state.state' * operators.tensor_to_phi * tensor_states[2].state
    tensor_transformed = transformed_bilinear_20260905(phi_coeff, tensor_matrix, tensor_coeff)
    tprime_transformed = transformed_bilinear_20260905(phi_coeff, tensor_matrix, tprime_coeff)
    errors = (
        normalization=relative_agreement_20260905(normalization_direct, normalization_transformed),
        singlet=relative_agreement_20260905(singlet_direct, singlet_transformed),
        current=relative_agreement_20260905(current_direct, current_transformed),
        tensor=relative_agreement_20260905(tensor_direct, tensor_transformed),
        tprime=relative_agreement_20260905(tprime_direct, tprime_transformed),
    )
    maximum(values(errors)) <= 1e-10 || error("direct/coefficient-transformed OPE contraction gate failed")
    return (
        errors=errors,
        normalization_direct=normalization_direct,
        normalization_transformed=normalization_transformed,
        singlet_direct=singlet_direct,
        current_direct=current_direct,
        tensor_direct=tensor_direct,
        tprime_direct=tprime_direct,
        tprime_transformed=tprime_transformed,
    )
end

function cached_projected_ope_main_20260905(args=ARGS)
    started = time_ns()
    opt = parse_cached_cli_20260905(args)
    FuzzifiED.NumThreads = opt.num_th
    index_path = write_resolved_index_cached_20260905(opt)
    records = read_cache_index_20260905(index_path; verify_hashes=false)
    cache_validation = validate_all_cache_payloads_cached_20260905(records)
    write_rows_cached_20260905(joinpath(opt.outdir, "cache_validation.csv"), cache_validation)

    spec = dqcp_model_spec(opt.nm, opt.u0, opt.v0)
    assert_dqcp_model(spec)
    qnd = dqcp_qnd(opt.nm)
    qnf00 = dqcp_qnf(opt.nm)
    qnf11 = qnf00[[1, 4, 5]]
    cfs00 = Confs(spec.nm * spec.nf, [spec.ne, 0, 0, 0], qnd)
    cfs11 = Confs(spec.nm * spec.nf, [spec.ne, 0, 1, 1], qnd)

    zero_source, zero_source_dim = load_levels_cached_20260905(records, "zero", 1)
    zero_target, zero_target_dim = load_levels_cached_20260905(records, "zero", 2)
    basis_zero_source = make_zero_basis_cached_20260905(cfs00, qnf00, 1)
    basis_zero_target = make_zero_basis_cached_20260905(cfs00, qnf00, 2)
    assert_basis_cached_20260905(basis_zero_source, zero_source_dim, zero_source, "singlet source")
    assert_basis_cached_20260905(basis_zero_target, zero_target_dim, zero_target, "singlet target")
    vacuum = pick(zero_source, 0, 0; index=1, label="vacuum")
    singlet = pick(zero_source, 0, 0; index=2, label="S")
    stress = pick(zero_source, 2, 0; index=1, label="stress")

    tensor_target_probe, tensor_target_dim = load_levels_cached_20260905(records, "weight11", 2)
    basis_tensor_target_probe = make_weight11_basis_cached_20260905(cfs11, qnf11, 2)
    assert_basis_cached_20260905(basis_tensor_target_probe, tensor_target_dim, tensor_target_probe, "current target")
    current_probe = pick(tensor_target_probe, 1, 3; index=1, label="current")
    alpha = 2 / (current_probe.energy - vacuum.energy)
    delta_s = alpha * (singlet.energy - vacuum.energy)
    dsinglet, dsinglet_mismatch = pick_nearest_dimension(
        zero_target, 1, 0, vacuum.energy, alpha, delta_s + 1; label="partial S",
    )
    tensor_target_probe = nothing
    basis_tensor_target_probe = nothing
    GC.gc(true)

    candidates = dqcp_local_generator_candidates(spec; include_gradient=false)
    den_match = affine_operator_match(
        candidates.integrals[1], GetDenIntTerms(spec.nm, spec.nf, [1.0]),
        basis_zero_source; num_th=opt.num_th, seed=20260901,
    )
    pair_match = affine_operator_match(
        candidates.integrals[2], GetPairIntTerms(spec.nm, spec.nf, [1.0], spec.omega),
        basis_zero_source; num_th=opt.num_th, seed=20260902,
    )
    max(den_match.relative_residual, pair_match.relative_residual) <= 1e-8 ||
        error("local Hamiltonian-density match failed")
    raw_terms = SimplifyTerms(
        spec.u0 * den_match.scale * candidates.components[1] +
        spec.v0 * pair_match.scale * candidates.components[2],
    )
    raw_terms = normalize_generator(
        raw_terms, (basis=basis_zero_source,), (basis=basis_zero_target,),
        singlet, dsinglet, delta_s,
    )
    improved_terms, coefficients, fit = fit_generator(
        candidates.components, (basis=basis_zero_source,), (basis=basis_zero_target,),
        vacuum, singlet, dsinglet, delta_s,
    )
    raw_s = action_metrics(raw_terms, (basis=basis_zero_source,), (basis=basis_zero_target,), singlet, dsinglet, delta_s)
    improved_s = action_metrics(improved_terms, (basis=basis_zero_source,), (basis=basis_zero_target,), singlet, dsinglet, delta_s)
    raw_vacuum_leakage = vacuum_leakage(raw_terms, (basis=basis_zero_source,), (basis=basis_zero_target,), vacuum)
    improved_vacuum_leakage = vacuum_leakage(improved_terms, (basis=basis_zero_source,), (basis=basis_zero_target,), vacuum)

    phi_source_hold, phi_source_dim = load_levels_cached_20260905(records, "weight11", 7)
    phi_target_hold, phi_target_dim = load_levels_cached_20260905(records, "weight11", 8)
    basis_phi_source_hold = make_weight11_basis_cached_20260905(cfs11, qnf11, 7)
    basis_phi_target_hold = make_weight11_basis_cached_20260905(cfs11, qnf11, 8)
    assert_basis_cached_20260905(basis_phi_source_hold, phi_source_dim, phi_source_hold, "phi source")
    assert_basis_cached_20260905(basis_phi_target_hold, phi_target_dim, phi_target_hold, "phi target")
    phi_hold = pick(phi_source_hold, 0, 2; index=1, label="phi")
    dphi_hold = pick(phi_target_hold, 1, 2; index=1, label="partial phi")
    delta_phi = alpha * (phi_hold.energy - vacuum.energy)
    raw_phi_metrics = action_metrics(raw_terms, (basis=basis_phi_source_hold,), (basis=basis_phi_target_hold,), phi_hold, dphi_hold, delta_phi)
    improved_phi_metrics = action_metrics(improved_terms, (basis=basis_phi_source_hold,), (basis=basis_phi_target_hold,), phi_hold, dphi_hold, delta_phi)
    phi_source_hold = nothing; phi_target_hold = nothing
    basis_phi_source_hold = nothing; basis_phi_target_hold = nothing
    GC.gc(true)

    tensor_source_hold, tensor_source_dim = load_levels_cached_20260905(records, "weight11", 1)
    tensor_target_hold, tensor_target_dim = load_levels_cached_20260905(records, "weight11", 2)
    basis_tensor_source_hold = make_weight11_basis_cached_20260905(cfs11, qnf11, 1)
    basis_tensor_target_hold = make_weight11_basis_cached_20260905(cfs11, qnf11, 2)
    assert_basis_cached_20260905(basis_tensor_source_hold, tensor_source_dim, tensor_source_hold, "tensor source")
    assert_basis_cached_20260905(basis_tensor_target_hold, tensor_target_dim, tensor_target_hold, "tensor target")
    tensor_hold = pick(tensor_source_hold, 0, 5; index=1, label="T")
    dtensor_hold = pick(tensor_target_hold, 1, 5; index=1, label="partial T")
    delta_tensor = alpha * (tensor_hold.energy - vacuum.energy)
    raw_tensor_metrics = action_metrics(raw_terms, (basis=basis_tensor_source_hold,), (basis=basis_tensor_target_hold,), tensor_hold, dtensor_hold, delta_tensor)
    improved_tensor_metrics = action_metrics(improved_terms, (basis=basis_tensor_source_hold,), (basis=basis_tensor_target_hold,), tensor_hold, dtensor_hold, delta_tensor)
    holdout_gate = improved_phi_metrics.fidelity >= 0.9 && improved_tensor_metrics.fidelity >= 0.9
    nonregression_gate = improved_vacuum_leakage <= raw_vacuum_leakage * (1 + 1e-8)
    condition_gate = fit.gram_condition <= opt.max_fit_condition
    use_fitted = fit.accepted && holdout_gate && nonregression_gate && condition_gate
    use_fitted || error("independently refitted N10 generator failed acceptance gates")
    selected_terms = improved_terms
    tensor_source_hold = nothing; tensor_target_hold = nothing
    basis_tensor_source_hold = nothing; basis_tensor_target_hold = nothing
    GC.gc(true)

    zero_source = nothing; zero_target = nothing
    GC.gc(true)
    singlet_projection = project_channel_cached_20260905(
        records, "zero", cfs00, qnf00, 1, 2, 0.0, 2, selected_terms, "singlet_1",
    )
    length(singlet_projection.materialized) >= 2 || error("singlet projection lacks S")
    singlet_modes = singlet_projection.modes
    singlet_states = singlet_projection.materialized[1:2]
    singlet_raw_levels = raw_levels_for_mode_cached_20260905(singlet_projection.source_levels, singlet_modes[1])
    k2_rows_s = singlet_projection.rows; sensitivity_s = singlet_projection.sensitivity
    diag_s = singlet_projection.projection_diagnostics
    herm_s = singlet_projection.hermiticity_error; mineig_s = singlet_projection.minimum_eigenvalue
    closure_s = singlet_projection.closure_margin; kept_s = singlet_projection.kept_max; discarded_s = singlet_projection.discarded_min
    singlet_projection = nothing
    GC.gc(true)

    phi_projection = project_channel_cached_20260905(
        records, "weight11", cfs11, qnf11, 7, 8, 2.0, 1, selected_terms, "vector_5",
    )
    phi_modes = phi_projection.modes
    phi_projected = phi_projection.materialized[1]
    raw_phi = pick(phi_projection.source_levels, 0, 2; index=1, label="raw phi")
    phi_raw_levels = raw_levels_for_mode_cached_20260905(phi_projection.source_levels, phi_modes[1])
    k2_rows_p = phi_projection.rows; sensitivity_p = phi_projection.sensitivity
    diag_p = phi_projection.projection_diagnostics
    herm_p = phi_projection.hermiticity_error; mineig_p = phi_projection.minimum_eigenvalue
    closure_p = phi_projection.closure_margin; kept_p = phi_projection.kept_max; discarded_p = phi_projection.discarded_min
    phi_projection = nothing
    GC.gc(true)

    tensor_projection = project_channel_cached_20260905(
        records, "weight11", cfs11, qnf11, 1, 2, 5.0, 1, selected_terms, "tensor_14",
    )
    length(tensor_projection.materialized) >= 2 || error("tensor projection lacks Tprime")
    tensor_modes = tensor_projection.modes
    tensor_states = tensor_projection.materialized[1:2]
    raw_tensor = pick(tensor_projection.source_levels, 0, 5; index=1, label="raw T")
    current = pick(tensor_projection.target_levels, 1, 3; index=1, label="current")
    tensor_raw_levels = raw_levels_for_mode_cached_20260905(tensor_projection.source_levels, tensor_modes[1])
    k2_rows_t = tensor_projection.rows; sensitivity_t = tensor_projection.sensitivity
    diag_t = tensor_projection.projection_diagnostics
    herm_t = tensor_projection.hermiticity_error; mineig_t = tensor_projection.minimum_eigenvalue
    closure_t = tensor_projection.closure_margin; kept_t = tensor_projection.kept_max; discarded_t = tensor_projection.discarded_min
    tensor_projection = nothing
    GC.gc(true)

    phi00_levels, phi00_dim = load_levels_cached_20260905(records, "zero", 13)
    phi00_basis = make_zero_basis_cached_20260905(cfs00, qnf00, 13)
    assert_basis_cached_20260905(phi00_basis, phi00_dim, phi00_levels, "phi00")
    phi00 = pick(phi00_levels, 0, 2; index=1, label="phi00")
    basis_zero_source = make_zero_basis_cached_20260905(cfs00, qnf00, 1)
    basis_phi_source = make_weight11_basis_cached_20260905(cfs11, qnf11, 7)
    basis_tensor_source = make_weight11_basis_cached_20260905(cfs11, qnf11, 1)
    basis_tensor_target = make_weight11_basis_cached_20260905(cfs11, qnf11, 2)
    context = (workspace=(sectors=(
        singlet_source=(basis=basis_zero_source,), phi_source=(basis=basis_phi_source,),
        tensor_source=(basis=basis_tensor_source,), tensor_target=(basis=basis_tensor_target,),
    ),),)
    operators = density_ope_operators(context, phi00_basis, opt.nm)
    raw_ope = measure_standard_ope(operators, phi00, vacuum, singlet, raw_phi, current, raw_tensor, stress)
    projected_ope = measure_standard_ope(
        operators, phi00, singlet_states[1], singlet_states[2], phi_projected,
        current, tensor_states[1], stress,
    )
    transform = transform_audits_cached_20260905(
        operators, phi00, singlet_raw_levels, singlet_modes, singlet_states,
        phi_raw_levels, phi_modes, phi_projected, tensor_raw_levels,
        tensor_modes, tensor_states, current,
    )
    tprime_backward = tensor_states[2].state' * operators.phi_to_tensor * phi_projected.state
    f_tprime = sqrt(2) * abs(transform.tprime_direct / projected_ope.normalization)
    f_tprime_back = sqrt(2) * abs(tprime_backward / projected_ope.normalization_back)
    tprime_conjugacy = abs(f_tprime - f_tprime_back)
    max_ope_conjugacy = max(raw_ope.conjugacy_error, projected_ope.conjugacy_error, tprime_conjugacy)
    max_ope_conjugacy <= 1e-8 || error("projected OPE conjugacy gate failed")
    raw_tprime_amplitudes = ComplexF64[
        raw_phi.state' * operators.tensor_to_phi * level.state for level in tensor_raw_levels
    ]
    tprime_order = sortperm(abs2.(tensor_modes[2].coefficients); rev=true)
    length(tprime_order) >= 2 || error("Tprime needs two raw tensor partners")
    raw_tprime_candidate = sqrt(2) * abs(raw_tprime_amplitudes[tprime_order[1]] / raw_ope.normalization)
    raw_tprime_partner = sqrt(2) * abs(raw_tprime_amplitudes[tprime_order[2]] / raw_ope.normalization)

    max_projection_norm_error = maximum(abs(materialized.state_norm_before - 1) for materialized in vcat(singlet_states, [phi_projected], tensor_states))
    max_projection_phase_imaginary_fraction = maximum(materialized.phase_imaginary_fraction for materialized in vcat(singlet_states, [phi_projected], tensor_states))
    max_projection_orthogonality_error = maximum((diag_s.orthogonality_error, diag_p.orthogonality_error, diag_t.orthogonality_error))
    max_k2_subspace_residual = maximum((diag_s.k2_subspace_residual, diag_p.k2_subspace_residual, diag_t.k2_subspace_residual))
    max_direct_transform = maximum(values(transform.errors))
    max_projection_norm_error <= 1e-10 || error("projection norm gate failed")
    max_projection_phase_imaginary_fraction <= 1e-10 || error("projection phase gate failed")
    max_projection_orthogonality_error <= 1e-10 || error("projection orthogonality gate failed")
    max_k2_subspace_residual <= 1e-10 || error("K2 retained-subspace gate failed")

    projection_artifact = (
        schema_version=1, model_id=MODEL_ID, nm=10,
        cache_index_sha256=sha256_file_20260905(index_path),
        scalar_wigner_eckart_factor=3.0,
        channels=(singlet=singlet_modes, vector=phi_modes, tensor=tensor_modes),
        phase_semantics="complex coefficients retained after one global materialization phase; signs are not squared",
    )
    atomic_write_cached_20260905(joinpath(opt.outdir, "projection_coefficients.jls")) do io
        serialize(io, projection_artifact)
    end
    write_rows_cached_20260905(joinpath(opt.outdir, "k2_spectrum.csv"), vcat(k2_rows_s, k2_rows_p, k2_rows_t))
    write_rows_cached_20260905(joinpath(opt.outdir, "k2_sensitivity.csv"), vcat(sensitivity_s, sensitivity_p, sensitivity_t))
    write_rows_cached_20260905(joinpath(opt.outdir, "generator_coefficients.csv"), [(
        model_id=MODEL_ID, candidate_index=i, candidate_name=candidates.names[i],
        fitted_coefficient=coefficients[i],
    ) for i in eachindex(coefficients)])
    write_rows_cached_20260905(joinpath(opt.outdir, "sector_diagnostics.csv"), cache_validation)

    max_h_residual = maximum(row.max_h_residual for row in cache_validation)
    delta_stress = alpha * (stress.energy - vacuum.energy)
    summary = (
        model_id=MODEL_ID, model_family=MODEL_FAMILY, nm=10, nf=4, ne=20,
        u0=1.0, v0=-0.9437, alpha_current=alpha, delta_phi=delta_phi,
        delta_s=delta_s, delta_t=delta_tensor, delta_current=2.0,
        delta_stress=delta_stress, dsinglet_dimension_mismatch=dsinglet_mismatch,
        density_integral_residual=den_match.relative_residual,
        pair_integral_residual=pair_match.relative_residual,
        generator_fit_rank=fit.gram_rank, generator_fit_condition=fit.gram_condition,
        generator_fit_calibration_residual=fit.calibration_residual,
        generator_fit_imaginary_fraction=fit.calibration_imaginary_fraction,
        generator_fit_accepted=fit.accepted, generator_holdout_gate=holdout_gate,
        generator_nonregression_gate=nonregression_gate, generator_condition_gate=condition_gate,
        vacuum_leakage_raw=raw_vacuum_leakage,
        vacuum_leakage_improved=improved_vacuum_leakage,
        fidelity_s_raw=raw_s.fidelity, fidelity_s_improved=improved_s.fidelity,
        fidelity_phi_raw=raw_phi_metrics.fidelity, fidelity_phi_improved=improved_phi_metrics.fidelity,
        fidelity_t_raw=raw_tensor_metrics.fidelity, fidelity_t_improved=improved_tensor_metrics.fidelity,
        k2_threshold=0.25, closure_margin_singlet=closure_s,
        closure_margin_vector=closure_p, closure_margin_tensor=closure_t,
        k2_singlet_kept_max=kept_s, k2_singlet_discarded_min=discarded_s,
        k2_vector_kept_max=kept_p, k2_vector_discarded_min=discarded_p,
        k2_tensor_kept_max=kept_t, k2_tensor_discarded_min=discarded_t,
        max_h_residual=max_h_residual,
        status="dqcp_cached_generator_and_projection_validated",
        compute_seconds=(time_ns() - started) / 1e9,
    )
    write_rows_cached_20260905(joinpath(opt.outdir, "summary.csv"), [summary])

    projected_row = (
        model_id=MODEL_ID, nm=10, u0=1.0, v0=-0.9437,
        nstates=50, target_nstates=50, k2_threshold=0.25,
        selected_generator="fitted_dqcp_generator",
        delta_phi=delta_phi, delta_s=delta_s, delta_t=delta_tensor,
        delta_j=2.0, delta_stress=delta_stress,
        f_phi_phi_s_raw=raw_ope.forward.s,
        f_phi_phi_s_projected=projected_ope.forward.s,
        f_phi_phi_j_raw=raw_ope.forward.j,
        f_phi_phi_j_projected=projected_ope.forward.j,
        f_phi_phi_t_raw=raw_ope.forward.t,
        f_phi_phi_t_projected=projected_ope.forward.t,
        f_phi_phi_stress_raw=raw_ope.forward.stress,
        f_phi_phi_stress_projected=projected_ope.forward.stress,
        f_phi_phi_s_projected_back=projected_ope.backward.s,
        f_phi_phi_j_projected_back=projected_ope.backward.j,
        f_phi_phi_t_projected_back=projected_ope.backward.t,
        f_phi_phi_stress_projected_back=projected_ope.backward.stress,
        delta_tprime_projected=alpha * (tensor_states[2].energy - vacuum.energy),
        k2_tprime_projected=tensor_states[2].k2,
        energy_variance_tprime_projected=tensor_states[2].energy_variance,
        f_phi_phi_tprime_raw_candidate=raw_tprime_candidate,
        f_phi_phi_tprime_raw_partner=raw_tprime_partner,
        f_phi_phi_tprime_raw_subspace_norm=hypot(raw_tprime_candidate, raw_tprime_partner),
        f_phi_phi_tprime_projected=f_tprime,
        f_phi_phi_tprime_projected_back=f_tprime_back,
        tprime_raw_candidate_index=tensor_states[2].dominant_raw_index,
        tprime_raw_partner_index=tprime_order[2],
        tprime_dominant_raw_weight=tensor_states[2].dominant_raw_weight,
        tprime_transform_relative_error=transform.errors.tprime,
        max_projection_norm_error=max_projection_norm_error,
        max_projection_phase_imaginary_fraction=max_projection_phase_imaginary_fraction,
        max_projection_orthogonality_error=max_projection_orthogonality_error,
        max_k2_subspace_residual=max_k2_subspace_residual,
        raw_ope_conjugacy_error=raw_ope.conjugacy_error,
        projected_ope_conjugacy_error=projected_ope.conjugacy_error,
        max_ope_conjugacy_error=max_ope_conjugacy,
        density_normalization_raw=abs(raw_ope.normalization),
        density_normalization_projected=abs(projected_ope.normalization),
        signed_normalization_real=real(transform.normalization_direct),
        signed_normalization_imag=imag(transform.normalization_direct),
        signed_s_amplitude_real=real(transform.singlet_direct),
        signed_s_amplitude_imag=imag(transform.singlet_direct),
        signed_j_amplitude_real=real(transform.current_direct),
        signed_j_amplitude_imag=imag(transform.current_direct),
        signed_t_amplitude_real=real(transform.tensor_direct),
        signed_t_amplitude_imag=imag(transform.tensor_direct),
        signed_tprime_amplitude_real=real(transform.tprime_direct),
        signed_tprime_amplitude_imag=imag(transform.tprime_direct),
        max_direct_transform_relative_error=max_direct_transform,
        max_k2_hermiticity_error=maximum((herm_s, herm_p, herm_t)),
        minimum_k2_eigenvalue=minimum((mineig_s, mineig_p, mineig_t)),
        cache_index_sha256=projection_artifact.cache_index_sha256,
        max_h_residual=max_h_residual, normalization="paper_unit_2pt",
        status="dqcp_cached_projected_ope_validated",
        compute_seconds=(time_ns() - started) / 1e9,
    )
    write_rows_cached_20260905(joinpath(opt.outdir, "projected_ope.csv"), [projected_row])
    println("validated cache-aware N10 projected OPE; no eigensystem was recomputed")
    return projected_row
end

abspath(PROGRAM_FILE) == abspath(@__FILE__) && cached_projected_ope_main_20260905()
