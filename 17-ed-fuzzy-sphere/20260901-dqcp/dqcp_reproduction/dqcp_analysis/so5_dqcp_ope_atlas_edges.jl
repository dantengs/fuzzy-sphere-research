#!/usr/bin/env julia

# Extract all low-energy weight-(1,1) matrix elements of the GAMMA2 density.
#
# The input files are the eight sector files written by
# so5_dqcp_ope_block.jl --stage=sector --save-all-states=true.  One invocation
# processes one source sector and one spherical component n_{L,0}.  The
# GAMMA2 selection rule fixes the only allowed target sector:
#
#   (P, X, Ry)_target = (-P, -X, (-1)^L Ry)_source.
#
# Matrix elements are divided only by |<phi_00|n_00|vacuum>| from zero.csv.
# No CFT prefactor, primary label, or conformal interpretation is inferred.

include(joinpath(@__DIR__, "so5_dqcp_ope_block.jl"))

const EDGE_COLUMNS = (
    :nm,
    :source_id,
    :target_id,
    :microscopic_operator,
    :L,
    :M,
    :direction,
    :matrix_element,
    :matrix_element_real,
    :matrix_element_imag,
    :abs_value,
    :raw_matrix_element_real,
    :raw_matrix_element_imag,
    :raw_abs_value,
    :normalization,
    :density_normalization,
    :density_normalization_raw,
    :computed,
    :uncomputed_reason,
    :source_sector,
    :target_sector,
    :source_particle_hole,
    :source_exchange_x,
    :source_rotation_y,
    :target_particle_hole,
    :target_exchange_x,
    :target_rotation_y,
    :source_state_index,
    :target_state_index,
    :source_energy,
    :target_energy,
    :source_ell,
    :target_ell,
    :source_c2,
    :target_c2,
    :eta_particle_hole,
    :eta_exchange_x,
    :eta_rotation_y,
    :selection_rule_verified,
    :pair_source_id,
    :pair_target_id,
    :pair_key,
    :reverse_source_sector,
    :reverse_target_sector,
    :source_basis_dim,
    :target_basis_dim,
    :cft_prefactor_applied,
    :primary_inference,
    :provenance,
    :source_jls,
    :target_jls,
)

function parse_edges_cli(args)
    opts = Dict(
        "nm" => "",
        "source-sector" => "",
        "L" => "",
        "M" => "0",
        "outdir" => "",
        "input-dir" => "",
        "output" => "",
        "num-th" => "1",
    )
    for arg in args
        startswith(arg, "--") || error("Unknown argument: $arg")
        pair = split(arg[3:end], '='; limit=2)
        length(pair) == 2 || error("Use --name=value syntax: $arg")
        key = pair[1] == "l" ? "L" : pair[1] == "m" ? "M" : pair[1]
        haskey(opts, key) || error("Unknown option --$(pair[1])")
        opts[key] = pair[2]
    end
    for key in ("nm", "source-sector", "L", "outdir")
        isempty(strip(opts[key])) && error("Required option --$key was not supplied")
    end

    nm = parse(Int, opts["nm"])
    source_sector = parse(Int, opts["source-sector"])
    angular_l = parse(Int, opts["L"])
    angular_m = parse(Int, opts["M"])
    num_th = parse(Int, opts["num-th"])
    nm >= 3 || error("--nm must be at least 3")
    1 <= source_sector <= length(WEIGHT11_SECTORS) || error("--source-sector must be in 1:8")
    0 <= angular_l <= nm - 1 || error("--L must be in 0:$(nm - 1) for nm=$nm")
    angular_m == 0 || error("Only the M=0 component is supported; use --M=0")
    num_th >= 1 || error("--num-th must be positive")

    outdir = abspath(opts["outdir"])
    input_dir = isempty(strip(opts["input-dir"])) ? outdir : abspath(opts["input-dir"])
    output = isempty(strip(opts["output"])) ?
        joinpath(outdir, @sprintf("density_edges_nm%d_s%d_L%d.csv", nm, source_sector, angular_l)) :
        abspath(opts["output"])
    return (
        nm=nm,
        source_sector=source_sector,
        angular_l=angular_l,
        angular_m=angular_m,
        input_dir=input_dir,
        outdir=outdir,
        output=output,
        num_th=num_th,
    )
end

function required_property(object, name::Symbol, context)
    hasproperty(object, name) || error("$context is missing required field '$name'")
    return getproperty(object, name)
end

finite_number(value) = value isa Number && isfinite(real(value)) && isfinite(imag(value))

function validate_sector_tuple(actual, expected, context)
    labels = (:particle_hole, :exchange_x, :rotation_y)
    for label in labels
        value = required_property(actual, label, context)
        value isa Integer || error("$context field '$label' must be an integer Z2 label")
        value in (-1, 1) || error("$context field '$label' must be +/-1, got $value")
        value == getproperty(expected, label) || error(
            "$context field '$label' is $value but sector table requires $(getproperty(expected, label))",
        )
    end
    return true
end

function validate_level(level, nm, sector_index, basis_dim, seen_indices, seen_ids, context)
    state_index = required_property(level, :state_index, context)
    state_index isa Integer && state_index >= 1 || error("$context has invalid state_index=$state_index")
    state_index in seen_indices && error("$context duplicates state_index=$state_index")
    push!(seen_indices, state_index)

    operator_id = required_property(level, :operator_id, context)
    operator_id isa AbstractString && !isempty(operator_id) || error("$context has an empty operator_id")
    expected_id = @sprintf("nm%d_w11_s%d_k%d", nm, sector_index, state_index)
    operator_id == expected_id || error(
        "$context operator_id='$operator_id' does not match stable ID '$expected_id'",
    )
    operator_id in seen_ids && error("$context duplicates operator_id='$operator_id'")
    push!(seen_ids, operator_id)

    for field in (:energy, :ell, :l2, :c2, :h_residual)
        value = required_property(level, field, context)
        finite_number(value) || error("$context field '$field' is not finite")
    end
    ell = required_property(level, :ell, context)
    ell isa Integer && ell >= 0 || error("$context has invalid ell=$ell")

    state = required_property(level, :state, context)
    state isa AbstractVector || error("$context state is not a vector")
    length(state) == basis_dim || error(
        "$context vector length $(length(state)) does not match saved basis_dim=$basis_dim",
    )
    all(finite_number, state) || error("$context state vector contains a non-finite value")
    state_norm = norm(state)
    isfinite(state_norm) && isapprox(state_norm, 1; atol=1e-6, rtol=1e-6) || error(
        "$context state vector is not normalized: norm=$state_norm",
    )
    return nothing
end

function load_saved_sector(path, nm, sector_index)
    isfile(path) || error("Missing sector file: $path")
    data = open(path, "r") do io
        deserialize(io)
    end
    context = "sector file $path"
    saved_nm = required_property(data, :nm, context)
    saved_nm isa Integer && saved_nm == nm || error("$context has nm=$saved_nm, expected nm=$nm")
    saved_index = required_property(data, :sector_index, context)
    saved_index isa Integer && saved_index == sector_index || error(
        "$context has sector_index=$saved_index, expected $sector_index",
    )
    expected_sector = WEIGHT11_SECTORS[sector_index]
    saved_sector = required_property(data, :sector, context)
    validate_sector_tuple(saved_sector, expected_sector, context)

    basis_dim = required_property(data, :basis_dim, context)
    basis_dim isa Integer && basis_dim >= 1 || error("$context has invalid basis_dim=$basis_dim")
    for field in (:u0, :v0)
        finite_number(required_property(data, field, context)) || error("$context field '$field' is not finite")
    end
    levels = required_property(data, :levels, context)
    levels isa AbstractVector || error("$context levels is not a vector")
    isempty(levels) && error(
        "$context has no levels; regenerate it with so5_dqcp_ope_block.jl --save-all-states=true",
    )

    seen_indices = Set{Int}()
    seen_ids = Set{String}()
    for (position, level) in enumerate(levels)
        validate_level(
            level, nm, sector_index, basis_dim, seen_indices, seen_ids,
            "$context level position $position",
        )
    end
    sort!(levels; by=level -> required_property(level, :state_index, context))
    return (
        nm=saved_nm,
        u0=required_property(data, :u0, context),
        v0=required_property(data, :v0, context),
        sector_index=saved_index,
        sector=expected_sector,
        basis_dim=basis_dim,
        levels=levels,
        path=abspath(path),
    )
end

function saved_sector_path(input_dir, sector_index)
    # Current block files keep the full low-energy vectors separate from the
    # compact candidate file.  Also accept an embedded-levels layout so this
    # extractor remains compatible with already-produced development data.
    states_path = joinpath(input_dir, @sprintf("weight11_sector_%d_states.jls", sector_index))
    compact_path = joinpath(input_dir, @sprintf("weight11_sector_%d.jls", sector_index))
    isfile(states_path) && return states_path
    isfile(compact_path) && return compact_path
    error("Missing saved-state file; tried $states_path and $compact_path")
end

function target_sector_for(source_index, angular_l)
    source = WEIGHT11_SECTORS[source_index]
    eta_ry = iseven(angular_l) ? 1 : -1
    expected = (
        particle_hole=-source.particle_hole,
        exchange_x=-source.exchange_x,
        rotation_y=eta_ry * source.rotation_y,
    )
    matches = findall(index -> WEIGHT11_SECTORS[index] == expected, eachindex(WEIGHT11_SECTORS))
    length(matches) == 1 || error(
        "GAMMA2 selection rule did not determine a unique target sector for source=$source_index, L=$angular_l",
    )
    target_index = only(matches)
    target_index != source_index || error("Selection rule unexpectedly maps sector $source_index to itself")
    return target_index, expected, (particle_hole=-1, exchange_x=-1, rotation_y=eta_ry)
end

function validate_selection_rule(source, target, eta)
    for label in (:particle_hole, :exchange_x, :rotation_y)
        lhs = getproperty(target, label)
        rhs = getproperty(eta, label) * getproperty(source, label)
        lhs == rhs || error("Selection-rule violation for $label: target=$lhs, eta*source=$rhs")
    end
    return true
end

function reconstruct_basis(nm, sector, expected_dim, context)
    nf = 4
    no = nf * nm
    ne = 2 * nm
    cfs11 = Confs(no, [ne, 0, 1, 1], dqcp_qnd(nm, nf))
    basis = Basis(
        cfs11,
        [sector.particle_hole, sector.exchange_x, sector.rotation_y],
        weight11_qnf(nm, nf),
    )
    basis.dim == expected_dim || error(
        "$context reconstructed basis dimension $(basis.dim) does not match saved dimension $expected_dim",
    )
    return basis
end

function load_density_normalization(input_dir, nm)
    path = joinpath(input_dir, "zero.csv")
    isfile(path) || error(
        "Missing density-normalization file $path; run so5_dqcp_ope_block.jl --stage=zero first",
    )
    row = read_one_row(path)
    haskey(row, :nm) || error("$path is missing nm")
    parse(Int, row[:nm]) == nm || error("$path has nm=$(row[:nm]), expected nm=$nm")
    haskey(row, :density_normalization) || error("$path is missing density_normalization")
    raw = parse(Float64, row[:density_normalization])
    isfinite(raw) && !iszero(raw) || error("$path has invalid density_normalization=$raw")
    return raw, abs(raw), abspath(path)
end

function csv_cell(value)
    text = string(value)
    if occursin(',', text) || occursin('"', text) || occursin('\n', text) || occursin('\r', text)
        return "\"" * replace(text, "\"" => "\"\"") * "\""
    end
    return text
end

finite_text(value) = @sprintf("%.17g", Float64(value))

function complex_text(value)
    z = ComplexF64(value)
    return @sprintf("%.17g%+.17gj", real(z), imag(z))
end

function write_edge(io, row)
    propertynames(row) == EDGE_COLUMNS || error("Internal error: edge row columns do not match header")
    println(io, join((csv_cell(getproperty(row, column)) for column in EDGE_COLUMNS), ','))
end

function extract_edges(opt)
    target_index, expected_target, eta = target_sector_for(opt.source_sector, opt.angular_l)
    source_path = saved_sector_path(opt.input_dir, opt.source_sector)
    target_path = saved_sector_path(opt.input_dir, target_index)
    source = load_saved_sector(source_path, opt.nm, opt.source_sector)
    target = load_saved_sector(target_path, opt.nm, target_index)
    target.sector == expected_target || error("Target-sector metadata does not satisfy the selection rule")
    validate_selection_rule(source.sector, target.sector, eta)
    isapprox(source.u0, target.u0; atol=0, rtol=1e-14) || error(
        "Source/target u0 mismatch: $(source.u0) versus $(target.u0)",
    )
    isapprox(source.v0, target.v0; atol=0, rtol=1e-14) || error(
        "Source/target v0 mismatch: $(source.v0) versus $(target.v0)",
    )

    density_raw, density_scale, normalization_path = load_density_normalization(opt.input_dir, opt.nm)
    source_basis = reconstruct_basis(opt.nm, source.sector, source.basis_dim, "source sector")
    target_basis = reconstruct_basis(opt.nm, target.sector, target.basis_dim, "target sector")
    for level in source.levels
        length(level.state) == source_basis.dim || error("Source vector dimension changed after basis reconstruction")
    end
    for level in target.levels
        length(level.state) == target_basis.dim || error("Target vector dimension changed after basis reconstruction")
    end

    density = GetDensityObs(opt.nm, 4, GAMMA2)
    terms = SimplifyTerms(GetComponent(density, Float64(opt.angular_l), Float64(opt.angular_m)))
    density_operator = Operator(source_basis, target_basis, terms; red_q=1)
    direction = opt.source_sector < target_index ? "forward" : "backward"
    microscopic_operator = "density_GAMMA2"
    normalization = "density_phi00_vacuum_abs"
    provenance = "so5_dqcp_ope_atlas_edges.jl;GetDensityObs(GAMMA2);GetComponent;red_q=1;no_CFT_prefactor"

    mkpath(dirname(opt.output))
    temporary = opt.output * @sprintf(".tmp.%d", getpid())
    rows_written = 0
    try
        open(temporary, "w") do io
            println(io, join(EDGE_COLUMNS, ','))
            for (source_position, source_level) in enumerate(source.levels)
                mapped = density_operator * source_level.state
                mapped isa AbstractVector || error("Density operator did not return a vector")
                length(mapped) == target_basis.dim || error(
                    "Mapped vector length $(length(mapped)) does not match target dimension $(target_basis.dim)",
                )
                all(finite_number, mapped) || error("Density operator produced a non-finite mapped vector")
                for target_level in target.levels
                    raw_value = ComplexF64(dot(target_level.state, mapped))
                    finite_number(raw_value) || error("Computed a non-finite density matrix element")
                    value = raw_value / density_scale
                    finite_number(value) || error("Computed a non-finite normalized matrix element")

                    actual_source_id = source_level.operator_id
                    actual_target_id = target_level.operator_id
                    pair_source_id, pair_target_id = direction == "forward" ?
                        (actual_source_id, actual_target_id) : (actual_target_id, actual_source_id)
                    pair_key = join((
                        "nm$(opt.nm)", pair_source_id, pair_target_id, microscopic_operator,
                        "L$(opt.angular_l)", "M$(opt.angular_m)", normalization,
                    ), '|')
                    row = (
                        nm=opt.nm,
                        source_id=actual_source_id,
                        target_id=actual_target_id,
                        microscopic_operator=microscopic_operator,
                        L=opt.angular_l,
                        M=opt.angular_m,
                        direction=direction,
                        matrix_element=complex_text(value),
                        matrix_element_real=finite_text(real(value)),
                        matrix_element_imag=finite_text(imag(value)),
                        abs_value=finite_text(abs(value)),
                        raw_matrix_element_real=finite_text(real(raw_value)),
                        raw_matrix_element_imag=finite_text(imag(raw_value)),
                        raw_abs_value=finite_text(abs(raw_value)),
                        normalization=normalization,
                        density_normalization=finite_text(density_scale),
                        density_normalization_raw=finite_text(density_raw),
                        computed="true",
                        uncomputed_reason="",
                        source_sector=opt.source_sector,
                        target_sector=target_index,
                        source_particle_hole=source.sector.particle_hole,
                        source_exchange_x=source.sector.exchange_x,
                        source_rotation_y=source.sector.rotation_y,
                        target_particle_hole=target.sector.particle_hole,
                        target_exchange_x=target.sector.exchange_x,
                        target_rotation_y=target.sector.rotation_y,
                        source_state_index=source_level.state_index,
                        target_state_index=target_level.state_index,
                        source_energy=finite_text(source_level.energy),
                        target_energy=finite_text(target_level.energy),
                        source_ell=source_level.ell,
                        target_ell=target_level.ell,
                        source_c2=finite_text(source_level.c2),
                        target_c2=finite_text(target_level.c2),
                        eta_particle_hole=eta.particle_hole,
                        eta_exchange_x=eta.exchange_x,
                        eta_rotation_y=eta.rotation_y,
                        selection_rule_verified="true",
                        pair_source_id=pair_source_id,
                        pair_target_id=pair_target_id,
                        pair_key=pair_key,
                        reverse_source_sector=target_index,
                        reverse_target_sector=opt.source_sector,
                        source_basis_dim=source_basis.dim,
                        target_basis_dim=target_basis.dim,
                        cft_prefactor_applied="false",
                        primary_inference="none",
                        provenance=provenance * ";normalization=" * normalization_path,
                        source_jls=source.path,
                        target_jls=target.path,
                    )
                    write_edge(io, row)
                    rows_written += 1
                end
                @printf(
                    "source %d/%d complete; rows=%d\n",
                    source_position, length(source.levels), rows_written,
                )
                flush(io)
            end
        end
        rows_written == length(source.levels) * length(target.levels) || error(
            "Internal row-count mismatch: wrote $rows_written rows",
        )
        mv(temporary, opt.output; force=true)
    finally
        isfile(temporary) && rm(temporary; force=true)
    end

    @printf(
        "N=%d L=%d M=%d source_sector=%d target_sector=%d direction=%s rows=%d\n",
        opt.nm, opt.angular_l, opt.angular_m, opt.source_sector, target_index,
        direction, rows_written,
    )
    println("wrote $(opt.output)")
    return opt.output
end

function atlas_edges_main(args=ARGS)
    opt = parse_edges_cli(args)
    FuzzifiED.NumThreads = opt.num_th
    println(
        "SO(5) DQCP OPE atlas edge extraction " *
        "N=$(opt.nm) source=$(opt.source_sector) L=$(opt.angular_l) threads=$(opt.num_th)",
    )
    return extract_edges(opt)
end

abspath(PROGRAM_FILE) == abspath(@__FILE__) && atlas_edges_main()
