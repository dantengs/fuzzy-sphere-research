#!/usr/bin/env julia

# Merge atomic outputs from o5_sector_task.jl and run the same CFT
# identification/cost logic as the monolithic O(5) scan.

include(joinpath(@__DIR__, "o5_sector_task.jl"))

function parse_merge_cli(args)
    opts = Dict{String,String}(
        "nm" => "4",
        "sector-mode" => "highest",
        "selection-cost" => "full",
        "boundary-policy" => "allow",
        "states" => "12",
        "eig-tol" => "1e-8",
        "ncv" => "0",
        "seed-noise" => "1e-6",
        "cross-n-checkpoint-dir" => "",
        "cross-n-relative-sign" => "1.0",
        "u-values" => "0.237,0.247,0.257",
        "h-values" => "-0.126,-0.116,-0.106",
        "outdir" => joinpath(@__DIR__, "results_sectorized"),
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
    selection_cost = Symbol(lowercase(strip(opts["selection-cost"])))
    selection_cost in (:full, :core, :protected) ||
        error("--selection-cost must be full, core, or protected")
    boundary_policy = Symbol(lowercase(strip(opts["boundary-policy"])))
    boundary_policy in (:allow, :warn, :error) ||
        error("--boundary-policy must be allow, warn, or error")
    parse_values(text) = parse.(Float64, split(text, ','))
    result = (
        nm=parse(Int, opts["nm"]),
        sector_mode=sector_mode,
        selection_cost=selection_cost,
        boundary_policy=boundary_policy,
        nstates=parse(Int, opts["states"]),
        eig_tol=parse(Float64, opts["eig-tol"]),
        ncv=parse(Int, opts["ncv"]),
        seed_noise=parse(Float64, opts["seed-noise"]),
        cross_n_checkpoint_dir=isempty(strip(opts["cross-n-checkpoint-dir"])) ?
            nothing : abspath(strip(opts["cross-n-checkpoint-dir"])),
        cross_n_relative_sign=parse(Float64, opts["cross-n-relative-sign"]),
        u_values=parse_values(opts["u-values"]),
        h_values=parse_values(opts["h-values"]),
        outdir=abspath(opts["outdir"]),
    )
    result.nstates >= 1 || error("--states must be positive")
    result.eig_tol > 0 || error("--eig-tol must be positive")
    result.ncv >= 0 || error("--ncv must be zero (auto) or positive")
    result.ncv == 0 || result.ncv >= result.nstates + 2 ||
        error("--ncv must be at least --states+2 (or use zero for auto)")
    result.seed_noise >= 0 || error("--seed-noise must be non-negative")
    result.cross_n_relative_sign != 0 ||
        error("--cross-n-relative-sign must be nonzero")
    return result
end

function parse_part_row(values)
    return (
        energy=parse(Float64, values[7]),
        l2=parse(Float64, values[8]),
        ell=parse(Int, values[9]),
        c2=parse(Float64, values[10]),
        representation=values[11],
        l2_residual=parse(Float64, values[12]),
        c2_residual=parse(Float64, values[13]),
        vector_parity=parse(Int, values[14]),
        ry=parse(Int, values[15]),
        charge_q1=parse(Int, values[16]),
        charge_q2=parse(Int, values[17]),
        weyl_z1=parse(Int, values[18]),
        weyl_z2=parse(Int, values[19]),
        weyl_x=parse(Int, values[20]),
        basis_dimension=parse(Int, values[21]),
    )
end

function read_sector_part(path, opt, sector_index, point_index, point)
    lines = readlines(path)
    isempty(lines) && error("empty sector part: $path")
    expected_header = join(string.(SECTOR_PART_COLUMNS), ',')
    lines[1] == expected_header || error("unexpected header in $path")
    raw = NamedTuple[]
    for (offset, line) in enumerate(lines[2:end])
        line_number = offset + 1
        isempty(line) && continue
        values = split(line, ','; keepempty=true)
        length(values) == length(SECTOR_PART_COLUMNS) ||
            error("column count mismatch in $path:$line_number")
        parse(Int, values[1]) == opt.nm || error("N_orb mismatch in $path")
        values[2] == string(opt.sector_mode) || error("sector mode mismatch in $path")
        parse(Int, values[3]) == sector_index || error("sector index mismatch in $path")
        parse(Int, values[4]) == point_index || error("point index mismatch in $path")
        parse(Float64, values[5]) == point.u1 || error("U1 mismatch in $path")
        parse(Float64, values[6]) == point.h1 || error("h1 mismatch in $path")
        push!(raw, parse_part_row(values))
    end
    return raw
end

function read_done_marker(path, csv_path, opt, sector_index, point_index, point,
                          sector, expected_signature)
    metadata = read_marker_metadata(path)
    required = (
        "format", "run_signature_sha256", "csv_sha256", "nm",
        "sector_mode", "sector_index", "point_index", "u1", "h1",
        "q1", "q2", "parity", "ry", "rows",
    )
    missing = [key for key in required if !haskey(metadata, key)]
    isempty(missing) || error("missing keys $(join(missing, ',')) in $path")
    metadata["format"] == O5_SECTOR_PART_FORMAT || error("format mismatch in $path")
    expected_signature_sha256 = signature_sha256(expected_signature)
    metadata["run_signature_sha256"] == expected_signature_sha256 ||
        error("run signature mismatch in $path; worker/merge options or code differ")
    for name in propertynames(expected_signature)
        key = "run_$(name)"
        haskey(metadata, key) || error("missing run signature field $key in $path")
        metadata[key] == signature_value(getproperty(expected_signature, name)) ||
            error("run signature field mismatch $key in $path")
    end
    metadata["csv_sha256"] == file_sha256(csv_path) ||
        error("CSV SHA-256 mismatch in $path")
    parse(Int, metadata["nm"]) == opt.nm || error("N_orb mismatch in $path")
    metadata["sector_mode"] == string(opt.sector_mode) ||
        error("sector mode mismatch in $path")
    parse(Int, metadata["sector_index"]) == sector_index ||
        error("sector index mismatch in $path")
    parse(Int, metadata["point_index"]) == point_index ||
        error("point index mismatch in $path")
    parse(Float64, metadata["u1"]) == point.u1 || error("U1 mismatch in $path")
    parse(Float64, metadata["h1"]) == point.h1 || error("h1 mismatch in $path")
    parse(Int, metadata["q1"]) == sector.q1 || error("q1 mismatch in $path")
    parse(Int, metadata["q2"]) == sector.q2 || error("q2 mismatch in $path")
    parse(Int, metadata["parity"]) == sector.parity || error("parity mismatch in $path")
    parse(Int, metadata["ry"]) == sector.ry || error("Ry mismatch in $path")
    return (
        rows=parse(Int, metadata["rows"]),
        signature_sha256=metadata["run_signature_sha256"],
    )
end

function atomic_publish_file(writer, path)
    mkpath(dirname(path))
    temporary = tempname(dirname(path))
    try
        writer(temporary)
        mv(temporary, path; force=true)
    finally
        isfile(temporary) && rm(temporary; force=true)
    end
    return path
end

function invalid_scan_row(nm, point, reason)
    return (
        nm=nm, u1=point.u1, h1=point.h1,
        valid=false, full_valid=false, protected_valid=false,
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
        reason=reason,
    )
end

function merge_sector_outputs(opt)
    workspace = build_workspace(
        opt.nm;
        sector_mode=opt.sector_mode,
        materialize_sectors=false,
    )
    entries = flattened_sectors(workspace)
    signature = worker_run_signature(workspace, opt)
    observed_signature_sha256 = nothing
    sector_count = length(entries)
    points = [(u1=u1, h1=h1) for u1 in opt.u_values for h1 in opt.h_values]
    scan_rows = NamedTuple[]
    best = nothing
    best_levels = nothing

    path_opt = merge(opt, (sector_index=0,))
    for (point_index, point) in enumerate(points)
        raw = NamedTuple[]
        for sector_index in 1:sector_count
            sector_opt = merge(path_opt, (sector_index=sector_index,))
            csv_path = point_csv_path(sector_opt, point_index)
            done_path = point_done_path(sector_opt, point_index)
            isfile(done_path) || error("missing completion marker: $done_path")
            isfile(csv_path) || error("missing sector part: $csv_path")
            marker = read_done_marker(
                done_path, csv_path, opt, sector_index, point_index, point,
                entries[sector_index].sector, signature,
            )
            if observed_signature_sha256 === nothing
                observed_signature_sha256 = marker.signature_sha256
            else
                marker.signature_sha256 == observed_signature_sha256 ||
                    error("mixed run signatures in sector parts")
            end
            part_rows = read_sector_part(
                csv_path, opt, sector_index, point_index, point
            )
            length(part_rows) == marker.rows || error(
                "row count mismatch for sector $sector_index point $point_index: " *
                "marker=$(marker.rows) CSV=$(length(part_rows))"
            )
            append!(raw, part_rows)
        end
        levels = deduplicate_levels(raw)
        data = identify_cft_data(levels)
        if data.valid
            row = merge((nm=opt.nm, u1=point.u1, h1=point.h1), data)
            push!(scan_rows, row)
            score = selection_score(data, opt.selection_cost)
            if best === nothing || score < best.score
                best = (score=score, point=point, data=data)
                best_levels = levels
            end
            @printf("[%d/%d] U1=%.6f h1=%.6f Q=%.6f (%d raw, %d unique)\n",
                point_index, length(points), point.u1, point.h1,
                score, length(raw), length(levels))
        else
            push!(scan_rows, invalid_scan_row(opt.nm, point, data.reason))
            @printf("[%d/%d] U1=%.6f h1=%.6f invalid: %s\n",
                point_index, length(points), point.u1, point.h1, data.reason)
        end
    end

    best === nothing && error("No valid O(5) point found after merging $sector_count sectors")
    check_best_boundary(
        best.point.u1, best.point.h1,
        opt.u_values, opt.h_values, opt.boundary_policy,
    )
    atomic_publish_file(joinpath(opt.outdir, "scan_nm$(opt.nm).csv")) do path
        write_scan(path, scan_rows)
    end
    atomic_publish_file(joinpath(opt.outdir, "spectrum_nm$(opt.nm).csv")) do path
        write_spectrum(path, best_levels, best.data)
    end
    atomic_publish_file(joinpath(opt.outdir, "best_nm$(opt.nm).csv")) do path
        write_scan(
            path,
            [merge((nm=opt.nm, u1=best.point.u1, h1=best.point.h1), best.data)],
        )
    end
    @printf("BEST N_orb=%d: U1=%.6f h1=%.6f Q_%s=%.6f (%s)\n",
        opt.nm, best.point.u1, best.point.h1, string(opt.selection_cost),
        best.score, best.data.reason)
    return best
end

function merge_main(args=ARGS)
    opt = parse_merge_cli(args)
    merge_sector_outputs(opt)
end

abspath(PROGRAM_FILE) == abspath(@__FILE__) && merge_main()
