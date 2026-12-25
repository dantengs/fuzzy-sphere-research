#!/usr/bin/env julia

using Libdl
using LinearAlgebra
using Printf
using Random

include(joinpath(@__DIR__, "o5_vector_scan.jl"))

function parse_probe_cli(args)
    opts = Dict(
        "nm" => "7", "sector" => "10p", "threads" => "16",
        "kernel" => "baseline", "shim" => "", "warmup" => "2",
        "repeats" => "8", "reference-repeats" => "0",
        "seed" => "20260907", "validate" => "false", "group-size" => "8",
    )
    for arg in args
        startswith(arg, "--") || error("unknown argument: $arg")
        pair = split(arg[3:end], '='; limit=2)
        length(pair) == 2 || error("use --name=value syntax")
        haskey(opts, pair[1]) || error("unknown option --$(pair[1])")
        opts[pair[1]] = pair[2]
    end
    kernel = opts["kernel"]
    kernel in ("baseline", "balanced", "balanced-flat", "grouped-atomic",
               "grouped-reuse", "atomic-split") ||
        error("kernel must be baseline, balanced, balanced-flat, grouped-atomic, grouped-reuse, or atomic-split")
    validate = lowercase(opts["validate"]) in ("true", "1", "yes")
    shim = strip(opts["shim"])
    kernel == "baseline" || !isempty(shim) || error("candidate kernel needs --shim")
    return (
        nm=parse(Int, opts["nm"]), sector=opts["sector"],
        threads=parse(Int, opts["threads"]), kernel=kernel,
        shim=isempty(shim) ? nothing : abspath(shim),
        warmup=parse(Int, opts["warmup"]), repeats=parse(Int, opts["repeats"]),
        reference_repeats=parse(Int, opts["reference-repeats"]),
        seed=parse(Int, opts["seed"]), validate=validate,
        group_size=parse(Int, opts["group-size"]),
    )
end

function sector_spec(tag)
    table = Dict(
        "00p" => (0,0,0,1), "00m" => (0,0,0,-1),
        "10p" => (1,0,1,1), "10m" => (1,0,1,-1),
        "20p" => (2,0,0,1), "20m" => (2,0,0,-1),
        "11m" => (1,1,0,-1),
    )
    haskey(table, tag) || error("unsupported sector $tag")
    return table[tag]
end

function rss_fields()
    result = Dict{String,Int}()
    Sys.islinux() || return result
    for line in eachline("/proc/self/status")
        match_result = match(r"^(VmRSS|VmHWM):\s+(\d+)\s+kB$", line)
        match_result === nothing && continue
        result[match_result.captures[1]] = parse(Int, match_result.captures[2])
    end
    return result
end

function process_cpu_seconds()
    if Sys.islinux()
        timespec = Ref{NTuple{2,Int64}}()
        result = ccall(:clock_gettime, Cint,
                       (Cint, Ref{NTuple{2,Int64}}), 2, timespec)
        result == 0 || error("clock_gettime(CLOCK_PROCESS_CPUTIME_ID) failed")
        seconds, nanoseconds = timespec[]
        return Float64(seconds) + Float64(nanoseconds) / 1e9
    end
    return time()
end

function measured(callable)
    cpu_started = process_cpu_seconds()
    wall_started = time_ns()
    value = callable()
    wall_seconds = (time_ns() - wall_started) / 1e9
    cpu_seconds = process_cpu_seconds() - cpu_started
    effective_cores = wall_seconds > 0 ? cpu_seconds / wall_seconds : 0.0
    return value, wall_seconds, cpu_seconds, effective_cores
end

function native_vecprod!(output, mat, input, library, threads)
    handle = Libdl.dlopen(library)
    symbol = Libdl.dlsym(handle, :__diag_re_MOD_vec_prod_re)
    native_threads = Int64(threads)
    colptr = mat.colptr
    rowid = mat.rowid
    elval = mat.elval
    GC.@preserve colptr rowid elval input output begin
        ccall(symbol, Cvoid,
            (Ref{Int64}, Ref{Int64}, Ref{Int64}, Ref{Int64},
             Ref{Int64}, Ref{Int64}, Ref{Float64}, Ref{Float64},
             Ref{Float64}, Ref{Int64}),
            mat.dimd, mat.dimf, mat.sym_q, mat.nel,
            colptr, rowid, elval, input, output, native_threads)
    end
    return output
end

function native_hot_row_profile(mat, library, threads, group_size,
                                scratch_cap_bytes, coverage_threshold)
    handle = Libdl.dlopen(library)
    symbol = Libdl.dlsym(handle, :fuzzified_vecprod_profile_hot_rows)
    native_threads = Int64(threads)
    native_group_size = Int64(group_size)
    native_cap = UInt64(scratch_cap_bytes)
    native_threshold = Float64(coverage_threshold)
    colptr = mat.colptr
    rowid = mat.rowid
    status = GC.@preserve colptr rowid begin
        ccall(symbol, Cint,
            (Ref{Int64}, Ref{Int64}, Ref{Int64}, Ref{Int64},
             Ref{Int64}, Ref{Int64}, Ref{Int64}, Ref{Int64},
             Ref{UInt64}, Ref{Cdouble}),
            mat.dimd, mat.dimf, mat.sym_q, mat.nel, colptr, rowid,
            native_threads, native_group_size, native_cap, native_threshold)
    end
    status in (0, 1) || error("unexpected hot-row profiler status: $status")
    return status == 1
end

"""Deterministic operation/traffic model for the grouped-reuse kernel.

The byte count is an algorithmic traffic model, not a hardware-counter
measurement: it counts the streamed CSC payload, compulsory dense vectors,
workspace zero/reduction traffic, atomic read-modify-write traffic, and the
symmetric reverse input/output path.  Reporting it separately keeps a later
roofline experiment honest on clusters where PMU access is unavailable.
"""
function grouped_reuse_cost_model(mat, threads, group_size)
    dimd, dimf, nel = Int(mat.dimd), Int(mat.dimf), Int(mat.nel)
    symmetric = mat.sym_q != 0
    diagonal_entries = 0
    if symmetric
        @inbounds for col in 1:dimd
            for jj in mat.colptr[col]:(mat.colptr[col + 1] - 1)
                diagonal_entries += mat.rowid[jj] == col
            end
        end
    end
    offdiagonal_entries = nel - diagonal_entries
    groups = cld(threads, group_size)
    flops = symmetric ?
        Int128(4) * offdiagonal_entries + Int128(2) * diagonal_entries +
            Int128(groups) * dimf :
        Int128(2) * nel + Int128(groups) * dimf
    matrix_stream_bytes = Int128(16) * nel + Int128(8) * (dimd + 1)
    compulsory_dense_bytes = Int128(8) * (dimd + dimf)
    backward_entries = symmetric ? dimd : 0
    workspace_entries = Int128(groups) * dimf + backward_entries
    workspace_zero_and_reduction_bytes = Int128(16) * workspace_entries
    scatter_entries = symmetric ? offdiagonal_entries : nel
    scatter_atomic_rmw_bytes = Int128(16) * scatter_entries
    symmetric_reverse_input_bytes = symmetric ?
        Int128(8) * offdiagonal_entries : Int128(0)
    symmetric_backward_write_bytes = symmetric ? Int128(8) * dimd : Int128(0)
    algorithmic_bytes = matrix_stream_bytes + compulsory_dense_bytes +
        workspace_zero_and_reduction_bytes + scatter_atomic_rmw_bytes +
        symmetric_reverse_input_bytes + symmetric_backward_write_bytes
    streaming_floor_bytes = matrix_stream_bytes + compulsory_dense_bytes
    return (; diagonal_entries, offdiagonal_entries, groups, flops,
        streaming_floor_bytes, algorithmic_bytes)
end

function main(args=ARGS)
    opt = parse_probe_cli(args)
    opt.nm in 6:10 || error("nm must be between 6 and 10")
    opt.threads >= 1 || error("threads must be positive")
    opt.warmup >= 0 || error("warmup must be non-negative")
    opt.repeats >= 1 || error("repeats must be positive")
    opt.reference_repeats >= 0 || error("reference-repeats must be non-negative")
    opt.group_size >= 1 || error("group-size must be positive")
    opt.kernel != "baseline" || opt.reference_repeats == 0 ||
        error("reference-repeats is only meaningful for a candidate kernel")
    q1, q2, parity, ry = sector_spec(opt.sector)
    FuzzifiED.NumThreads = opt.threads
    BLAS.set_num_threads(1)
    original = FuzzifiED.Libpath
    if opt.kernel != "baseline"
        FuzzifiED.Libpath = opt.shim
    end

    workspace, workspace_seconds, workspace_cpu_seconds, workspace_cores = measured() do
        build_workspace(opt.nm; sector_mode=:highest,
            highest_weights=((q1,q2,parity),), materialize_observables=false)
    end
    matches = filter(workspace.sectors) do candidate
        candidate.q1 == q1 && candidate.q2 == q2 &&
        candidate.parity == parity && candidate.ry == ry
    end
    length(matches) == 1 || error("sector lookup failed")
    sector = only(matches)
    h_terms = SimplifyTerms(workspace.density_terms - 0.197*workspace.gradient_terms -
        0.0985*workspace.field_terms)
    hmat, operator_seconds, operator_cpu_seconds, operator_cores = measured() do
        OpMat(Operator(sector.basis, h_terms);
              num_th=opt.threads, disp_std=false)
    end
    @printf("phase name=workspace wall_seconds=%.9f cpu_seconds=%.9f effective_cores=%.6f utilization=%.6f\n",
        workspace_seconds, workspace_cpu_seconds, workspace_cores,
        workspace_cores / opt.threads)
    @printf("phase name=operator wall_seconds=%.9f cpu_seconds=%.9f effective_cores=%.6f utilization=%.6f\n",
        operator_seconds, operator_cpu_seconds, operator_cores,
        operator_cores / opt.threads)

    selected = opt.kernel == "baseline" ? original : opt.shim
    ENV["FUZZIFIED_VEC_KERNEL"] = opt.kernel == "atomic-split" ?
        "atomic-split" : opt.kernel == "grouped-atomic" ?
        "grouped-atomic" : opt.kernel == "grouped-reuse" ?
        "grouped-reuse" : opt.kernel == "balanced-flat" ?
        "balanced-flat" : "balanced-private"
    ENV["FUZZIFIED_VEC_GROUP_SIZE"] = string(opt.group_size)
    @printf("kernel_configuration kernel=%s group_size=%d\n",
        opt.kernel, opt.group_size)
    rng = Random.Xoshiro(opt.seed)
    input = randn(rng, Float64, Int(hmat.dimd))
    input ./= norm(input)
    output = similar(input, Int(hmat.dimf))
    cost_model = opt.kernel == "grouped-reuse" ?
        grouped_reuse_cost_model(hmat, opt.threads, opt.group_size) : nothing
    hot_row_profile = lowercase(get(ENV, "FUZZIFIED_VEC_HOT_ROW_PROFILE", "0")) in
        ("1", "true", "yes")
    if hot_row_profile
        opt.kernel == "grouped-reuse" ||
            error("hot-row profiling requires --kernel=grouped-reuse")
        # Run the exact production entry point once so the profiler can bind
        # its partition model to the OpenMP team the runtime actually formed.
        native_vecprod!(output, hmat, input, selected, opt.threads)
        scratch_cap_bytes = parse(UInt64,
            get(ENV, "FUZZIFIED_VEC_HOT_ROW_CAP_BYTES", "268435456"))
        coverage_threshold = parse(Float64,
            get(ENV, "FUZZIFIED_VEC_HOT_ROW_COVERAGE", "0.6"))
        profile_passed = native_hot_row_profile(
            hmat, selected, opt.threads, opt.group_size,
            scratch_cap_bytes, coverage_threshold)
        @printf("hot_row_profile_gate passed=%s scratch_cap_bytes=%s threshold=%.12g\n",
            profile_passed ? "true" : "false", string(scratch_cap_bytes),
            coverage_threshold)
    end

    if opt.validate
        relative_error_limit = 1.0e-12
        symmetry_defect_limit = 1.0e-11
        reference = similar(output)
        native_vecprod!(reference, hmat, input, original, opt.threads)
        baseline_rss = rss_fields()
        native_vecprod!(output, hmat, input, selected, opt.threads)
        candidate_rss = rss_fields()
        relative_error = norm(output-reference) / max(norm(reference), eps())
        symmetry_input = randn(rng, Float64, length(input))
        symmetry_input ./= norm(symmetry_input)
        symmetry_output = similar(output)
        native_vecprod!(symmetry_output, hmat, symmetry_input, selected, opt.threads)
        symmetry_scale = max(norm(symmetry_input) * norm(output),
            norm(input) * norm(symmetry_output), eps())
        symmetry_defect = abs(dot(symmetry_input, output) - dot(input, symmetry_output)) /
            symmetry_scale
        @printf("validation_relative_l2=%.17g\n", relative_error)
        @printf("validation_symmetry_defect=%.17g\n", symmetry_defect)
        @printf("validation_limits relative_l2=%.17g symmetry_defect=%.17g\n",
            relative_error_limit, symmetry_defect_limit)
        @printf("validation_memory baseline_postcall_vmrss_kib=%d baseline_postcall_vmhwm_kib=%d candidate_postcall_vmrss_kib=%d candidate_postcall_vmhwm_kib=%d\n",
            get(baseline_rss, "VmRSS", -1), get(baseline_rss, "VmHWM", -1),
            get(candidate_rss, "VmRSS", -1), get(candidate_rss, "VmHWM", -1))
        isfinite(relative_error) || error("validation relative L2 is not finite")
        isfinite(symmetry_defect) || error("validation symmetry defect is not finite")
        relative_error <= relative_error_limit ||
            error("validation relative L2 exceeds $(relative_error_limit): $(relative_error)")
        symmetry_defect <= symmetry_defect_limit ||
            error("validation symmetry defect exceeds $(symmetry_defect_limit): $(symmetry_defect)")
    end

    # A candidate process can time the original and replacement entry points
    # against the exact same materialized matrix.  The validation calls above
    # warm both libraries, so this path avoids a second N=10 matrix build.  AB
    # and BA orders alternate to reduce cache, frequency, and ordering bias.
    elapsed = Float64[]
    cpu_elapsed = Float64[]
    effective_cores = Float64[]
    if opt.reference_repeats > 0
        reference_elapsed = Float64[]
        reference_cpu_elapsed = Float64[]
        reference_effective_cores = Float64[]

        for warmup in 1:opt.warmup
            libraries = isodd(warmup) ? (original, selected) : (selected, original)
            for library in libraries
                native_vecprod!(output, hmat, input, library, opt.threads)
            end
        end
        for repeat in 1:opt.reference_repeats
            calls = isodd(repeat) ?
                ((:reference, original), (:candidate, selected)) :
                ((:candidate, selected), (:reference, original))
            for (label, library) in calls
                _, seconds, cpu_seconds, busy_cores = measured() do
                    native_vecprod!(output, hmat, input, library, opt.threads)
                end
                if label == :reference
                    push!(reference_elapsed, seconds)
                    push!(reference_cpu_elapsed, cpu_seconds)
                    push!(reference_effective_cores, busy_cores)
                else
                    push!(elapsed, seconds)
                    push!(cpu_elapsed, cpu_seconds)
                    push!(effective_cores, busy_cores)
                end
                @printf("paired_matvec repeat=%d order=%s kernel=%s seconds=%.9f cpu_seconds=%.9f effective_cores=%.6f utilization=%.6f checksum=%.17g\n",
                    repeat, isodd(repeat) ? "AB" : "BA", String(label),
                    seconds, cpu_seconds, busy_cores,
                    busy_cores / opt.threads, sum(abs2, output))
            end
        end
        reference_order = sortperm(reference_elapsed)
        reference_median_index =
            reference_order[(length(reference_order)+1)÷2]
        @printf("reference_summary kernel=baseline threads=%d median_seconds=%.9f median_cpu_seconds=%.9f median_effective_cores=%.6f median_utilization=%.6f min_seconds=%.9f max_seconds=%.9f\n",
            opt.threads,
            reference_elapsed[reference_median_index],
            reference_cpu_elapsed[reference_median_index],
            reference_effective_cores[reference_median_index],
            reference_effective_cores[reference_median_index] / opt.threads,
            minimum(reference_elapsed), maximum(reference_elapsed))
        candidate_order = sortperm(elapsed)
        candidate_median_index = candidate_order[(length(candidate_order)+1)÷2]
        @printf("paired_summary threads=%d repeats=%d speedup=%.9f\n",
            opt.threads, opt.reference_repeats,
            reference_elapsed[reference_median_index] /
                elapsed[candidate_median_index])
    else
        for _ in 1:opt.warmup
            native_vecprod!(output, hmat, input, selected, opt.threads)
        end
        for repeat in 1:opt.repeats
            _, seconds, cpu_seconds, busy_cores = measured() do
                native_vecprod!(output, hmat, input, selected, opt.threads)
            end
            push!(elapsed, seconds)
            push!(cpu_elapsed, cpu_seconds)
            push!(effective_cores, busy_cores)
            @printf("matvec_repeat=%d seconds=%.9f cpu_seconds=%.9f effective_cores=%.6f utilization=%.6f checksum=%.17g\n",
                    repeat, seconds, cpu_seconds, busy_cores,
                    busy_cores / opt.threads, sum(abs2, output))
        end
    end
    order = sortperm(elapsed)
    median_index = order[(length(order)+1)÷2]
    median_seconds = elapsed[median_index]
    median_cpu_seconds = cpu_elapsed[median_index]
    median_effective_cores = effective_cores[median_index]
    rss = rss_fields()
    @printf("probe_summary nm=%d sector=%s kernel=%s group_size=%d threads=%d dim=%d nel=%d workspace_seconds=%.6f workspace_cpu_seconds=%.6f workspace_effective_cores=%.6f operator_seconds=%.6f operator_cpu_seconds=%.6f operator_effective_cores=%.6f median_seconds=%.9f median_cpu_seconds=%.9f median_effective_cores=%.6f median_utilization=%.6f min_seconds=%.9f max_seconds=%.9f vmrss_kib=%d vmhwm_kib=%d\n",
        opt.nm, opt.sector, opt.kernel, opt.group_size, opt.threads,
        hmat.dimd, hmat.nel,
        workspace_seconds, workspace_cpu_seconds, workspace_cores,
        operator_seconds, operator_cpu_seconds, operator_cores,
        median_seconds, median_cpu_seconds, median_effective_cores,
        median_effective_cores / opt.threads,
        minimum(elapsed), maximum(elapsed), get(rss,"VmRSS",-1),
        get(rss,"VmHWM",-1))
    if cost_model !== nothing
        modeled_gbytes_per_second = Float64(cost_model.algorithmic_bytes) /
            median_seconds / 1.0e9
        streaming_floor_gbytes_per_second = Float64(cost_model.streaming_floor_bytes) /
            median_seconds / 1.0e9
        arithmetic_intensity = Float64(cost_model.flops) /
            Float64(cost_model.algorithmic_bytes)
        @printf("kernel_cost_model kind=grouped-reuse-algorithmic-v1 diagonal_entries=%d offdiagonal_entries=%d groups=%d flops=%s streaming_floor_bytes=%s algorithmic_bytes=%s\n",
            cost_model.diagonal_entries, cost_model.offdiagonal_entries,
            cost_model.groups, string(cost_model.flops),
            string(cost_model.streaming_floor_bytes),
            string(cost_model.algorithmic_bytes))
        @printf("kernel_roofline_model modeled_gbytes_per_second=%.9f streaming_floor_gbytes_per_second=%.9f arithmetic_intensity_flop_per_byte=%.12f hardware_counter_measured=false\n",
            modeled_gbytes_per_second, streaming_floor_gbytes_per_second,
            arithmetic_intensity)
    end
end

abspath(PROGRAM_FILE) == abspath(@__FILE__) && main()
