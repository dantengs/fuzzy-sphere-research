module ScanPerformance

using FuzzifiED, FuzzifiED.SO3lver, LinearAlgebra, Random, SHA, TOML, Dates
export initialize, stage, benchmark_build, benchmark_action

const OUTPUT = Ref("")
const RUN = Ref("")
const EXCLUSIVE_CORES = Ref(0)
const SMOKE_MODE = Ref(false)
const ERROR_TOL = 1e-10
const BUILD_COUNTS = [1, 4, 8, 16, 32, 64]
const ACTION_COUNTS = [1, 4, 8, 16, 32, 64, 128, 256]
const SMOKE_COUNTS = [1, 2, 4]

struct Timespec
    seconds::Int64
    nanoseconds::Int64
end

function process_cpu()
    if Sys.islinux()
        t = Ref(Timespec(0, 0))
        ccall(:clock_gettime, Cint, (Cint, Ref{Timespec}), 2, t) == 0 || error("process CPU clock failed")
        return t[].seconds + t[].nanoseconds * 1e-9
    elseif Sys.iswindows()
        creation, exit, kernel, user = (Ref{UInt64}(0) for _ in 1:4)
        handle = ccall((:GetCurrentProcess, "kernel32"), Ptr{Cvoid}, ())
        ok = ccall((:GetProcessTimes, "kernel32"), Int32,
            (Ptr{Cvoid}, Ref{UInt64}, Ref{UInt64}, Ref{UInt64}, Ref{UInt64}),
            handle, creation, exit, kernel, user)
        ok != 0 || error("process CPU clock failed")
        return Float64(kernel[] + user[]) * 1e-7
    end
    error("Process CPU measurements support Linux and Windows")
end

function write_receipt(path, row)
    isfile(path) && error("Performance receipt already exists: $path; resume must reuse saved settings")
    mkpath(dirname(path))
    open(path, "w") do io
        TOML.print(io, row; sorted = true)
    end
end

function initialize(out)
    OUTPUT[] = abspath(out)
    mkpath(OUTPUT[])
    RUN[] = "$(getpid())_$(time_ns())"
    EXCLUSIVE_CORES[] = parse(Int, get(ENV, "TUNING_EXCLUSIVE_PHYSICAL_CORES", "0"))
    EXCLUSIVE_CORES[] >= 0 || error("TUNING_EXCLUSIVE_PHYSICAL_CORES must be nonnegative")
    # An unset allocation size is unknown, not inferred from the Julia thread pool.
    row = Dict{String,Any}("run" => RUN[], "created" => string(now()),
        "julia_threads" => Threads.nthreads(), "exclusive_physical_cores" => EXCLUSIVE_CORES[],
        "exclusive_denominator_source" => EXCLUSIVE_CORES[] > 0 ? "TUNING_EXCLUSIVE_PHYSICAL_CORES" : "unknown",
        "cpu_clock" => Sys.iswindows() ? "GetProcessTimes kernel+user" : "CLOCK_PROCESS_CPUTIME_ID",
        "blas" => string(BLAS.get_config()), "helper_sha256" => bytes2hex(sha256(read(@__FILE__))),
        "cpu_interpretation" => "busy_cores=process_CPU_seconds/wall_seconds; includes all process threads and GC; no clipping",
        "selected_interpretation" => "selected_utilization divides by requested workers, not exclusive node cores",
        "benchmarks_enabled" => get(ENV, "TUNING_BENCHMARK", "1") != "0")
    if Sys.islinux()
        row["cpu_affinity"] = join(filter(s -> startswith(s, "Cpus_allowed_list:"), readlines("/proc/self/status")), " ")
    end
    process_cpu() # Fail visibly rather than substitute wall time for CPU time.
    write_receipt(joinpath(OUTPUT[], "perf_runtime_" * RUN[] * ".toml"), row)
    nothing
end

function metrics(t, cpu, workers)
    busy = t.time > 0 ? cpu / t.time : NaN
    Dict{String,Any}("wall_seconds" => t.time, "process_cpu_seconds" => cpu,
        "busy_cores" => busy, "selected_workers" => workers,
        "selected_utilization_fraction" => workers > 0 ? busy / workers : NaN,
        "exclusive_physical_cores" => EXCLUSIVE_CORES[],
        "exclusive_utilization_fraction" => EXCLUSIVE_CORES[] > 0 ? busy / EXCLUSIVE_CORES[] : NaN,
        "gc_seconds" => t.gctime, "allocated_bytes" => t.bytes)
end

function measure(f, workers)
    cpu = process_cpu()
    t = @timed f()
    t.value, metrics(t, process_cpu() - cpu, workers)
end

"""Measure an entire stage; supports `stage("label") do ... end`. Never changes f's result."""
function stage(f, label; native_threads = FuzzifiED.NumThreads, blas_threads = BLAS.get_num_threads())
    isempty(OUTPUT[]) && error("Call ScanPerformance.initialize(out) first")
    workers = max(native_threads, blas_threads)
    start, cpu = time_ns(), process_cpu()
    row = Dict{String,Any}("run" => RUN[], "label" => string(label), "status" => "failed",
        "native_threads" => native_threads, "blas_threads" => blas_threads)
    try
        value, m = measure(f, workers)
        merge!(row, m)
        row["status"] = "completed"
        return value
    catch err
        row["wall_seconds"] = (time_ns() - start) * 1e-9
        row["process_cpu_seconds"] = process_cpu() - cpu
        row["error"] = sprint(showerror, err)
        rethrow()
    finally
        open(joinpath(OUTPUT[], "perf_stages.toml"), "a") do io
            TOML.print(io, Dict("stages" => [row]); sorted = true)
        end
        fields = ["run", "label", "status", "wall_seconds", "process_cpu_seconds", "busy_cores",
            "native_threads", "blas_threads", "selected_workers", "selected_utilization_fraction",
            "exclusive_physical_cores", "exclusive_utilization_fraction", "gc_seconds", "allocated_bytes"]
        tsv = joinpath(OUTPUT[], "perf_stages.tsv")
        first = !isfile(tsv)
        open(tsv, "a") do io
            first && println(io, join(fields, '\t'))
            println(io, join((replace(string(get(row, key, "unavailable")), '\t' => ' ', '\n' => ' ') for key in fields), '\t'))
        end
        println("PERF_STAGE ", label, " status=", row["status"], " wall=", row["wall_seconds"], " CPU=", row["process_cpu_seconds"])
        flush(stdout)
    end
end

function array_hash(A)
    # Dense inputs only. Hash without serializing/copying an entire segment basis.
    context = SHA.SHA2_256_CTX()
    SHA.update!(context, codeunits(string(eltype(A), ':', size(A))))
    SHA.update!(context, reinterpret(UInt8, vec(A)))
    bytes2hex(SHA.digest!(context))
end

median_value(xs) = (s = sort(xs); n = length(s); isodd(n) ? s[(n+1)÷2] : (s[n÷2] + s[n÷2+1])/2)
counts(wanted) = filter(n -> n <= Threads.nthreads(), wanted)
enabled() = get(ENV, "TUNING_BENCHMARK", "1") != "0"
is_smoke(N) = N <= 6
function check_output(y, reference)
    size(y) == size(reference) || error("Benchmark output shape changed")
    e = norm(y - reference)
    rel = e / max(norm(reference), 1.0)
    isfinite(rel) && rel <= ERROR_TOL || error("Full output accuracy gate failed: relative error=$rel")
    Dict("full_error_norm" => e, "scaled_error" => rel, "reference_norm" => norm(reference), "gate" => ERROR_TOL)
end

function sweep(f, reference, candidates, reps)
    samples = Dict{String,Any}[]
    for n in candidates
        check_output(f(n), reference) # warm every setting, excluded from timings
    end
    for pass in 1:reps
        order = isodd(pass) ? candidates : reverse(candidates)
        for n in order
            value, row = measure(() -> f(n), n)
            merge!(row, check_output(value, reference))
            row["threads"] = n; row["pass"] = pass
            row["order"] = isodd(pass) ? "forward" : "reverse"
            push!(samples, row)
        end
    end
    summaries = [Dict("threads" => n,
        "median_wall_seconds" => median_value([r["wall_seconds"] for r in samples if r["threads"] == n])) for n in candidates]
    summaries, samples
end

function choose(scores)
    best = minimum(values(scores))
    minimum(n for (n, score) in scores if score <= 1.05best)
end

function benchmark_build(N, spaces, out)
    isempty(OUTPUT[]) && initialize(out)
    abspath(out) == OUTPUT[] || error("Benchmark output differs from initialize")
    SMOKE_MODE[] = is_smoke(N)
    candidates = counts(is_smoke(N) ? SMOKE_COUNTS : BUILD_COUNTS)
    if !enabled()
        native = parse(Int, get(ENV, "TUNING_BUILD_NATIVE", "1"))
        blas = parse(Int, get(ENV, "TUNING_BUILD_BLAS", "1"))
        1 <= native <= Threads.nthreads() && 1 <= blas <= Threads.nthreads() || error("Disabled benchmark thread settings outside Julia pool")
        write_receipt(joinpath(out, "perf_build.toml"), Dict("status" => "disabled", "N" => N,
            "selected_native_threads" => native, "selected_blas_threads" => blas))
        return (native_threads = native, blas_threads = blas)
    end
    saved_blas = BLAS.get_num_threads()
    groups = Dict{String,Any}[]
    native_scores = Dict(n => 0.0 for n in candidates)
    blas_scores = Dict(n => 0.0 for n in candidates)
    reps = is_smoke(N) ? 2 : 3
    try
        for group in 1:min(2, length(spaces))
            sg = spaces[group]
            indices = filter(j -> size(sg.sts[j], 1) > 0 && size(sg.sts[j], 2) > 0, eachindex(sg.sts))
            isempty(indices) && continue
            j = indices[argmax([length(sg.sts[i]) for i in indices])]
            stf = sg.sts[j]
            ncol = min(64, size(stf, 2))
            std = Matrix(stf[:, 1:ncol])
            ell = min(2, N - 1)
            terms = GetComponent(GetDensityMod(N, 2, [1 0; 0 1]), ell, 0)
            BLAS.set_num_threads(1)
            opmat = stage("perf_density_OpMat_group$(group-1)"; native_threads = 1) do
                OpMat(Operator(sg.bs[j], terms); num_th = 1, disp_std = false)
            end
            reference = *(opmat, std; num_th = 1)
            ns, nt = sweep(n -> *(opmat, std; num_th = n), reference, candidates, reps)
            contraction = stf' * reference
            bs, bt = sweep(contraction, candidates, reps) do n
                BLAS.set_num_threads(n)
                stf' * reference
            end
            for r in ns; native_scores[r["threads"]] += r["median_wall_seconds"]; end
            for r in bs; blas_scores[r["threads"]] += r["median_wall_seconds"]; end
            push!(groups, Dict("group" => group-1, "sector_index" => j, "sector" => collect(sg.sec[:,j]),
                "full_state_shape" => collect(size(stf)), "source_columns" => ncol,
                "harmonic_l" => ell, "harmonic_m" => 0, "flavour_matrix" => "identity2",
                "source_input_sha256" => array_hash(std), "final_basis_sha256" => array_hash(stf),
                "native_summary" => ns, "native_samples" => nt, "blas_summary" => bs, "blas_samples" => bt))
        end
    finally
        BLAS.set_num_threads(saved_blas)
    end
    isempty(groups) && error("No nonempty segment basis available for build benchmark")
    native, blas = choose(native_scores), choose(blas_scores)
    row = Dict("status" => "passed", "N" => N, "groups" => groups, "candidates" => candidates,
        "repetitions" => reps, "selection_rule" => "fewest threads within 5% of minimum sum of group median times",
        "scope" => "representative density OpMat times at most64 actual source columns; full final basis adjoint contraction; not full-build optimality",
        "OpMat_construction" => "profiled once at1 native thread; excluded from thread-selection score",
        "selected_native_threads" => native, "selected_blas_threads" => blas)
    write_receipt(joinpath(out, "perf_build.toml"), row)
    println("PERF_BUILD selected native=$native BLAS=$blas"); flush(stdout)
    (native_threads = native, blas_threads = blas)
end

function benchmark_action(H, C, out, name)
    isempty(OUTPUT[]) && initialize(out)
    abspath(out) == OUTPUT[] || error("Benchmark output differs from initialize")
    occursin(r"^[A-Za-z0-9_]+$", string(name)) || error("Unsafe action benchmark name")
    candidates = counts(SMOKE_MODE[] ? SMOKE_COUNTS : ACTION_COUNTS)
    if !enabled()
        workers = parse(Int, get(ENV, "TUNING_ACTION_THREADS", "1"))
        1 <= workers <= Threads.nthreads() || error("Action threads outside Julia pool")
        write_receipt(joinpath(out, "perf_action_$(name).toml"), Dict("status" => "disabled", "selected_workers" => workers))
        return workers
    end
    dim = H.cpspd.dim
    dim == C.cpspd.dim || error("H and C input dimensions differ")
    x = normalize!(randn(MersenneTwister(5050010), Float64, dim))
    saved_blas = BLAS.get_num_threads()
    reps = SMOKE_MODE[] ? 2 : 3
    local hs, ht, cs, ct
    try
        BLAS.set_num_threads(1)
        href, cref = *(H, x; num_th = 1), *(C, x; num_th = 1)
        hs, ht = sweep(n -> *(H, x; num_th = n), href, candidates, reps)
        cs, ct = sweep(n -> *(C, x; num_th = n), cref, candidates, reps)
    finally
        BLAS.set_num_threads(saved_blas)
    end
    hm = Dict(r["threads"] => r["median_wall_seconds"] for r in hs)
    cm = Dict(r["threads"] => r["median_wall_seconds"] for r in cs)
    # Most calls are H Lanczos/certification, while C is evaluated for returned states.
    scores = Dict(n => 0.9hm[n] + 0.1cm[n] for n in candidates)
    workers = choose(scores)
    row = Dict("status" => "passed", "name" => string(name), "dimension" => dim,
        "input_sha256" => array_hash(x), "H_coeff_sha256" => array_hash(H.coeff), "C_coeff_sha256" => array_hash(C.coeff),
        "coefficient_contract" => "caller must set physical initial g before benchmarking; coefficients never changed here",
        "candidates" => candidates, "repetitions" => reps, "H_weight" => 0.9, "C_weight" => 0.1,
        "selection_rule" => "fewest threads within5% of min(0.9*median_H_seconds+0.1*median_C_seconds)",
        "selected_workers" => workers, "H_individual_workers" => choose(hm), "C_individual_workers" => choose(cm),
        "H_selected_seconds" => hm[workers], "C_selected_seconds" => cm[workers],
        "H_summary" => hs, "H_samples" => ht, "C_summary" => cs, "C_samples" => ct)
    write_receipt(joinpath(out, "perf_action_$(name).toml"), row)
    println("PERF_ACTION $name selected=$workers H=$(hm[workers]) C=$(cm[workers])"); flush(stdout)
    workers
end

end # module
