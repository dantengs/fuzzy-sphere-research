#!/usr/bin/env julia

# Benchmark one physical block of the pinned upstream SO3lver SO(5) DQCP example.
# Run with --project=upstream/FuzzifiED.jl after instantiating that project.
using FuzzifiED
using FuzzifiED.SO3lver
using LinearAlgebra
using Random
using Serialization
using SHA
using TOML

length(ARGS) in (1, 2, 3, 4, 5, 6, 7) ||
    error("usage: benchmark_so5_dqcp.jl output.toml [N=4] [spin1=0] [spin2=0] [2L=0] [nev=2] [reference.toml]")
output = abspath(ARGS[1])
nm = length(ARGS) >= 2 ? parse(Int, ARGS[2]) : 4
si = length(ARGS) >= 3 ? parse(Int, ARGS[3]) : 0
sj = length(ARGS) >= 4 ? parse(Int, ARGS[4]) : 0
ltot = length(ARGS) >= 5 ? parse(Int, ARGS[5]) : 0
nev = length(ARGS) >= 6 ? parse(Int, ARGS[6]) : 2
reference = length(ARGS) == 7 ? TOML.parsefile(ARGS[7]) : nothing
v0 = parse(Float64, get(ENV, "SO3LVER_V0", "-0.9"))
nm >= 2 || error("N must be at least 2")
nm <= 6 || get(ENV, "SO3LVER_ALLOW_LARGE", "0") == "1" ||
    error("N>6 requires SO3LVER_ALLOW_LARGE=1 to prevent an accidental large run")
0 <= si <= 2 && 0 <= sj <= 2 || error("segment spin must be in 0:2")
ltot >= 0 && iseven(ltot) || error("2L must be a nonnegative even integer")
nev >= 1 || error("nev must be positive")

FuzzifiED.ElementType = Float64
FuzzifiED.NumThreads = Threads.nthreads()
BLAS.set_num_threads(parse(Int, get(ENV, "SO3LVER_BLAS_THREADS", "1")))

const archive_sha256 = "f3f4dfcd18a10c908db02de809674707725b07ee111bb161c5ed4acac4753dd8"
benchmark_root = normpath(get(ENV, "SO3LVER_ROOT", joinpath(@__DIR__, "..")))
archive = normpath(joinpath(benchmark_root, "upstream",
    "FuzzifiED-877d1403f97a7044645af48df5caa8cd0e211a8a.tar.gz"))
isfile(archive) || error("pinned upstream archive is missing: $archive")
bytes2hex(open(sha256, archive)) == archive_sha256 || error("pinned archive SHA-256 differs")
source = normpath(get(ENV, "SO3LVER_SOURCE", joinpath(benchmark_root, "upstream",
    "FuzzifiED.jl", "src", "FuzzifiED.jl")))
realpath(pathof(FuzzifiED)) == realpath(source) ||
    error("FuzzifiED was not loaded from the requested source")
comp_sources = unique(realpath(String(m.file)) for m in methods(BuildCompOperator)
    if endswith(String(m.file), "comp_operator.jl"))
length(comp_sources) == 1 || error("cannot identify a unique loaded comp_operator.jl")
comp_source = only(comp_sources)
expected_comp_source = realpath(joinpath(dirname(source), "so3lver", "core", "comp_operator.jl"))
comp_source == expected_comp_source || error("loaded composite-operator method uses another source")
basis_input = get(ENV, "SO3LVER_BASIS_INPUT", "")
basis_output = get(ENV, "SO3LVER_BASIS_OUTPUT", "")
basis_input_hash = isempty(basis_input) ? "" : bytes2hex(open(sha256, basis_input))
model_description = "N=$nm;V0=$v0;two_L=$ltot;segment_spins=$si,$sj;H=H_nn+V0*H_pair;C=unprojected"
run_start_ns = time_ns()
result = Dict{String,Any}(
    "status" => "running", "N" => nm, "ne" => 2nm, "segment_spins" => [si, sj],
    "two_L" => ltot, "L" => ltot / 2, "V0" => v0,
    "hamiltonian" => "H_nn + V0 H_pair", "C_character" => "unprojected",
    "model_description_sha256" => bytes2hex(sha256(model_description)),
    "nev_requested" => nev, "threads" => Threads.nthreads(),
    "host" => gethostname(), "process_id" => getpid(),
    "blas_threads" => BLAS.get_num_threads(), "julia_version" => string(VERSION),
    "fuzzified_source" => string(pathof(FuzzifiED)),
    "comp_operator_method_source" => comp_source,
    "comp_operator_method_source_sha256" => bytes2hex(open(sha256, comp_source)),
    "upstream_commit" => "877d1403f97a7044645af48df5caa8cd0e211a8a",
    "upstream_archive_sha256" => archive_sha256,
    "segment_basis_input" => basis_input,
    "segment_basis_input_sha256" => basis_input_hash,
    "segment_basis_output" => basis_output,
    "segment_basis_output_sha256" => "",
    "stages" => Dict{String,Any}(),
)

function save_result!()
    mkpath(dirname(output))
    open(output, "w") do io
        TOML.print(io, result)
    end
end

function live_rss_bytes()
    Sys.islinux() || return -1
    for line in eachline("/proc/self/status")
        startswith(line, "VmRSS:") || continue
        return 1024 * parse(Int, split(line)[2])
    end
    return -1
end

struct CTimeSpec
    tv_sec::Int64
    tv_nsec::Int64
end

function process_cpu_seconds()
    Sys.islinux() || return -1.0
    ts = Ref{CTimeSpec}()
    ccall(:clock_gettime, Cint, (Cint, Ref{CTimeSpec}), 2, ts) == 0 ||
        error("clock_gettime(CLOCK_PROCESS_CPUTIME_ID) failed")
    return ts[].tv_sec + ts[].tv_nsec * 1e-9
end

function payload_inventory(segspaces, segops, cpop, nev)
    seen = IdDict{Any,Bool}()
    function matrix_bytes(mat)
        haskey(seen, mat) && return 0
        seen[mat] = true
        return length(mat) * sizeof(eltype(mat))
    end
    sts_bytes = 0
    sts1_bytes = 0
    for space in segspaces
        for i in eachindex(space.sts)
            isassigned(space.sts, i) && (sts_bytes += matrix_bytes(space.sts[i]))
        end
        for i in eachindex(space.sts1)
            isassigned(space.sts1, i) && (sts1_bytes += matrix_bytes(space.sts1[i]))
        end
    end
    block_bytes = 0
    block_index_bytes = 0
    seen_ops = IdDict{Any,Bool}()
    for op in segops
        haskey(seen_ops, op) && continue
        seen_ops[op] = true
        for outer in op.elmat
            block_index_bytes += length(outer) * sizeof(Ptr{Nothing})
            for i in eachindex(outer)
                isassigned(outer, i) && (block_bytes += matrix_bytes(outer[i]))
            end
        end
    end
    ninej_bytes = 0
    for channel in cpop.mat9j, mat in channel
        ninej_bytes += matrix_bytes(mat)
    end
    metadata_bytes = length(cpop.colptr) * sizeof(Int64) +
                     sum(length(x) for x in cpop.rowid) * sizeof(Int64) +
                     sum(length(x) for x in cpop.idel) * sizeof(Int64) +
                     length(cpop.wklist) * 3 * sizeof(Int64)
    dim = cpop.cpspf.dim
    maxblk = maximum((ptrs[i + 1] - ptrs[i] for ptrs in cpop.cpspf.ptr_st
                      for i in 1:(length(ptrs) - 1)); init=0)
    worker_counts = (1, 4, 16, 64)
    return Dict{String,Any}(
        "retained_segment_sts_matrix_bytes" => sts_bytes,
        "retained_segment_sts1_matrix_bytes" => sts1_bytes,
        "segment_operator_inner_block_matrix_bytes" => block_bytes,
        "segment_operator_outer_block_index_bytes" => block_index_bytes,
        "composite_ninej_matrix_bytes" => ninej_bytes,
        "connectivity_metadata_bytes" => metadata_bytes,
        "one_float64_output_bytes" => 8 * dim,
        "pinned_full_output_partials_bytes" =>
            Dict(string(w) => 8 * dim * w for w in worker_counts),
        "channel_primary_scratch_bytes" =>
            Dict(string(w) => 8 * maxblk * w for w in worker_counts),
        "krylov_ncv_vector_payload_bytes" => 8 * dim * max(20, 2nev),
        "summarysize_selected_compoperator_graph_bytes" => Base.summarysize(cpop),
        "summarysize_all_casimir_segment_spaces_bytes" => Base.summarysize(segspaces),
    )
end

function stage!(f, name)
    cpu_before = process_cpu_seconds()
    value, seconds, bytes, gc_seconds, _ = @timed f()
    cpu_used = process_cpu_seconds() - cpu_before
    live_rss = live_rss_bytes()
    peak_rss = Sys.maxrss()
    result["stages"][name] = Dict(
        "seconds" => seconds, "allocated_bytes" => bytes,
        "gc_seconds" => gc_seconds, "process_live_rss_bytes" => live_rss,
        "process_peak_rss_bytes" => peak_rss,
        "process_cpu_seconds" => cpu_used,
        "mean_active_cores" => seconds > 0 ? cpu_used / seconds : 0.0,
    )
    save_result!()
    println("END ", name, " seconds=", round(seconds; digits=4),
            " peak_rss_gib=", round(Sys.maxrss() / 2.0^30; digits=3))
    flush(stdout)
    return value
end

function check_reference!(key, actual; rtol=1e-9, atol=1e-9)
    reference === nothing && return
    haskey(reference, key) || error("reference lacks $key")
    expected = reference[key]
    length(actual) == length(expected) || error("$key length differs from reference")
    all(isapprox.(actual, expected; rtol, atol)) || error("$key differs from reference")
end

save_result!()
try
    cpd_hmt, qnd_pt, sec_pt, sec_tot, tms_lzlp_pt, tms_c2 = stage!("model_setup") do
        ne = 2nm
        s = (nm - 1) / 2
        qnd_pt = [GetNeQNDiag(ne), GetLz2QNDiag(nm, 2),
                  GetFlavQNDiag(nm, 2, [1, -1])]
        sec_pt = stack([[ne1, ((nm + 1) * ne1) % 2, 0] for ne1 = 0:ne])
        sec_tot = [ne, 0, 0]
        Δ = GetPairingMod(nm, 2, [0 1; 0 0])
        n = GetDensityMod(nm, 2, [1 0; 0 1])
        cpd_nn = SingleSegCouple(2, 1, GetDenIntTerms(nm, 2), [0, 0, 0]) +
                 SingleSegCouple(2, 2, GetDenIntTerms(nm, 2), [0, 0, 0]) +
                 2 * CoupleDecomps([n, n], ConvPsPot(RecoupleAngMom(s, [1]))...,
                                   [0 0; 0 0; 0 0])
        cpd_ΔΔ = SingleSegCouple(2, 1, GetPairIntTerms(nm, 2, [0 1; 0 0]), [0, 0, 0]) +
                 SingleSegCouple(2, 2, GetPairIntTerms(nm, 2, [0 1; 0 0]), [0, 0, 0]) +
                 CoupleDecomps([Δ', Δ], ConvPsPot(s, [1])..., [2 -2; 0 0; 0 0]) +
                 CoupleDecomps([Δ, Δ'], ConvPsPot(s, [1])..., [-2 2; 0 0; 0 0])
        (cpd_nn + v0 * cpd_ΔΔ, qnd_pt, sec_pt, sec_tot,
         GetLzLpTerms(nm, 2), GetC2Terms(nm, 2, :SU))
    end

    s_rng = collect(0:2)
    c2_rng = [Float64[s * (s + 1)] for s in s_rng]
    sgsp = stage!("segment_basis") do
        if haskey(ENV, "SO3LVER_BASIS_INPUT")
            deserialize(ENV["SO3LVER_BASIS_INPUT"])
        else
            BuildSegSpaces(2nm, sec_pt, qnd_pt, tms_lzlp_pt, tms_c2, c2_rng)
        end
    end
    if haskey(ENV, "SO3LVER_BASIS_OUTPUT")
        serialize(ENV["SO3LVER_BASIS_OUTPUT"], sgsp)
        result["segment_basis_output_sha256"] =
            bytes2hex(open(sha256, ENV["SO3LVER_BASIS_OUTPUT"]))
    end
    length(sgsp) == 3 && all(space.sec == sec_pt for space in sgsp) ||
        error("serialized segment basis does not match the requested sectors")
    selected = [sgsp[si + 1], sgsp[sj + 1]]
    result["segment_dimensions"] = [space.ptr_st[end][end] - 1 for space in selected]
    result["segment_raw_sector_dimensions"] = [b.dim for b in sgsp[1].bs]
    cpsp = stage!("composite_basis") do
        BuildCompSpace(selected, sec_tot, ltot)
    end
    result["dimension"] = cpsp.dim
    result["composite_sectors"] = size(cpsp.idsec, 2)
    result["composite_channels"] = cpsp.nch
    result["composite_idsec"] = vec(cpsp.idsec)
    result["composite_ptr_st"] = cpsp.ptr_st
    result["maximum_composite_channel_dimension"] =
        maximum((ptrs[i + 1] - ptrs[i] for ptrs in cpsp.ptr_st
                 for i in 1:(length(ptrs) - 1)); init=0)
    result["estimated_float64_output_bytes"] = 8 * cpsp.dim
    result["estimated_64_full_output_partials_bytes"] = 8 * cpsp.dim * 64
    cpsp.dim >= nev || error("block dimension $(cpsp.dim) is smaller than nev=$nev")
    reference === nothing || cpsp.dim == reference["dimension"] ||
        error("composite dimension differs from reference")
    if reference !== nothing && haskey(reference, "composite_idsec")
        for key in ("composite_sectors", "composite_channels",
                    "composite_idsec", "composite_ptr_st")
            result[key] == reference[key] || error("$key differs from reference")
        end
    end
    if reference !== nothing
        expected_basis_hash = get(reference, "segment_basis_output_sha256", "")
        isempty(expected_basis_hash) &&
            (expected_basis_hash = get(reference, "segment_basis_input_sha256", ""))
        !isempty(expected_basis_hash) && basis_input_hash == expected_basis_hash ||
            error("segment basis SHA-256 differs from reference")
    end
    save_result!()

    if get(ENV, "SO3LVER_DRY_BASIS", "0") == "1"
        result["status"] = "basis_preflight_complete"
        save_result!()
        println("BASIS_PREFLIGHT_DIM ", cpsp.dim)
        exit(0)
    end

    sgop = stage!("segment_operator_build") do
        BuildSegOperators(selected, cpd_hmt)
    end
    cpop = stage!("composite_operator_build") do
        BuildCompOperator(cpsp, cpd_hmt, sgop)
    end
    result["composite_operator_pairs"] = sum(length, cpop.rowid)
    if result["composite_operator_pairs"] <= 10_000
        result["connectivity_colptr"] = vec(cpop.colptr)
        result["connectivity_rowid"] = cpop.rowid
        result["connectivity_idel"] = [vec(block) for block in cpop.idel]
        if reference !== nothing && haskey(reference, "connectivity_colptr")
            for key in ("connectivity_colptr", "connectivity_rowid", "connectivity_idel")
                result[key] == reference[key] || error("$key differs from reference")
            end
        end
    end
    if get(ENV, "SO3LVER_PAYLOAD_INVENTORY", "0") == "1"
        try
            result["payload_inventory"] = payload_inventory(sgsp, sgop, cpop, nev)
            result["payload_inventory_status"] = "complete"
        catch inventory_error
            result["payload_inventory_status"] = "failed"
            result["payload_inventory_error"] = sprint(showerror, inventory_error)
            @warn "payload inventory failed" exception=(inventory_error, catch_backtrace())
        end
        save_result!()
    end
    if get(ENV, "SO3LVER_DRY_OPERATOR", "0") == "1"
        result["operator_summarysize_bytes"] = Base.summarysize(cpop)
        result["status"] = "operator_preflight_complete"
        save_result!()
        println("OPERATOR_PREFLIGHT_PAIRS ", result["composite_operator_pairs"])
        exit(0)
    end
    nrebuild = parse(Int, get(ENV, "SO3LVER_OPERATOR_REBUILDS", "5"))
    nrebuild >= 0 || error("SO3LVER_OPERATOR_REBUILDS must be nonnegative")
    result["composite_operator_rebuilds"] = nrebuild
    if nrebuild > 0
        cpop = stage!("composite_operator_rebuilds") do
            last = cpop
            for _ = 1:nrebuild
                last = BuildCompOperator(cpsp, cpsp, cpd_hmt, sgop, 0;
                                         disp_std=false)
            end
            last
        end
        result["composite_operator_rebuild_seconds_each"] =
            result["stages"]["composite_operator_rebuilds"]["seconds"] / nrebuild
        result["composite_operator_rebuild_allocated_bytes_each"] =
            result["stages"]["composite_operator_rebuilds"]["allocated_bytes"] / nrebuild
    end

    Random.seed!(20260923 + nm + 101si + 1009sj + 10007ltot)
    x = randn(cpsp.dim)
    x ./= norm(x)
    result["probe_vector_sha256"] = bytes2hex(sha256(reinterpret(UInt8, x)))
    nprobe = parse(Int, get(ENV, "SO3LVER_NPROBE", "10"))
    nprobe >= 1 || error("SO3LVER_NPROBE must be positive")
    result["matvec_repetitions"] = nprobe
    y = similar(x)
    if haskey(ENV, "SO3LVER_THREAD_SWEEP")
        workers_list = parse.(Int, split(ENV["SO3LVER_THREAD_SWEEP"], ','))
        isempty(workers_list) && error("empty SO3LVER_THREAD_SWEEP")
        all(w -> 1 <= w <= Threads.nthreads(), workers_list) || error("invalid sweep workers")
        length(unique(workers_list)) == length(workers_list) || error("duplicate sweep workers")
        result["sweep_workers"] = workers_list
        result["matvec_sweep"] = Dict{String,Any}()
        y_one = *(cpop, x; num_th=1)
        for workers in workers_list
            *(cpop, x; num_th=workers) # Compile and warm this worker count.
            GC.gc()
            live_before = live_rss_bytes()
            peak_before = Sys.maxrss()
            cpu_before = process_cpu_seconds()
            last_y, seconds, bytes, gc_seconds, _ = @timed begin
                yy = similar(x)
                for _ = 1:nprobe
                    yy = *(cpop, x; num_th=workers)
                end
                yy
            end
            cpu_used = process_cpu_seconds() - cpu_before
            live_after = live_rss_bytes()
            peak_after = Sys.maxrss()
            rel_to_one = norm(last_y - y_one) / max(norm(y_one), eps())
            maxabs_to_one = maximum(abs.(last_y - y_one))
            rel_to_one <= 1e-10 && maxabs_to_one <= 1e-10 ||
                error("worker-count matvec differs from one-worker matvec")
            entry = Dict{String,Any}(
                "seconds_each" => seconds / nprobe,
                "allocated_bytes_each" => bytes / nprobe,
                "gc_seconds" => gc_seconds,
                "cpu_seconds_each" => cpu_used / nprobe,
                "mean_active_cores" => seconds > 0 ? cpu_used / seconds : 0.0,
                "live_rss_before_bytes" => live_before,
                "live_rss_after_bytes" => live_after,
                "process_hwm_before_bytes" => peak_before,
                "process_hwm_after_bytes" => peak_after,
                "output_norm" => norm(last_y),
                "output_sha256" => bytes2hex(sha256(reinterpret(UInt8, last_y))),
                "relative_error_vs_one_worker" => rel_to_one,
                "maxabs_error_vs_one_worker" => maxabs_to_one,
            )
            if length(last_y) <= 50_000
                entry["output"] = collect(last_y)
                if reference !== nothing && haskey(reference, "matvec_sweep")
                    expected = reference["matvec_sweep"][string(workers)]["output"]
                    length(expected) == length(last_y) || error("sweep output length differs")
                    rel = norm(last_y - expected) / max(norm(expected), eps())
                    maxabs = maximum(abs.(last_y - expected))
                    entry["relative_error_vs_reference"] = rel
                    entry["maxabs_error_vs_reference"] = maxabs
                    rel <= 1e-10 && maxabs <= 1e-10 ||
                        error("sweep output differs from reference")
                end
            end
            result["matvec_sweep"][string(workers)] = entry
            save_result!()
            active_cores = entry["mean_active_cores"]
            println("MATVEC workers=$workers avg_ms=$(round(1000 * seconds / nprobe; digits=3)) " *
                    "allocated_mib=$(round(bytes / nprobe / 2.0^20; digits=3)) " *
                    "active_cores=$(round(active_cores; digits=2))")
            flush(stdout)
            y = last_y
        end
    else
        cpop * x  # Compile the matvec before its timed throughput loop.
        y, probe_seconds = stage!("matvec") do
            t0 = time_ns()
            yy = similar(x)
            for _ = 1:nprobe
                yy = cpop * x
            end
            (yy, (time_ns() - t0) / 1e9)
        end
        result["matvec_seconds_each"] = probe_seconds / nprobe
        result["matvec_allocated_bytes_each"] =
            result["stages"]["matvec"]["allocated_bytes"] / nprobe
    end
    result["matvec_output_sha256"] = bytes2hex(sha256(reinterpret(UInt8, y)))
    result["matvec_output_norm"] = norm(y)
    if length(y) <= 50_000
        result["matvec_output"] = collect(y)
        check_reference!("matvec_output", y; rtol=1e-10, atol=1e-10)
    elseif reference !== nothing
        error("reference comparison is limited to 50,000-dimensional small-N blocks")
    end

    if cpsp.dim <= 50_000
        probe_vectors = [
            [sin(0.3 * i) + cos(0.7 * i) for i = 1:cpsp.dim],
            [isodd(i) ? 1.0 / i : -1.0 / i for i = 1:cpsp.dim],
            [i == cld(cpsp.dim, 2) ? 1.0 : 0.0 for i = 1:cpsp.dim],
        ]
        probe_outputs = [collect(cpop * (v ./ norm(v))) for v in probe_vectors]
        result["matvec_probe_outputs"] = probe_outputs
        y_one = *(cpop, x; num_th=1)
        y_zero = *(cpop, x; num_th=0)
        result["zero_thread_clamp_relative_error"] = norm(y_zero - y_one) / max(norm(y_one), eps())
        result["zero_thread_clamp_relative_error"] <= 1e-10 ||
            error("num_th=0 differs from one-thread matvec")
        if reference !== nothing && haskey(reference, "matvec_probe_outputs")
            ref_outputs = reference["matvec_probe_outputs"]
            length(ref_outputs) == length(probe_outputs) || error("probe count differs")
            errors = [norm(probe_outputs[i] - ref_outputs[i]) /
                      max(norm(ref_outputs[i]), eps()) for i in eachindex(probe_outputs)]
            maxabs = [maximum(abs.(probe_outputs[i] - ref_outputs[i]))
                      for i in eachindex(probe_outputs)]
            result["matvec_probe_relative_errors"] = errors
            result["matvec_probe_maxabs_errors"] = maxabs
            maximum(errors) <= 1e-10 && maximum(maxabs) <= 1e-10 ||
                error("deterministic matvec probes differ from reference")
        end
    end
    save_result!()

    Random.seed!(20260923 + nm + 101si + 1009sj + 10007ltot)
    solve_workers = parse(Int, get(ENV, "SO3LVER_SOLVE_THREADS", string(Threads.nthreads())))
    1 <= solve_workers <= Threads.nthreads() || error("invalid solve worker count")
    result["solve_workers"] = solve_workers
    energies, states = stage!("eigensolve") do
        GetEigensystem(cpop, nev; issymmetric=true, tol=1e-9,
                       ncv=max(20, 2nev), num_th=solve_workers, disp_std=false)
    end
    result["nev_returned"] = length(energies)
    result["energies"] = collect(real.(energies))
    result["relative_residuals"] = [
        norm(*(cpop, states[:, i]; num_th=solve_workers) - energies[i] * states[:, i]) /
        max(1.0, abs(energies[i])) for i in eachindex(energies)
    ]
    maximum(result["relative_residuals"]) <= 1e-8 ||
        error("an eigensolver residual exceeds 1e-8")
    check_reference!("energies", result["energies"]; rtol=1e-8, atol=1e-8)
    if get(ENV, "SO3LVER_OWNER_DIAGNOSTIC", "0") == "1"
        try
            include(joinpath(@__DIR__, "diagnose_so3lver_owners.jl"))
            diag_workers = parse(Int, get(ENV, "SO3LVER_DIAG_WORKERS", "64"))
            1 <= diag_workers <= Threads.nthreads() || error("invalid diagnostic worker count")
            result["owner_diagnostic_workers"] = diag_workers
            diagnose_so3lver_owners(cpop, x; num_th=diag_workers, priority=false)
            diagnose_so3lver_owners(cpop, x; num_th=diag_workers, priority=true)
            GC.gc()
            result["owner_diagnostic_original"] =
                diagnose_so3lver_owners(cpop, x; num_th=diag_workers, priority=false)
            result["owner_diagnostic_priority"] =
                diagnose_so3lver_owners(cpop, x; num_th=diag_workers, priority=true)
            result["owner_diagnostic_status"] = "complete"
        catch diagnostic_error
            result["owner_diagnostic_status"] = "failed"
            result["owner_diagnostic_error"] = sprint(showerror, diagnostic_error)
            @warn "owner diagnostic failed" exception=(diagnostic_error, catch_backtrace())
        end
    end
    result["status"] = "complete"
    result["total_wall_seconds_after_package_load"] = (time_ns() - run_start_ns) / 1e9
    save_result!()
catch err
    result["status"] = "failed"
    result["error"] = sprint(showerror, err)
    result["total_wall_seconds_after_package_load"] = (time_ns() - run_start_ns) / 1e9
    save_result!()
    rethrow()
end
