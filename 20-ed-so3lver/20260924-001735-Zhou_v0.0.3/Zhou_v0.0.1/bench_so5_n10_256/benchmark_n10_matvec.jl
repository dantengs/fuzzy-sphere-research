#!/usr/bin/env julia

# One N=10 SO(5) DQCP block, one frozen operator and input vector, seven worker
# counts. This script neither solves eigenpairs nor modifies the production job.
using FuzzifiED
using FuzzifiED.SO3lver
using LinearAlgebra
using Serialization
using SHA
using TOML

length(ARGS) == 1 || error("usage: benchmark_n10_matvec.jl receipt.toml")
receipt_path = abspath(ARGS[1])
workers = [1, 8, 16, 32, 64, 128, 256]
Threads.nthreads() == 256 || error("start Julia with exactly 256 threads")
BLAS.set_num_threads(1)
FuzzifiED.ElementType = Float64
FuzzifiED.NumThreads = parse(Int, get(ENV, "SO5_BUILD_WORKERS", "16"))
1 <= FuzzifiED.NumThreads <= 256 || error("invalid SO5_BUILD_WORKERS")
repetitions = parse(Int, get(ENV, "SO5_REPETITIONS", "3"))
repetitions >= 1 || error("SO5_REPETITIONS must be positive")

function sha_file(path)
    bytes2hex(open(sha256, path))
end

source_path = realpath(pathof(FuzzifiED))
comp_sources = unique(realpath(String(m.file)) for m in methods(BuildCompOperator)
                      if endswith(String(m.file), "comp_operator.jl"))
length(comp_sources) == 1 || error("cannot identify loaded comp_operator.jl")
comp_source = only(comp_sources)
expected_comp_source = realpath(joinpath(dirname(source_path), "so3lver", "core", "comp_operator.jl"))
comp_source == expected_comp_source || error("BuildCompOperator was loaded from another package")
comp_sha = sha_file(comp_source)
expected_sha = get(ENV, "SO5_EXPECT_COMP_SHA", "")
isempty(expected_sha) && error("SO5_EXPECT_COMP_SHA must pin the tested matvec source")
comp_sha == expected_sha || error("matvec source SHA-256 mismatch: $comp_sha")
source_text = read(comp_source, String)
occursin("active_channels", source_text) || error("expected output-channel-owned matvec")

function status_value(field)
    Sys.islinux() || return -1
    for line in eachline("/proc/self/status")
        startswith(line, field * ":") || continue
        return 1024 * parse(Int, split(line)[2])
    end
    return -1
end

struct CTimeSpec
    tv_sec::Int64
    tv_nsec::Int64
end

function process_cpu_seconds()
    ts = Ref{CTimeSpec}()
    ccall(:clock_gettime, Cint, (Cint, Ref{CTimeSpec}), 2, ts) == 0 ||
        error("CLOCK_PROCESS_CPUTIME_ID failed")
    return ts[].tv_sec + ts[].tv_nsec * 1e-9
end

function save!(record)
    mkpath(dirname(receipt_path))
    partial = receipt_path * ".partial"
    open(partial, "w") do io
        TOML.print(io, record)
        flush(io)
    end
    mv(partial, receipt_path; force=true)
end

function stage!(f, record, name)
    cpu_before = process_cpu_seconds()
    value, seconds, bytes, gc_seconds, _ = @timed f()
    cpu = process_cpu_seconds() - cpu_before
    record["stages"][name] = Dict(
        "wall_seconds" => seconds,
        "allocated_bytes" => bytes,
        "gc_seconds" => gc_seconds,
        "process_cpu_seconds" => cpu,
        "mean_cpu_cores" => seconds > 0 ? cpu / seconds : 0.0,
        "rss_bytes_after" => status_value("VmRSS"),
        "hwm_bytes_after" => status_value("VmHWM"),
    )
    save!(record)
    rss_after = status_value("VmRSS")
    println("STAGE $name seconds=$seconds rss=$rss_after")
    flush(stdout)
    return value
end

function run_calls(cpop, x, worker_count, n)
    y = Vector{Float64}()
    for _ in 1:n
        y = *(cpop, x; num_th=worker_count)
    end
    return y
end

function fixed_probe(dim)
    denominator = 2_147_483_648
    x = [Float64(mod(i * 1_103_515_245 + 12_345, denominator)) /
         denominator - 0.5 for i in 1:dim]
    x ./= norm(x)
    return x
end

function compare_vectors(y, reference, reference_norm)
    length(y) == length(reference) || error("matvec output length mismatch")
    difference_norm2 = 0.0
    maxabs = 0.0
    @inbounds for i in eachindex(y, reference)
        difference = y[i] - reference[i]
        difference_norm2 += abs2(difference)
        maxabs = max(maxabs, abs(difference))
    end
    return sqrt(difference_norm2) / max(reference_norm, eps()), maxabs
end

function active_owner_count(cpop)
    nsec = size(cpop.cpspf.idsec, 2)
    incoming = zeros(Int, nsec)
    for (_, d, e) in cpop.wklist
        incoming[cpop.rowid[d][e]] += 1
    end
    count = 0
    for isec in 1:nsec
        incoming[isec] == 0 && continue
        for ich in eachindex(cpop.cpspf.chs[isec])
            count += cpop.cpspf.ptr_st[isec][ich] < cpop.cpspf.ptr_st[isec][ich + 1]
        end
    end
    return count
end

record = Dict{String,Any}(
    "status" => "running",
    "model" => "N=10;Ne=20;U=1;g=0.9437;H=H_nn-g*H_pair;C=unprojected",
    "N" => 10, "Ne" => 20, "g" => 0.9437,
    "segment_spins" => [1, 1], "L" => 2, "two_L" => 4,
    "source_path" => source_path,
    "comp_operator_source_path" => comp_source,
    "comp_operator_source_sha256" => comp_sha,
    "julia_version" => string(VERSION),
    "julia_threads" => Threads.nthreads(),
    "build_workers" => FuzzifiED.NumThreads,
    "blas_threads" => BLAS.get_num_threads(),
    "host" => gethostname(),
    "pid" => getpid(),
    "repetitions_per_batch" => repetitions,
    "worker_counts" => workers,
    "stages" => Dict{String,Any}(),
    "batches" => Dict{String,Any}(),
)
save!(record)

try
    nm = 10
    ne = 20
    s = 4.5
    cpd_hmt, qnd_pt, sec_pt, sec_tot, tms_lzlp_pt, tms_c2 =
        stage!(record, "model_setup") do
            qnd_pt = [GetNeQNDiag(2nm), GetLz2QNDiag(nm, 2),
                      GetFlavQNDiag(nm, 2, [1, -1])]
            sec_pt = stack([[ne1, ((nm + 1) * ne1) % 2, 0] for ne1=0:ne])
            sec_tot = [ne, 0, 0]
            Δ = GetPairingMod(nm, 2, [0 1; 0 0])
            n = GetDensityMod(nm, 2, [1 0; 0 1])
            cpd_nn = SingleSegCouple(2, 1, GetDenIntTerms(nm, 2), [0, 0, 0]) +
                     SingleSegCouple(2, 2, GetDenIntTerms(nm, 2), [0, 0, 0]) +
                     2 * CoupleDecomps([n, n], ConvPsPot(RecoupleAngMom(s, [1]))...,
                                       [0 0; 0 0; 0 0])
            cpd_pair = SingleSegCouple(2, 1, GetPairIntTerms(nm, 2, [0 1; 0 0]), [0, 0, 0]) +
                       SingleSegCouple(2, 2, GetPairIntTerms(nm, 2, [0 1; 0 0]), [0, 0, 0]) +
                       CoupleDecomps([Δ', Δ], ConvPsPot(s, [1])..., [2 -2; 0 0; 0 0]) +
                       CoupleDecomps([Δ, Δ'], ConvPsPot(s, [1])..., [-2 2; 0 0; 0 0])
            (cpd_nn - 0.9437 * cpd_pair, qnd_pt, sec_pt, sec_tot,
             GetLzLpTerms(nm, 2), GetC2Terms(nm, 2, :SU))
        end

    basis_input = get(ENV, "SO5_BASIS_INPUT", "")
    record["basis_input"] = basis_input
    record["basis_input_sha256"] = isempty(basis_input) ? "" : sha_file(basis_input)
    save!(record)
    sgsp = stage!(record, "segment_basis") do
        if isempty(basis_input)
            BuildSegSpaces(2nm, sec_pt, qnd_pt, tms_lzlp_pt, tms_c2,
                           [Float64[j * (j + 1)] for j=0:2];
                           num_th=FuzzifiED.NumThreads)
        else
            deserialize(basis_input)
        end
    end
    length(sgsp) == 3 || error("expected three segment spin spaces")
    all(space.sec == sec_pt for space in sgsp) || error("segment sectors differ")
    selected = [sgsp[2], sgsp[2]]
    cpsp = stage!(record, "composite_basis") do
        BuildCompSpace(selected, sec_tot, 4)
    end
    record["dimension"] = cpsp.dim
    record["composite_channel_count"] = cpsp.nch
    record["composite_sector_count"] = size(cpsp.idsec, 2)
    cpsp.dim == 1_934_848 || error("unexpected N=10 target block dimension $(cpsp.dim)")
    cpsp.nch == 692 || error("unexpected N=10 target channel count $(cpsp.nch)")
    save!(record)

    sgop = stage!(record, "segment_operator") do
        BuildSegOperators(selected, cpd_hmt; num_th=FuzzifiED.NumThreads)
    end
    cpop = stage!(record, "composite_operator") do
        BuildCompOperator(cpsp, cpd_hmt, sgop)
    end
    record["decomposition_channels"] = cpop.nd
    record["connectivity_work_items"] = length(cpop.wklist)
    record["active_output_owner_tasks"] = active_owner_count(cpop)
    record["spawned_tasks_by_worker_count"] = Dict(
        string(w) => min(w, record["active_output_owner_tasks"]) for w in workers)
    maxblk = maximum((pts[i + 1] - pts[i] for pts in cpsp.ptr_st
                      for i in 1:(length(pts)-1)); init=0)
    record["largest_output_channel_length"] = maxblk
    record["one_output_bytes"] = 8 * cpsp.dim
    record["candidate_primary_scratch_bytes_256"] = 8 * maxblk * 256
    record["pinned_full_partial_output_bytes_256"] = 8 * cpsp.dim * 256
    coeff_before = bytes2hex(sha256(reinterpret(UInt8, cpop.coeff)))
    record["operator_coeff_sha256"] = coeff_before
    record["operator_object_id"] = string(objectid(cpop))
    save!(record)

    x = fixed_probe(cpsp.dim)
    record["probe_sha256"] = bytes2hex(sha256(reinterpret(UInt8, x)))
    y_reference = *(cpop, x; num_th=1)
    record["reference_output_sha256"] = bytes2hex(sha256(reinterpret(UInt8, y_reference)))
    reference_norm = norm(y_reference)
    record["reference_output_norm"] = reference_norm
    save!(record)

    for (pass_number, order) in enumerate((workers, reverse(workers)))
        for w in order
            pass_number == 1 && *(cpop, x; num_th=w)  # One untimed warm call per count.
            GC.gc()
            rss_before = status_value("VmRSS")
            hwm_before = status_value("VmHWM")
            cpu_before = process_cpu_seconds()
            y, seconds, bytes, gc_seconds, _ = @timed run_calls(cpop, x, w, repetitions)
            cpu_used = process_cpu_seconds() - cpu_before
            rss_after = status_value("VmRSS")
            hwm_after = status_value("VmHWM")
            rel, maxabs = compare_vectors(y, y_reference, reference_norm)
            rel <= 1e-10 && maxabs <= 1e-10 ||
                error("output mismatch at worker_count=$w pass=$pass_number: rel=$rel maxabs=$maxabs")
            entry = Dict{String,Any}(
                "pass" => pass_number,
                "workers" => w,
                "calls" => repetitions,
                "wall_seconds_total" => seconds,
                "seconds_per_call" => seconds / repetitions,
                "allocated_bytes_total" => bytes,
                "allocated_bytes_per_call" => bytes / repetitions,
                "gc_seconds_total" => gc_seconds,
                "process_cpu_seconds_total" => cpu_used,
                "mean_cpu_cores" => cpu_used / seconds,
                "rss_bytes_before" => rss_before,
                "rss_bytes_after" => rss_after,
                "hwm_bytes_before" => hwm_before,
                "hwm_bytes_after" => hwm_after,
                "relative_error_vs_one_worker" => rel,
                "maxabs_error_vs_one_worker" => maxabs,
                "output_norm" => norm(y),
                "output_sha256" => bytes2hex(sha256(reinterpret(UInt8, y))),
                "spawned_tasks" => min(w, record["active_output_owner_tasks"]),
            )
            record["batches"]["pass$(pass_number)_workers$(w)"] = entry
            save!(record)
            println("MATVEC pass=$pass_number workers=$w ms=$(1000 * seconds / repetitions) " *
                    "mib=$(bytes/repetitions/2.0^20) cpu_cores=$(cpu_used/seconds) rel=$rel")
            flush(stdout)
        end
    end
    bytes2hex(sha256(reinterpret(UInt8, cpop.coeff))) == coeff_before ||
        error("operator coefficients changed during sweep")
    record["status"] = "complete"
    save!(record)
catch err
    record["status"] = "failed"
    record["error"] = sprint(showerror, err)
    save!(record)
    rethrow()
end
