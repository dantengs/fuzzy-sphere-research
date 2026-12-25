module N10HeavyBenchmarkContract20260906V1

using Dates
using LinearAlgebra
using Printf
using SHA

export BenchmarkProfile, BENCHMARK_SCHEMA, BENCHMARK_ROOT_BASENAME, PROFILES,
       AMBER_BYTES, HARD_ABORT_BYTES, memory_band, profile, checked_benchmark_root,
       checked_run_path, file_sha256, PhaseRecorder, with_phase, cgroup_snapshot,
       write_runtime_metadata, write_sector_fingerprint, compare_level_sets

const BENCHMARK_SCHEMA = "dqcp-n10-heavy-runtime-memory-benchmark/20260906-v1"
const BENCHMARK_ROOT_BASENAME = "dqcp_n10_heavy_runtime_memory_20260906_v1"
const GiB = UInt64(1) << 30
const AMBER_BYTES = UInt64(330) * GiB
const HARD_ABORT_BYTES = UInt64(340) * GiB

struct BenchmarkProfile
    name::String
    process_count::Int
    omp_threads_per_process::Int
    sector_mode::Symbol
end

const PROFILES = Dict(
    "single48"  => BenchmarkProfile("single48", 1, 48,  :pair),
    "single128" => BenchmarkProfile("single128", 1, 128, :pair),
    "single256" => BenchmarkProfile("single256", 1, 256, :pair),
    "dual128"   => BenchmarkProfile("dual128", 2, 128, :rank_sector),
)

profile(name::AbstractString) = get(PROFILES, String(name)) do
    error("unknown benchmark profile: $name")
end

memory_band(bytes::Integer) = bytes > HARD_ABORT_BYTES ? :hard_abort :
                              bytes > AMBER_BYTES ? :amber : :pass

function checked_benchmark_root(path::AbstractString)
    root = normpath(abspath(path))
    basename(root) == BENCHMARK_ROOT_BASENAME ||
        error("benchmark root basename must be $(BENCHMARK_ROOT_BASENAME): $root")
    islink(root) && error("benchmark root must not be a symlink: $root")
    return root
end

function checked_run_path(root_path::AbstractString, run_path::AbstractString)
    root = checked_benchmark_root(root_path)
    candidate = normpath(abspath(run_path))
    candidate == root && error("run path must be below, not equal to, benchmark root")
    relative = relpath(candidate, root)
    (relative == ".." || startswith(relative, "..$(Base.Filesystem.path_separator)")) &&
        error("run path escapes benchmark root: $candidate")
    cursor = candidate
    while cursor != root
        islink(cursor) && error("run path contains a symlink: $cursor")
        parent = dirname(cursor)
        parent == cursor && error("benchmark root is not an ancestor of run path")
        cursor = parent
    end
    return candidate
end

function file_sha256(path::AbstractString)
    isfile(path) && !islink(path) || error("invalid fingerprint input: $path")
    return open(path, "r") do io
        bytes2hex(sha256(io))
    end
end

function _unified_cgroup_dir()
    Sys.islinux() || return nothing
    isfile("/proc/self/cgroup") || return nothing
    line = findfirst(line -> startswith(line, "0::"), readlines("/proc/self/cgroup"))
    line === nothing && return nothing
    relative = split(readlines("/proc/self/cgroup")[line], "::"; limit=2)[2]
    current = normpath(joinpath("/sys/fs/cgroup", lstrip(relative, '/')))
    isdir(current) || return nothing
    job_id = get(ENV, "SLURM_JOB_ID", "")
    selected = current
    cursor = current
    while startswith(cursor, "/sys/fs/cgroup")
        isfile(joinpath(cursor, "memory.current")) && (selected = cursor)
        !isempty(job_id) && basename(cursor) == "job_$job_id" && return cursor
        parent = dirname(cursor)
        parent == cursor && break
        cursor = parent
    end
    return selected
end

function _read_uint(path::AbstractString)
    isfile(path) || return missing
    value = strip(read(path, String))
    value == "max" && return typemax(UInt64)
    parsed = tryparse(UInt64, value)
    return parsed === nothing ? missing : parsed
end

function cgroup_snapshot()
    directory = _unified_cgroup_dir()
    directory === nothing && return (directory="", current=missing, peak=missing, band=:unavailable)
    current = _read_uint(joinpath(directory, "memory.current"))
    peak = _read_uint(joinpath(directory, "memory.peak"))
    observed = current === missing ? peak : peak === missing ? current : max(current, peak)
    band = observed === missing ? :unavailable : memory_band(observed)
    return (directory=directory, current=current, peak=peak, band=band)
end

mutable struct PhaseRecorder
    path::String
    profile::String
    rank::Int
    sector::String
end

function PhaseRecorder(path::AbstractString; profile::AbstractString, rank::Integer, sector::AbstractString)
    ispath(path) && error("refuse existing phase log: $path")
    mkpath(dirname(path))
    open(path, "w") do io
        println(io, "schema\tevent\tphase\tprofile\trank\tsector\tpid\tunix_ns\telapsed_s\tcgroup_current_bytes\tcgroup_peak_bytes\tband")
    end
    return PhaseRecorder(String(path), String(profile), Int(rank), String(sector))
end

_cell(value) = value === missing ? "" : string(value)

function _phase_row(recorder::PhaseRecorder, event::AbstractString, phase::AbstractString,
                    unix_ns::Integer, elapsed_s::Real)
    snapshot = cgroup_snapshot()
    open(recorder.path, "a") do io
        println(io, join((BENCHMARK_SCHEMA, event, phase, recorder.profile, recorder.rank,
            recorder.sector, getpid(), unix_ns, @sprintf("%.9f", elapsed_s),
            _cell(snapshot.current), _cell(snapshot.peak), snapshot.band), '\t'))
    end
end

function with_phase(f::Function, recorder::PhaseRecorder, phase::AbstractString)
    started_ns = time_ns()
    _phase_row(recorder, "begin", phase, started_ns, 0.0)
    try
        value = f()
        _phase_row(recorder, "end", phase, time_ns(), (time_ns() - started_ns) / 1e9)
        return value
    catch
        _phase_row(recorder, "error", phase, time_ns(), (time_ns() - started_ns) / 1e9)
        rethrow()
    end
end

function _status_value(name::AbstractString)
    Sys.islinux() && isfile("/proc/self/status") || return ""
    prefix = "$name:"
    for line in eachline("/proc/self/status")
        startswith(line, prefix) && return strip(split(line, ':'; limit=2)[2])
    end
    return ""
end

function _numactl_value(name::AbstractString)
    Sys.islinux() || return ""
    executable = Sys.which("numactl")
    executable === nothing && return ""
    output = try
        read(pipeline(Cmd([executable, "--show"]); stderr=devnull), String)
    catch
        return ""
    end
    prefix = "$name:"
    for line in split(output, '\n')
        startswith(strip(line), prefix) && return strip(split(line, ':'; limit=2)[2])
    end
    return ""
end

function write_runtime_metadata(path::AbstractString; benchmark_profile::BenchmarkProfile,
                                rank::Integer, sector::AbstractString, workload::AbstractString,
                                fuzzified_threads::Integer, blas_threads::Integer)
    ispath(path) && error("refuse existing runtime metadata: $path")
    mkpath(dirname(path))
    snapshot = cgroup_snapshot()
    rows = [
        "schema" => BENCHMARK_SCHEMA,
        "generated_utc" => Dates.format(now(UTC), dateformat"yyyy-mm-ddTHH:MM:SS.sssZ"),
        "profile" => benchmark_profile.name,
        "process_count" => benchmark_profile.process_count,
        "omp_threads_per_process" => benchmark_profile.omp_threads_per_process,
        "sector_mode" => benchmark_profile.sector_mode,
        "rank" => rank,
        "sector" => sector,
        "workload" => workload,
        "pid" => getpid(),
        "julia_threads" => Threads.nthreads(),
        "blas_threads_runtime" => blas_threads,
        "fuzzified_threads_runtime" => fuzzified_threads,
        "cpu_threads_visible" => Sys.CPU_THREADS,
        "OMP_NUM_THREADS" => get(ENV, "OMP_NUM_THREADS", ""),
        "OMP_PLACES" => get(ENV, "OMP_PLACES", ""),
        "OMP_PROC_BIND" => get(ENV, "OMP_PROC_BIND", ""),
        "OPENBLAS_NUM_THREADS" => get(ENV, "OPENBLAS_NUM_THREADS", ""),
        "MKL_NUM_THREADS" => get(ENV, "MKL_NUM_THREADS", ""),
        "SLURM_JOB_ID" => get(ENV, "SLURM_JOB_ID", ""),
        "SLURM_PROCID" => get(ENV, "SLURM_PROCID", ""),
        "SLURM_CPUS_PER_TASK" => get(ENV, "SLURM_CPUS_PER_TASK", ""),
        "Cpus_allowed_list" => _status_value("Cpus_allowed_list"),
        "Mems_allowed_list" => _status_value("Mems_allowed_list"),
        "numactl_policy" => _numactl_value("policy"),
        "numactl_preferred_node" => _numactl_value("preferred node"),
        "numactl_physcpubind" => _numactl_value("physcpubind"),
        "numactl_cpubind" => _numactl_value("cpubind"),
        "numactl_nodebind" => _numactl_value("nodebind"),
        "numactl_membind" => _numactl_value("membind"),
        "cgroup_directory" => snapshot.directory,
        "cgroup_current_bytes" => _cell(snapshot.current),
        "cgroup_peak_bytes" => _cell(snapshot.peak),
        "cgroup_band" => snapshot.band,
    ]
    open(path, "w") do io
        println(io, "key\tvalue")
        for (key, value) in rows
            println(io, key, '\t', value)
        end
    end
    return path
end

_float(value::Real) = @sprintf("%.17g", Float64(value))

function write_sector_fingerprint(path::AbstractString; benchmark_profile::BenchmarkProfile,
                                  shard_id::AbstractString, labels, basis_dim::Integer,
                                  levels, diagnostics, state_path::AbstractString,
                                  e0::Real, required_ceiling::Real, ncv::Integer,
                                  nstates::Integer, eig_tol::Real,
                                  input_hashes=Pair{String,String}[])
    ispath(path) && error("refuse existing sector fingerprint: $path")
    mkpath(dirname(path))
    open(path, "w") do io
        println(io, "record\tfield1\tfield2\tfield3\tfield4\tfield5\tfield6\tfield7")
        println(io, join(("identity", BENCHMARK_SCHEMA, benchmark_profile.name, shard_id,
            join(labels, ','), basis_dim, length(levels), file_sha256(state_path)), '\t'))
        println(io, join(("solver", _float(e0), _float(required_ceiling), ncv,
            nstates, _float(eig_tol), "", ""), '\t'))
        for (name, digest) in sort!(collect(input_hashes); by=first)
            println(io, join(("input", name, digest, "", "", "", "", ""), '\t'))
        end
        println(io, join(("gate", _float(diagnostics.max_h_residual),
            _float(diagnostics.max_l2_residual), _float(diagnostics.max_c2_residual),
            _float(diagnostics.max_state_norm_error), _float(diagnostics.orthogonality_error), "", ""), '\t'))
        for level in sort(collect(levels); by=x -> x.state_index)
            println(io, join(("level", level.state_index, _float(level.energy), _float(level.l2),
                _float(level.c2), _float(level.h_residual), _float(level.l2_residual),
                _float(level.c2_residual)), '\t'))
        end
    end
    open("$path.sha256", "w") do io
        println(io, file_sha256(path), "  ", basename(path))
    end
    return path
end

function _blocks(levels; energy_atol=1e-8, l2_atol=1e-6, c2_atol=1e-6)
    ordered = sort(collect(levels); by=x -> x.energy)
    blocks = Vector{Vector{eltype(ordered)}}()
    for level in ordered
        if isempty(blocks) || abs(level.energy - blocks[end][1].energy) > energy_atol ||
                abs(level.l2 - blocks[end][1].l2) > l2_atol ||
                abs(level.c2 - blocks[end][1].c2) > c2_atol
            push!(blocks, [level])
        else
            push!(blocks[end], level)
        end
    end
    return blocks
end

function compare_level_sets(reference, candidate; scalar_atol=1e-8, projector_atol=1e-6)
    length(reference) == length(candidate) || return (pass=false, reason="state_count", projector_error=Inf)
    ref_blocks = _blocks(reference)
    cand_blocks = _blocks(candidate)
    length(ref_blocks) == length(cand_blocks) || return (pass=false, reason="block_count", projector_error=Inf)
    worst = 0.0
    for (ref_block, cand_block) in zip(ref_blocks, cand_blocks)
        length(ref_block) == length(cand_block) || return (pass=false, reason="block_size", projector_error=Inf)
        for (a, b) in zip(ref_block, cand_block)
            maximum(abs.((a.energy-a.energy, a.energy-b.energy, a.l2-b.l2, a.c2-b.c2))) <= scalar_atol ||
                return (pass=false, reason="scalars", projector_error=Inf)
        end
        overlap = [dot(a.state, b.state) for a in ref_block, b in cand_block]
        singular = svdvals(overlap)
        error = sqrt(max(0.0, 2length(ref_block) - 2sum(abs2, singular)))
        worst = max(worst, error)
    end
    return (pass=worst <= projector_atol, reason=worst <= projector_atol ? "pass" : "projector",
            projector_error=worst)
end

end
