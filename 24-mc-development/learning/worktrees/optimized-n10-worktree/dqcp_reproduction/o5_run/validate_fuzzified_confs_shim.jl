#!/usr/bin/env julia

using LinearAlgebra
using Printf
using SHA

include(joinpath(@__DIR__, "o5_vector_scan.jl"))

array_digest(array) = bytes2hex(sha256(reinterpret(UInt8, vec(array))))

function process_cpu_seconds()
    timespec = Ref{NTuple{2,Int64}}()
    result = ccall(:clock_gettime, Cint,
                   (Cint, Ref{NTuple{2,Int64}}), 2, timespec)
    result == 0 || error("clock_gettime(CLOCK_PROCESS_CPUTIME_ID) failed")
    seconds, nanoseconds = timespec[]
    return Float64(seconds) + Float64(nanoseconds) / 1e9
end

function rss_fields()
    result = Dict{String,Int}()
    for line in eachline("/proc/self/status")
        matched = match(r"^(VmRSS|VmHWM):\s+(\d+)\s+kB$", line)
        matched === nothing && continue
        result[matched.captures[1]] = parse(Int, matched.captures[2])
    end
    return result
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

function build_inputs(nm)
    nf = 6
    no = nm * nf
    qnd = [
        GetNeQNDiag(no),
        GetLz2QNDiag(nm, nf),
        GetFlavQNDiag(nm, nf, Dict(1 => 1, 2 => -1)),
        GetFlavQNDiag(nm, nf, Dict(3 => 1, 4 => -1), 2),
        GetFlavQNDiag(nm, nf, Dict(f => 1 for f in 1:(nf - 1)), 0, 2),
    ]
    return no, qnd, GetRotyQNOffd(nm, nf)
end

function build_confs(nm, q1, q2, parity, threads)
    no, qnd, _ = build_inputs(nm)
    cpu_started = process_cpu_seconds()
    wall_started = time_ns()
    cfs = Confs(no, [nm, 0, q1, q2, parity], qnd; num_th=threads)
    wall = (time_ns() - wall_started) / 1e9
    cpu = process_cpu_seconds() - cpu_started
    return cfs, wall, cpu
end

function validate_search_table(cfs)
    cfs.lid[1] == 0 || error("lid must start at zero")
    cfs.lid[end] == cfs.ncf || error("lid must end at ncf")
    issorted(cfs.lid) || error("lid must be monotone")
    right_mask = (Int64(1) << cfs.nor) - 1
    for (index, configuration) in enumerate(cfs.conf)
        left = configuration >> cfs.nor
        right = configuration & right_mask
        lookup = cfs.lid[left + 1] + cfs.rid[right + 1]
        lookup == index || error(
            "Lin-table lookup mismatch at index=$index got=$lookup")
    end
    return nothing
end

function build_receipt(nm, q1, q2, parity, ry, threads)
    no, qnd, ry_qn = build_inputs(nm)
    cfs = Confs(no, [nm, 0, q1, q2, parity], qnd; num_th=threads)
    validate_search_table(cfs)
    basis = Basis(cfs, [ry], [ry_qn]; num_th=threads)
    active = sort(filter(!=(-1), vec(basis.grel)))
    return (
        nor=cfs.nor, ncf=cfs.ncf,
        lid=array_digest(cfs.lid), rid=array_digest(cfs.rid),
        conf=array_digest(cfs.conf), dim=basis.dim, szz=basis.szz,
        cfgr=array_digest(basis.cfgr), grel=array_digest(basis.grel),
        grsz=array_digest(basis.grsz),
        active_cffac=array_digest(basis.cffac[active]),
    )
end

function main(args=ARGS)
    length(args) == 5 || error("usage: NM SECTOR THREADS SHIM MODE")
    nm = parse(Int, args[1])
    sector = args[2]
    threads = parse(Int, args[3])
    shim = abspath(args[4])
    mode = args[5]
    nm in 6:10 || error("NM must be between 6 and 10")
    threads >= 1 || error("THREADS must be positive")
    mode in ("baseline", "candidate", "compare") ||
        error("MODE must be baseline, candidate, or compare")
    isfile(shim) || error("missing shim: $shim")
    q1, q2, parity, ry = sector_spec(sector)
    FuzzifiED.NumThreads = threads
    BLAS.set_num_threads(1)
    original = FuzzifiED.Libpath

    if mode == "compare"
        FuzzifiED.Libpath = original
        reference = build_receipt(nm, q1, q2, parity, ry, threads)
        GC.gc()
        FuzzifiED.Libpath = shim
        candidate = build_receipt(nm, q1, q2, parity, ry, threads)
        reference == candidate || error(
            "Confs/Basis shim differs: reference=$reference candidate=$candidate")
        @printf("confs_validation passed=true nm=%d sector=%s threads=%d ncf=%d dim=%d lid=%s rid=%s conf=%s cfgr=%s grel=%s grsz=%s active_cffac=%s\n",
            nm, sector, threads, candidate.ncf, candidate.dim,
            candidate.lid, candidate.rid, candidate.conf, candidate.cfgr,
            candidate.grel, candidate.grsz, candidate.active_cffac)
        return
    end

    FuzzifiED.Libpath = mode == "baseline" ? original : shim
    cfs, wall, cpu = build_confs(nm, q1, q2, parity, threads)
    rss = rss_fields()
    @printf("confs_profile mode=%s nm=%d sector=%s threads=%d ncf=%d wall_seconds=%.9f cpu_seconds=%.9f effective_cores=%.6f utilization=%.6f vmrss_kib=%d vmhwm_kib=%d\n",
        mode, nm, sector, threads, cfs.ncf, wall, cpu, cpu / wall,
        cpu / (threads * wall), get(rss, "VmRSS", -1),
        get(rss, "VmHWM", -1))
end

abspath(PROGRAM_FILE) == abspath(@__FILE__) && main()
