#!/usr/bin/env julia

using LinearAlgebra
using Printf

include(joinpath(@__DIR__, "o5_vector_scan.jl"))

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

function phase(callable, name, threads)
    cpu_started = process_cpu_seconds()
    wall_started = time_ns()
    value = callable()
    wall = (time_ns() - wall_started) / 1e9
    cpu = process_cpu_seconds() - cpu_started
    cores = wall > 0 ? cpu / wall : 0.0
    rss = rss_fields()
    @printf("workspace_phase name=%s wall_seconds=%.9f cpu_seconds=%.9f effective_cores=%.6f utilization=%.6f vmrss_kib=%d vmhwm_kib=%d\n",
        name, wall, cpu, cores, cores / threads,
        get(rss, "VmRSS", -1), get(rss, "VmHWM", -1))
    return value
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

function main(args=ARGS)
    length(args) == 4 || error("usage: profile_fuzzified_workspace.jl NM SECTOR THREADS SHIM")
    nm = parse(Int, args[1])
    q1, q2, parity, selected_ry = sector_spec(args[2])
    threads = parse(Int, args[3])
    FuzzifiED.Libpath = abspath(args[4])
    FuzzifiED.NumThreads = threads
    BLAS.set_num_threads(1)
    nf = 6
    no = nm * nf
    ne = nm

    qnd, ry_qn = phase("quantum_numbers", threads) do
        qnd_local = [
            GetNeQNDiag(no),
            GetLz2QNDiag(nm, nf),
            GetFlavQNDiag(nm, nf, Dict(1 => 1, 2 => -1)),
            GetFlavQNDiag(nm, nf, Dict(3 => 1, 4 => -1), 2),
            GetFlavQNDiag(nm, nf, Dict(f => 1 for f in 1:(nf - 1)), 0, 2),
        ]
        (qnd_local, GetRotyQNOffd(nm, nf))
    end

    terms = phase("terms", threads) do
        mat_u = Matrix{ComplexF64}(I, nf, nf)
        for i in (1, 3)
            mat_u[i:(i + 1), i:(i + 1)] = [
                1 / sqrt(2)  1 / sqrt(2)
                im / sqrt(2) -im / sqrt(2)
            ]
        end
        mat_0 = mat_one(nf, nf, nf)
        mat_a = [
            mat_u' * (mat_one(nf, i, j) - mat_one(nf, j, i)) * mat_u
            for i in 1:(nf - 2) for j in (i + 1):(nf - 1)
        ]
        mat_v = [
            mat_u' * (mat_one(nf, i, nf) + mat_one(nf, nf, i)) * mat_u
            for i in 1:(nf - 1)
        ]
        FuzzifiED.ObsNormRadSq = nm
        obs_ne = GetDensityObs(nm, nf)
        obs_v = GetDensityObs.(nm, nf, mat_v)
        (
            density=GetIntegral(obs_ne' * obs_ne),
            gradient=GetIntegral(obs_v' * Laplacian.(obs_v)),
            field=GetPolTerms(nm, nf, mat_0),
            l2=GetL2Terms(nm, nf),
            c2=2 * GetC2Terms(nm, nf, mat_a),
        )
    end

    cfs = phase("configurations", threads) do
        Confs(no, [ne, 0, q1, q2, parity], qnd)
    end
    bases = Dict{Int,Any}()
    for ry in (1, -1)
        bases[ry] = phase("basis_ry_$(ry)", threads) do
            Basis(cfs, [ry], [ry_qn])
        end
    end
    selected = bases[selected_ry]
    total_rss = rss_fields()
    @printf("workspace_profile_summary nm=%d sector=%s threads=%d ncf=%d dim=%d sibling_dim=%d vmrss_kib=%d vmhwm_kib=%d\n",
        nm, args[2], threads, cfs.ncf, selected.dim, bases[-selected_ry].dim,
        get(total_rss, "VmRSS", -1), get(total_rss, "VmHWM", -1))
end

abspath(PROGRAM_FILE) == abspath(@__FILE__) && main()
