#!/usr/bin/env julia

using FuzzifiED
using LinearAlgebra
using SHA

const SCHEMA = "dqcp-n10-heavy-basis-benchmark/20260906-v6"
const TASK_ID = 3
const SHARD_ID = "n10_pair_05_06"
const E0 = 13.317396353877907
const EXPECTED_DIM_BY_RY = Dict(-1 => 21794580, 1 => 21770609)
const RESULTS_ROOT = "/nfs/work/researcher/fuzzy_sphere_so5_dqcp_20260830/results/n10_heavy_basis_benchmark_20260906_v6"
const PLAN = "/nfs/work/researcher/fuzzy_sphere_so5_dqcp_20260830/results/clusterseu_prod_20260905_dqcp_full_spectrum_cache_v5/plans_v6/nm10/shard_plan.csv"

qnd(n) = [
    GetNeQNDiag(4n),
    GetLz2QNDiag(n, 4),
    GetFlavQNDiag(n, 4, Dict(1 => 1, 3 => -1)),
    GetFlavQNDiag(n, 4, Dict(2 => 1, 4 => -1), 2),
]

qnf(n) = [
    GetParityQNOffd(n, 4, [3, 4, 1, 2], Dict(1 => -1, 2 => -1)),
    GetFlavPermQNOffd(n, 4, [[1, 3]], Dict(1 => -1)),
    GetFlavPermQNOffd(n, 4, [[2, 4]], Dict(2 => -1)),
    GetFlavPermQNOffd(n, 4, [2, 1, 4, 3]),
    GetRotyQNOffd(n, 4),
]

function parse_options(args)
    values = Dict("task" => "", "outdir" => "")
    for arg in args
        startswith(arg, "--") || error("invalid positional argument")
        pair = split(arg[3:end], '='; limit=2)
        length(pair) == 2 && haskey(values, pair[1]) || error("invalid option")
        values[pair[1]] = pair[2]
    end
    parse(Int, values["task"]) == TASK_ID || error("only task 3 is permitted")
    isempty(values["outdir"]) && error("outdir is required")
    return values
end

function checked_results_child(path)
    isdir(RESULTS_ROOT) && !islink(RESULTS_ROOT) || error("results root missing or linked")
    realpath(RESULTS_ROOT) == RESULTS_ROOT || error("results root has a linked ancestor")
    child = abspath(path)
    startswith(child, RESULTS_ROOT * Base.Filesystem.path_separator) || error("results path escape")
    isdir(child) && !islink(child) && realpath(child) == child || error("writer root missing or linked")
    return child
end

function checked_step_cgroup()
    expected = get(ENV, "DQCP_V6_CGROUP", "")
    startswith(expected, "/sys/fs/cgroup/") && expected != "/sys/fs/cgroup" && isdir(expected) || error("guard cgroup absent")
    rows = filter(line -> startswith(line, "0::"), readlines("/proc/self/cgroup"))
    length(rows) == 1 || error("unified cgroup unavailable")
    relative = split(only(rows), "::"; limit=2)[2]
    relative != "/" || error("root cgroup forbidden")
    actual = realpath(joinpath("/sys/fs/cgroup", lstrip(relative, '/')))
    actual == realpath(expected) || error("worker/guard cgroup mismatch")
    return actual
end

function update_array_bytes!(ctx, name, array; expected_type=nothing)
    array isa Array && isbitstype(eltype(array)) || error("opaque storage for $name")
    (expected_type === nothing || eltype(array) === expected_type) || error("unexpected type for $name")
    SHA.update!(ctx, codeunits("$name|$(eltype(array))|$(join(size(array), 'x'))|"))
    SHA.update!(ctx, reshape(reinterpret(UInt8, vec(array)), :))
end

function flush_records!(ctx, buffer)
    position(buffer) == 0 && return
    SHA.update!(ctx, take!(buffer))
end

function active_coordinate_digest(basis, labels)
    all(name -> hasproperty(basis, name), (:cfs, :dim, :szz, :cfgr, :cffac, :grel, :grsz)) || error("Basis ABI changed")
    hasproperty(basis.cfs, :conf) && hasproperty(basis.cfs, :ncf) || error("Confs ABI changed")
    basis.cfs.ncf == length(basis.cfs.conf) == length(basis.cfgr) == length(basis.cffac) || error("configuration shape mismatch")
    basis.dim == length(basis.grsz) && size(basis.grel) == (basis.szz, basis.dim) || error("group shape mismatch")
    first(reinterpret(UInt8, UInt16[1])) == 0x01 || error("v6 digest requires little-endian host")

    ctx = SHA.SHA2_256_CTX()
    SHA.update!(ctx, codeunits("active-coordinate-tree-v6|labels=$(join(labels, ','))|dim=$(basis.dim)|szz=$(basis.szz)|ncf=$(basis.cfs.ncf)|little-endian|"))
    update_array_bytes!(ctx, "cfs.conf", basis.cfs.conf; expected_type=Int64)
    update_array_bytes!(ctx, "grsz", basis.grsz; expected_type=Int64)

    seen = falses(length(basis.cfgr))
    record_buffer = IOBuffer(sizehint=4 * 1024 * 1024)
    active_count = 0
    for group in 1:basis.dim
        group_size = basis.grsz[group]
        1 <= group_size <= basis.szz || error("invalid group size")
        for ordinal in 1:group_size
            config_id = basis.grel[ordinal, group]
            1 <= config_id <= length(basis.cfgr) || error("invalid active relation")
            basis.cfgr[config_id] == group && !seen[config_id] || error("duplicate or inconsistent active relation")
            coefficient = basis.cffac[config_id]
            isfinite(real(coefficient)) && isfinite(imag(coefficient)) && abs2(coefficient) > 0 || error("invalid active coefficient")
            seen[config_id] = true
            write(record_buffer, Int64(group), Int64(ordinal), Int64(config_id), coefficient)
            active_count += 1
            position(record_buffer) >= 4 * 1024 * 1024 && flush_records!(ctx, record_buffer)
        end
    end
    flush_records!(ctx, record_buffer)

    active_count == sum(basis.grsz) || error("active-count mismatch")
    for config_id in eachindex(basis.cfgr)
        group = basis.cfgr[config_id]
        if seen[config_id]
            1 <= group <= basis.dim || error("active group out of range")
        else
            group == -1 || error("unexpected inactive cfgr convention")
        end
    end
    return bytes2hex(SHA.digest!(ctx))
end

function plan_labels()
    isfile(PLAN) && !islink(PLAN) || error("plan missing or linked")
    lines = readlines(PLAN)
    header = Symbol.(split(first(lines), ','))
    rows = [NamedTuple{Tuple(header)}(Tuple(split(line, ','))) for line in lines[2:end]]
    selected = filter(row -> row.shard_id == SHARD_ID, rows)
    length(selected) == 1 && only(selected).nm == "10" || error("task/shard plan mismatch")
    row = only(selected)
    return (parse(Int, row.particle_hole), parse(Int, row.cartan_x1), parse(Int, row.cartan_x2), parse(Int, row.exchange_x))
end

function runtime_metadata(cgroup)
    status = read("/proc/self/status", String)
    cpu_allowed = only(filter(line -> startswith(line, "Cpus_allowed_list:"), split(status, '\n')))
    mem_allowed = only(filter(line -> startswith(line, "Mems_allowed_list:"), split(status, '\n')))
    return join([
        "schema\t$SCHEMA",
        "julia_version\t$(VERSION)",
        "julia_threads\t$(Threads.nthreads())",
        "blas_threads\t$(BLAS.get_num_threads())",
        "fuzzified_version\t$(Base.pkgversion(FuzzifiED))",
        "fuzzified_threads\t$(FuzzifiED.NumThreads)",
        "cgroup\t$cgroup",
        replace(cpu_allowed, ':' => '\t'),
        replace(mem_allowed, ':' => '\t'),
    ], "\n") * "\n"
end

function active_coordinate_self_test()
    configurations = (ncf=4, conf=Int64[11, 22, 33, 44])
    basis = (
        cfs=configurations,
        dim=2,
        szz=2,
        cfgr=Int64[1, -1, 1, 2],
        cffac=ComplexF64[1 + 0im, NaN + NaN * im, 0 + 1im, -1 + 0im],
        grel=Int64[1 4; 3 0],
        grsz=Int64[2, 1],
    )
    first_digest = active_coordinate_digest(basis, (1, 2, 3, 4, -1))
    basis.cffac[2] = 123 + 456im
    active_coordinate_digest(basis, (1, 2, 3, 4, -1)) == first_digest || error("inactive coefficient entered digest")
    basis.cffac[1] = 2 + 0im
    active_coordinate_digest(basis, (1, 2, 3, 4, -1)) != first_digest || error("active coefficient missing from digest")
    println("active_coordinate_self_test=PASS")
end

function main()
    options = parse_options(ARGS)
    outdir = checked_results_child(options["outdir"])
    isempty(readdir(outdir)) || error("writer root is not empty")
    cgroup = checked_step_cgroup()
    VERSION == v"1.10.12" || error("Julia version mismatch")
    Base.pkgversion(FuzzifiED) == v"1.3.0" || error("FuzzifiED version mismatch")
    Threads.nthreads() == 1 && BLAS.get_num_threads() == 1 || error("Julia/BLAS thread mismatch")
    FuzzifiED.ElementType = Float64
    FuzzifiED.NumThreads = 48

    configurations = Confs(40, [20, 0, 0, 0], qnd(10); num_th=48, disp_std=false)
    base = plan_labels()
    rows = String[]
    for ry in (-1, 1)
        labels = (base..., ry)
        basis = Basis(configurations, collect(labels), qnf(10); num_th=48, disp_std=false)
        basis.dim == EXPECTED_DIM_BY_RY[ry] || error("Ry=$ry dimension mismatch")
        digest = active_coordinate_digest(basis, labels)
        push!(rows, "basis\t$(join(labels, ','))\t$(basis.dim)\t$digest")
        basis = nothing
        GC.gc()
    end

    fingerprint = join([
        "schema\t$SCHEMA",
        "task_id\t$TASK_ID",
        "shard_id\t$SHARD_ID",
        "e0\t$(repr(E0))",
        "digest_definition\tactive-coordinate-tree-v6-little-endian",
        rows...,
    ], "\n") * "\n"
    write(joinpath(outdir, "basis_fingerprint.tsv"), fingerprint)
    write(joinpath(outdir, "runtime_metadata.tsv"), runtime_metadata(cgroup))
    write(joinpath(outdir, "WORKER_COMPLETE"), "$SCHEMA\n")
end

if abspath(PROGRAM_FILE) == abspath(@__FILE__)
    main()
end
