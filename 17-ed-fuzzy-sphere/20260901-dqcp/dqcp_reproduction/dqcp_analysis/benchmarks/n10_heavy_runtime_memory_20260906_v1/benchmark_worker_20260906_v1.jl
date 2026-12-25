#!/usr/bin/env julia

include(joinpath(@__DIR__, "benchmark_contract_20260906_v1.jl"))
using .N10HeavyBenchmarkContract20260906V1

function parse_benchmark_cli_20260906_v1(args)
    values = Dict(
        "profile" => "", "workload" => "basis", "sector" => "auto",
        "rank" => get(ENV, "SLURM_PROCID", "0"),
        "nm" => "10", "shard-id" => "", "shard-plan" => "", "generator-dir" => "",
        "e0" => "nan", "outdir" => "", "ncv" => "160", "states" => "72",
        "eig-tol" => "1e-8", "dry-run" => "false",
    )
    for arg in args
        startswith(arg, "--") || error("invalid positional argument: $arg")
        pair = split(arg[3:end], '='; limit=2)
        length(pair) == 2 && haskey(values, pair[1]) || error("unknown benchmark option: $arg")
        values[pair[1]] = pair[2]
    end
    prof = profile(values["profile"])
    workload = values["workload"]
    workload in ("basis", "cache") || error("workload must be basis or cache")
    sector = values["sector"]
    sector in ("auto", "pair", "-1", "+1") || error("sector must be auto, pair, -1, or +1")
    dry_run = values["dry-run"] == "true"
    values["dry-run"] in ("true", "false") || error("dry-run must be true or false")
    nm = parse(Int, values["nm"])
    nm == 10 || error("this isolated artifact permits only N=10")
    rank = parse(Int, values["rank"])
    rank in 0:max(prof.process_count - 1, 0) || error("rank outside profile process count")
    if prof.sector_mode == :pair
        sector in ("auto", "pair") || error("single-process profiles require sector=pair")
        sector = "pair"
    else
        sector == "pair" && error("dual128 must assign one sector to each rank")
        sector == "auto" && (sector = rank == 0 ? "-1" : "+1")
    end
    return (
        benchmark_profile=prof, workload=workload, sector=sector, rank=rank, nm=nm,
        shard_id=values["shard-id"], shard_plan=values["shard-plan"],
        generator_dir=values["generator-dir"], e0=parse(Float64, values["e0"]),
        outdir=values["outdir"], ncv=parse(Int, values["ncv"]),
        nstates=parse(Int, values["states"]), eig_tol=parse(Float64, values["eig-tol"]),
        dry_run=dry_run,
    )
end

function print_dry_run_20260906_v1(opt)
    println("schema=", BENCHMARK_SCHEMA)
    println("profile=", opt.benchmark_profile.name)
    println("process_count=", opt.benchmark_profile.process_count)
    println("omp_threads_per_process=", opt.benchmark_profile.omp_threads_per_process)
    println("sector_mode=", opt.benchmark_profile.sector_mode)
    println("resolved_sector=", opt.sector)
    println("workload=", opt.workload)
    println("memory_pass_max_gib=330")
    println("memory_amber_max_gib=340")
    println("hard_abort_above_gib=340")
end

const BENCH_PARSED_OPT = parse_benchmark_cli_20260906_v1(ARGS)
if BENCH_PARSED_OPT.dry_run
    print_dry_run_20260906_v1(BENCH_PARSED_OPT)
    exit(0)
end

function resolve_worker_outdir_20260906_v1(opt)
    benchmark_root = get(ENV, "DQCP_BENCH_ROOT", "")
    isempty(benchmark_root) && error("DQCP_BENCH_ROOT is required outside dry-run")
    benchmark_root = checked_benchmark_root(benchmark_root)
    if !isempty(opt.outdir)
        checked_run_path(benchmark_root, opt.outdir)
        return opt
    end
    workers_root = get(ENV, "DQCP_BENCH_WORKERS_ROOT", "")
    isempty(workers_root) && error("outdir or DQCP_BENCH_WORKERS_ROOT is required")
    isdir(workers_root) && !islink(workers_root) || error("invalid workers root")
    sector_tag = replace(opt.sector, "+" => "p", "-" => "m")
    outdir = joinpath(workers_root, "rank$(opt.rank)_$sector_tag")
    checked_run_path(benchmark_root, outdir)
    ispath(outdir) && error("refuse existing worker outdir")
    mkdir(outdir)
    return merge(opt, (outdir=outdir,))
end

const BENCH_OPT = resolve_worker_outdir_20260906_v1(BENCH_PARSED_OPT)

include(joinpath(@__DIR__, "..", "..", "dqcp_full_spectrum_kk_shard_20260905_v1.jl"))
using LinearAlgebra

function assert_runtime_contract_20260906_v1(opt)
    expected = opt.benchmark_profile.omp_threads_per_process
    Threads.nthreads() == 1 || error("benchmark requires exactly one Julia thread")
    get(ENV, "OMP_NUM_THREADS", "") == string(expected) || error("OMP_NUM_THREADS/profile mismatch")
    get(ENV, "OPENBLAS_NUM_THREADS", "") == "1" || error("OPENBLAS_NUM_THREADS must be 1")
    get(ENV, "MKL_NUM_THREADS", "") == "1" || error("MKL_NUM_THREADS must be 1")
    get(ENV, "OMP_PROC_BIND", "") == "spread" || error("OMP_PROC_BIND must be spread")
    get(ENV, "OMP_PLACES", "") == "cores" || error("OMP_PLACES must be cores")
    get(ENV, "OMP_MAX_ACTIVE_LEVELS", "") == "1" || error("OMP_MAX_ACTIVE_LEVELS must be 1")
    BLAS.get_num_threads() == 1 || error("runtime BLAS thread count must be 1")
    FuzzifiED.NumThreads = expected
    FuzzifiED.NumThreads == expected || error("FuzzifiED.NumThreads/profile mismatch")
    return nothing
end

function require_benchmark_inputs_20260906_v1(opt)
    isfile(opt.shard_plan) && !islink(opt.shard_plan) || error("invalid shard plan")
    isdir(opt.generator_dir) && !islink(opt.generator_dir) || error("invalid generator directory")
    isfinite(opt.e0) || error("finite e0 is required")
    opt.nstates == 72 || error("benchmark fingerprint contract requires 72 saved states")
    opt.ncv >= opt.nstates + 24 || error("ncv must preserve the 96-state oversolve")
    isdir(opt.outdir) && !islink(opt.outdir) || error("worker outdir must be a new real directory")
    isempty(readdir(opt.outdir)) || error("worker outdir must be empty")
end

function benchmark_workspace_20260906_v1(opt, recorder)
    return with_phase(recorder, "generator_and_terms") do
        generator = validated_generator(opt.nm, opt.generator_dir)
        generator.spec.u0 == 1.0 && generator.spec.v0 == -TUNED_V_OVER_U[opt.nm] ||
            error("generator Hamiltonian is not the registered N=10 DQCP tuning")
        workspace = (spec=generator.spec,
            h_terms=SimplifyTerms(GetDenIntTerms(opt.nm, 4, [generator.spec.u0]) +
                                  GetPairIntTerms(opt.nm, 4, [generator.spec.v0], generator.spec.omega)),
            l2_terms=GetL2Terms(opt.nm, 4), c2_terms=GetC2Terms(opt.nm, 4, :Sp))
        return generator, workspace
    end
end

function shard_base_20260906_v1(opt)
    rows = filter(row -> row.shard_id == opt.shard_id,
                  full_kk_csv_20260905_v1(opt.shard_plan))
    length(rows) == 1 || error("shard id missing or duplicated in shard plan")
    row = only(rows)
    row.schema_version == FULL_KK_PLAN_SCHEMA_20260905_V1 || error("shard schema mismatch")
    parse(Int, row.nm) == 10 || error("shard N mismatch")
    return (parse(Int, row.particle_hole), parse(Int, row.cartan_x1),
            parse(Int, row.cartan_x2), parse(Int, row.exchange_x))
end

function input_hashes_20260906_v1(opt)
    membership = joinpath(dirname(opt.shard_plan), "physical_multiplet_membership.csv")
    result = Pair{String,String}[
        "shard_plan" => file_sha256(opt.shard_plan),
        "physical_multiplet_membership" => file_sha256(membership),
        "worker" => file_sha256(@__FILE__),
        "contract" => file_sha256(joinpath(@__DIR__, "benchmark_contract_20260906_v1.jl")),
        "production_worker" => file_sha256(joinpath(@__DIR__, "..", "..", "dqcp_full_spectrum_kk_shard_20260905_v1.jl")),
    ]
    for filename in ("summary.csv", "generator_coefficients.csv")
        path = joinpath(opt.generator_dir, filename)
        name = startswith(filename, "generator_") ? replace(filename, "." => "_") :
            "generator_" * replace(filename, "." => "_")
        isfile(path) && push!(result, name => file_sha256(path))
    end
    return result
end

function benchmark_sector_20260906_v1(opt, recorder, workspace, required_ceiling,
                                     cfs, qnf, base, ry, cache_dir)
    labels = (base..., ry)
    sector = with_phase(recorder, "basis_ry$(ry)") do
        full_kk_make_sector_20260905_v1(labels, cfs, qnf)
    end
    if opt.workload == "basis"
        path = joinpath(opt.outdir, "basis_ry$(ry)_fingerprint.tsv")
        open(path, "w") do io
            println(io, "key\tvalue")
            println(io, "schema\t", BENCHMARK_SCHEMA)
            println(io, "profile\t", opt.benchmark_profile.name)
            println(io, "shard_id\t", opt.shard_id)
            println(io, "labels\t", join(labels, ','))
            println(io, "basis_dim\t", sector.basis.dim)
            println(io, "szz\t", sector.basis.szz)
            println(io, "ncf\t", sector.basis.cfs.ncf)
            println(io, "e0\t", opt.e0)
            println(io, "required_ceiling\t", required_ceiling)
            println(io, "ncv\t", opt.ncv)
            println(io, "nstates\t", opt.nstates)
            println(io, "eig_tol\t", opt.eig_tol)
            for (name, digest) in input_hashes_20260906_v1(opt)
                println(io, "input_sha256_", name, '\t', digest)
            end
        end
        return (sector=sector, levels=nothing, fingerprint=path)
    end
    local_opt = (nm=opt.nm, nstates=opt.nstates, ncv=opt.ncv, eig_tol=opt.eig_tol,
                 num_th=opt.benchmark_profile.omp_threads_per_process)
    item = with_phase(recorder, "cache_ry$(ry)_h_l2_c2") do
        full_kk_compute_cache_20260905_v1(local_opt, workspace, labels, sector,
                                          required_ceiling, cache_dir)
    end
    fingerprint = joinpath(opt.outdir, "sector_ry$(ry)_fingerprint.tsv")
    write_sector_fingerprint(fingerprint;
        benchmark_profile=opt.benchmark_profile, shard_id=opt.shard_id, labels=labels,
        basis_dim=sector.basis.dim, levels=item.levels, diagnostics=item.diagnostics,
        state_path=item.state_path, e0=opt.e0, required_ceiling=required_ceiling,
        ncv=opt.ncv, nstates=opt.nstates, eig_tol=opt.eig_tol,
        input_hashes=input_hashes_20260906_v1(opt))
    return (sector=sector, levels=item.levels, fingerprint=fingerprint)
end

function run_benchmark_20260906_v1(opt)
    require_benchmark_inputs_20260906_v1(opt)
    assert_runtime_contract_20260906_v1(opt)
    recorder = PhaseRecorder(joinpath(opt.outdir, "phases.tsv");
        profile=opt.benchmark_profile.name, rank=opt.rank, sector=opt.sector)
    write_runtime_metadata(joinpath(opt.outdir, "runtime_metadata.tsv");
        benchmark_profile=opt.benchmark_profile, rank=opt.rank, sector=opt.sector,
        workload=opt.workload, fuzzified_threads=FuzzifiED.NumThreads,
        blas_threads=BLAS.get_num_threads())
    generator, workspace = benchmark_workspace_20260906_v1(opt, recorder)
    required_ceiling = opt.e0 + 5.5 / generator.alpha
    base = shard_base_20260906_v1(opt)
    qnf = dqcp_qnf(opt.nm)
    cfs = with_phase(recorder, "configurations") do
        Confs(4 * opt.nm, [2 * opt.nm, 0, 0, 0], dqcp_qnd(opt.nm);
              num_th=opt.benchmark_profile.omp_threads_per_process, disp_std=false)
    end
    cache_dir = joinpath(opt.outdir, "cache")
    mkdir(cache_dir)
    sectors = opt.sector == "pair" ? (-1, 1) : (parse(Int, opt.sector),)
    retained = Any[]
    for ry in sectors
        push!(retained, benchmark_sector_20260906_v1(
            opt, recorder, workspace, required_ceiling, cfs, qnf, base, ry, cache_dir))
    end
    open(joinpath(opt.outdir, "WORKER_COMPLETE"), "w") do io
        println(io, BENCHMARK_SCHEMA)
        println(io, "profile=", opt.benchmark_profile.name)
        println(io, "rank=", opt.rank)
        println(io, "sector=", opt.sector)
        println(io, "workload=", opt.workload)
        println(io, "retained_sector_count=", length(retained))
    end
    return retained
end

run_benchmark_20260906_v1(BENCH_OPT)
