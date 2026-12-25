using SO5DQCP, FuzzySphereCore, LinearAlgebra, TOML
BLAS.set_num_threads(1)
const REPO = normpath(joinpath(@__DIR__,"..","..","kimi-ds-gemini"))
const OUT = @__DIR__
mode = ARGS[1]
println("MODE=", mode, " JULIA=", VERSION, " DEFAULT_THREADS=", Threads.nthreads(), " INTERACTIVE_THREADS=", Threads.nthreads(:interactive))
flush(stdout)

if mode == "pool"
    try
        pool_sector = SO5DQCP.build_sector(2)
        println("POOL_BUILD_SUCCEEDED dim=", pool_sector.dim)
    catch err
        println("POOL_BUILD_ERROR")
        showerror(stdout, err, catch_backtrace())
        println()
    end
elseif mode == "spawn"
    s = SO5DQCP.build_sector(2)
    C = SO5DQCP.so5_casimir(s; parallel=false)
    x = ones(s.dim)
    println("MAIN_CALL_NORM=", norm(C*x))
    try
        action_workspace(C)
        println("CLONE_SUCCEEDED")
    catch err
        println("CLONE_ERROR=",sprint(showerror,err))
    end
    # Build independent actions directly so clone constructor failure does not
    # hide the separate static-scheduling failure. No production monkeypatches.
    clones = [SO5DQCP.so5_casimir(s;parallel=false) for _ in 1:4]
    jobs = [Threads.@spawn begin
        tid = Threads.threadid()
        try
            y = clones[i]*x
            (index=i, thread=tid, success=true, detail=string(norm(y)))
        catch err
            (index=i, thread=tid, success=false, detail=sprint(showerror, err))
        end
    end for i in 1:4]
    for job in jobs
        println("SPAWN_RESULT=", fetch(job))
    end
elseif mode == "constructors"
    s = SO5DQCP.build_sector(2)
    target = SO5DQCP.observable_sector(s;two_L=2)
    try
        SO5DQCP.generator_candidates(s,target;parallel=false)
        println("GENERATOR_CANDIDATES_SUCCEEDED")
    catch err
        println("GENERATOR_CANDIDATES_ERROR=",sprint(showerror,err))
    end
    C=SO5DQCP.so5_casimir(s)
    terms=[(f,b) for (f,b) in C.terms]
    println("INFERRED_CASIMIR_TERMS_TYPE=",typeof(terms))
    try
        SO5DQCP.SO5Casimir(s.dim,terms)
        println("CASIMIR_TYPED_TERMS_SUCCEEDED")
    catch err
        println("CASIMIR_TYPED_TERMS_ERROR=",sprint(showerror,err))
    end
elseif mode == "checkpoint"
    include(joinpath(REPO, "experiments", "run_dqcp_sector.jl"))
    for empty_case in (false, true)
        case_name = empty_case ? "checkpoint_empty" : "checkpoint_wrong_parameters"
        case_dir = joinpath(OUT, case_name)
        mkpath(case_dir)
        checkpoint_path = joinpath(case_dir, "checkpoint_raw_eigs.toml")
        fixture = Dict{String,Any}(
            "status"=>"SOLVED", "sector_dim"=>999999,
            "ed_seconds"=>123.0, "values"=>empty_case ? Float64[] : [-123.456],
            "residuals"=>empty_case ? Float64[] : [0.0],
            "c2_dev"=>empty_case ? Float64[] : [0.0],
            "N"=>8, "two_L"=>4, "q1"=>2, "q2"=>0,
            "u1"=>8.0, "v1"=>9.0, "target_casimir"=>5.0, "nev"=>1)
        open(checkpoint_path,"w") do io; TOML.print(io,fixture); end
        cp_copy = joinpath(case_dir, "fixture_checkpoint_preserved.toml")
        cp(checkpoint_path, cp_copy; force=true)
        println("CHECKPOINT_CASE=",case_name," fixture_N=8 requested_N=2 fixture_C=5 requested_C=0 requested_nev=6")
        # No ED should run in the buggy implementation; all data come from the fixture.
        run_dqcp_sector(2,0,0,0,1.0,-0.8717,case_dir,6,0.0;method=:unsupported_method)
        summary = TOML.parsefile(joinpath(case_dir,"summary.toml"))
        println("CASE_RESULT=",case_name," summary=",summary)
        println("CHECKPOINT_EXISTS_AFTER=",isfile(checkpoint_path))
    end
else
    error("unknown mode")
end
flush(stdout)
