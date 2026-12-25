# One bounded pair lifetime: basis/spaces and source vectors shared across stages.
# No concurrent tasks change process-global BLAS state.
include(joinpath(@__DIR__,"extend_targets.jl"))
include(joinpath(@__DIR__,"run_kk.jl"))
function run_pair(profile,a,b;stage="all")
    stage in ("all","targets","kk")||error("stage must be all, targets, or kk")
    p=load_profile(profile);ctx=PairContext(p,a,b;profile_path=profile)
    try
        if stage in ("all","targets")
            phase(p,"pair_targets";detail=key(a,b,-1)) do;extend_pair(profile,a,b;context=ctx);end
        end
        context_drop_operators!(ctx)
        if stage=="all"&&get(p,"collect_between_stages",true)
            # One measured stage-boundary collection releases obsolete H/C2
            # operators before KK SG allocation; never inside actions/eigensolves.
            phase(p,"release_target_operator_memory";detail=key(a,b,-1)) do;GC.gc();end
        end
        if stage in ("all","kk")
            phase(p,"pair_kk";detail=key(a,b,-1)) do;kk_pair(profile,a,b;context=ctx);end
        end
        path=joinpath(p["output_root"],"metrics","pair_$(a)_$(b)_pid$(getpid()).toml")
        write_toml(path,Dict("N"=>p["N"],"g"=>p["g"],"pair"=>[a,b],"stage"=>stage,
            "semantic_sha"=>semantic_digest(p),"code_sha"=>code_sha(),"cache_bytes_at_end"=>ctx.cache_bytes,
            "cache_budget_bytes"=>ctx.max_cache_bytes,"io_counts"=>copy(IO_COUNTS),
            "execution_policy"=>Dict(string(k)=>v for (k,v) in pairs(execution_policy(p)))))
    finally
        context_release!(ctx)
    end
end
if abspath(PROGRAM_FILE)==@__FILE__
    3<=length(ARGS)<=4||error("pair_runner.jl PROFILE sA sB [all|targets|kk]")
    run_pair(ARGS[1],parse(Int,ARGS[2]),parse(Int,ARGS[3]);stage=length(ARGS)==4 ? ARGS[4] : "all")
end
