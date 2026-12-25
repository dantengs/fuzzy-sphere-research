include(joinpath(@__DIR__,"worker.jl"))
using Test

const TEST_ROOT=joinpath(@__DIR__,"worker_validation")
mkpath(TEST_ROOT)
function smoke_config(n,L,q1,q2,p,c2,count;dimension,dense_limit=2500,points)
    Dict{String,Any}("n"=>n,"L"=>L,"q1"=>q1,"q2"=>q2,"p"=>p,"c2"=>c2,
        "count"=>count,"threads"=>1,"workers"=>1,"native_threads"=>1,
        "expected_dimension"=>dimension,"dense_limit"=>dense_limit,"assembly_guard_gib"=>8.,
        "cache_dir"=>joinpath(TEST_ROOT,"cache"),"points"=>points)
end
point(id,u,h)=Dict{String,Any}("id"=>id,"U1"=>u,"h1"=>h)
function execute(name,cfg)
    config=joinpath(TEST_ROOT,name*".toml");output=joinpath(TEST_ROOT,name*"_result.toml")
    isfile(config) && error("preserve existing smoke config $config")
    open(config,"w") do io;TOML.print(io,cfg);end
    result=run_worker(config,output)
    @test result["status"]=="complete"
    @test result["config"]==cfg
    @test file_sha(output)==strip(read(output*".sha256",String))
    return result
end

reports=Dict{String,Any}()
# The earlier separate-process N5 A/B smoke is the persistent frame/cache seed.
existing=TOML.parsefile(joinpath(TEST_ROOT,"n5_neutral_result.toml"))
@test existing["status"]=="complete"
@test all(p["status"]=="accepted" for p in existing["points"])
reports["n5_cross_batch"]=execute("n5_cross_batch",smoke_config(5,0,0,0,0,0.,2;
    dimension=46,points=[point("C",.157,-.085)]))
@test reports["n5_cross_batch"]["cache"]["hit"]
@test only(reports["n5_cross_batch"]["points"])["previous_point_overlap"]["reference_exists"]
@test only(reports["n5_cross_batch"]["points"])["previous_point_overlap"]["across_batches_verified"]

reference=TOML.parsefile(joinpath(@__DIR__,"..","o5_locked_tuning_20261005","results","scan_n6.toml"))
channels=(("vacuum_S",0,0,0,0,0.,2,284),("phi",0,1,0,1,2.,1,189),
          ("T2",0,2,0,0,5.,1,115),("J",1,1,1,0,3.,1,446),
          ("stress",2,0,0,0,0.,1,1090),("dphi",1,1,0,1,2.,1,521),
          ("dS",1,0,0,0,0.,1,702),("dT2",1,2,0,0,5.,1,267),
          ("ddphi",2,1,0,1,2.,1,780))
history_error=0.
for (name,L,q1,q2,p,c2,count,dimension) in channels
    report=execute("n6_"*name,smoke_config(6,L,q1,q2,p,c2,count;dimension,
          points=[point("A",.197,-.0985),point("B",.162,-.085)]))
    for actual in report["points"]
        old=only(filter(p->p["U1"]==actual["U1"]&&p["h1"]==actual["h1"],reference["points"]))
        expected=name=="vacuum_S" ? [old["energies"]["vacuum"],old["energies"]["S"]] : [old["energies"][name]]
        difference=maximum(abs.(actual["energies"]-expected))
        @test difference<1e-8
        global history_error=max(history_error,difference)
    end
    reports["n6_"*name]=Dict("status"=>report["status"],"dimension"=>report["dimension"],
        "methods"=>[p["method"] for p in report["points"]])
    GC.gc()
end

# Deliberately disable dense selection once to execute every dual-block gate.
small_dense=execute("n5_stress_dense",smoke_config(5,2,0,0,0,0.,1;dimension=170,
           points=[point("A",.197,-.0985)]))
small_block=execute("n5_stress_dual",smoke_config(5,2,0,0,0,0.,1;dimension=170,dense_limit=0,
           points=[point("A",.197,-.0985)]))
blockrow=only(small_block["points"])
@test blockrow["method"]=="dual_block_certified"
@test blockrow["lower_cluster_span_min"]>1-1e-7
block_error=maximum(abs.(only(small_dense["points"])["energies"]-blockrow["energies"]))
@test block_error<1e-8
reports["forced_dual_block"]=Dict("status"=>"passed","dense_energy_error"=>block_error,
    "lower_cluster_span_min"=>blockrow["lower_cluster_span_min"],
    "lower_clusters_checked"=>length(blockrow["lower_clusters"]),
    "max_H_residual"=>blockrow["max_H_residual"],"max_C2_residual"=>blockrow["max_C2_residual"])
save_atomic(joinpath(TEST_ROOT,"validation_summary.toml"),Dict("status"=>"passed",
    "N6_history_points"=>2,"N6_history_channels"=>9,"maximum_N6_history_energy_error"=>history_error,
    "scope"=>"correctness only, no performance benchmark", "checks"=>reports))
println("WORKER_VALIDATION_PASS N6_history_error=",history_error," forced_block_error=",block_error)
