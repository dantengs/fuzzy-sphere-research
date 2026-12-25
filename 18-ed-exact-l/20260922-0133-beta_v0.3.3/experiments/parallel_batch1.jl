using LinearAlgebra, Random, Statistics, Test, TOML
using FuzzySphereCore
import SO5DQCP
include("n8_pipeline.jl")
BLAS.set_num_threads(1)
function timing(f)
    f(); times=Float64[]
    for _ in 1:5;push!(times,@elapsed f());end
    Dict("median_seconds"=>median(times),"minimum_seconds"=>minimum(times),"maximum_seconds"=>maximum(times),
        "samples_seconds"=>times,"allocated_bytes"=>@allocated(f()))
end
function run_batch1(N,out)
    mkpath(out);rng=MersenneTwister(62021)
    r=Dict{String,Any}("N"=>N,"threads"=>Threads.nthreads(),"blas_threads"=>BLAS.get_num_threads(),
        "scope"=>"Same new implementation serial/parallel, warmed five-repeat kernels; no old-version end-to-end run",
        "full_physics_executed"=>false)
    function save()
        open(joinpath(out,"batch1.toml"),"w") do io;TOML.print(io,r;sorted=true);end
    end
    prepare,theta=model_preparation("dqcp",N)
    spaces=Dict{String,Any}()
    for (name,L,vector) in (("scalar",0,false),("descendant",1,false),("vector",0,true))
        t=@timed prepare(L;vector);p=t.value;spaces[name]=p
        r["prepare_"*name]=Dict("seconds"=>t.time,"allocated_bytes"=>t.bytes,"full_dimension"=>p.space.dim,"compact_dimension"=>size(p.U,2))
        println((phase="prepared",name,seconds=t.time));flush(stdout);save()
    end
    p=spaces["scalar"];gens=SO5DQCP.dqcp_generators(N)
    serial=SO5DQCP.generator_action(p.space.transition_sector,gens.C,:C;parallel=false)
    threaded=SO5DQCP.generator_action(p.space.transition_sector,gens.C,:C;parallel=true)
    @test all(a.out_channel==b.out_channel && a.coefficient==b.coefficient && a.block==b.block for (a,b) in zip(serial.actions,threaded.actions))
    r["P08"]=Dict("serial"=>timing(()->SO5DQCP.generator_action(p.space.transition_sector,gens.C,:C;parallel=false)),
        "parallel"=>timing(()->SO5DQCP.generator_action(p.space.transition_sector,gens.C,:C;parallel=true)),"all_channel_blocks_equal"=>true)
    actions=SO5DQCP.build_cd8(p.space.transition_sector);gs=Tuple(actions)
    u0=SO5DQCP.orbit_isometry(gs;parallel=false);u1=SO5DQCP.orbit_isometry(gs;parallel=true)
    @test size(u0)==size(u1)
    q=randn(rng,size(u0,2));q/=norm(q)
    full=apply(u0,q);perror=norm(full-apply(u1,apply(u1',full)))
    @test perror<1e-10
    r["P09"]=Dict("serial"=>timing(()->SO5DQCP.orbit_isometry(gs;parallel=false)),"parallel"=>timing(()->SO5DQCP.orbit_isometry(gs;parallel=true)),"projection_error"=>perror)
    u=spaces["descendant"].U;x=randn(rng,ComplexF64,size(u,2));y0=zeros(ComplexF64,size(u,1));y1=similar(y0)
    SO5DQCP.lift_isometry!(y0,u,x;parallel=false);SO5DQCP.lift_isometry!(y1,u,x;parallel=true);@test y0==y1
    z0=similar(x);z1=similar(x)
    SO5DQCP.restrict_isometry!(z0,u,y0;parallel=false);SO5DQCP.restrict_isometry!(z1,u,y1;parallel=true)
    @test z0==z1 && norm(z1-x)<1e-9*norm(x)
    r["P11"]=Dict("lift_serial"=>timing(()->SO5DQCP.lift_isometry!(y0,u,x;parallel=false)),
        "lift_parallel"=>timing(()->SO5DQCP.lift_isometry!(y1,u,x;parallel=true)),
        "restrict_serial"=>timing(()->SO5DQCP.restrict_isometry!(z0,u,y0;parallel=false)),
        "restrict_parallel"=>timing(()->SO5DQCP.restrict_isometry!(z1,u,y1;parallel=true)),"complex_action_exact"=>true,"orthogonality_error"=>norm(z1-x))
    old=Any[physical_candidates("dqcp",spaces["scalar"],spaces["descendant"];parallel=false)...]
    new=Any[physical_candidates("dqcp",spaces["scalar"],spaces["descendant"];parallel=true)...]
    push!(old,vector_insertion("dqcp",spaces["scalar"],spaces["vector"];parallel=false))
    push!(new,vector_insertion("dqcp",spaces["scalar"],spaces["vector"];parallel=true))
    ops=Dict{String,Any}()
    for (name,a,b) in zip(("density","pair","vector"),old,new)
        x=randn(rng,ComplexF64,size(a,2),3);z=randn(rng,ComplexF64,size(a,1),3)
        y0=apply(a,x);y1=apply(b,x)
        err=norm(y0-y1);merr=norm(z'*y0-z'*y1)
        @test err<1e-9 && merr<1e-8
        xf=randn(rng,ComplexF64,size(a.operator,2),2)
        ferr=norm(apply(a.operator,xf)-apply(b.operator,xf));@test ferr<1e-9
        ops[name]=Dict("full_space_complex_action_error"=>ferr,"projected_complex_action_error"=>err,"complex_matrix_elements_error"=>merr,
            "serial"=>timing(()->apply!(y0,a,x)),"parallel"=>timing(()->apply!(y1,b,x)))
    end
    r["P13"]=ops;r["P24"]=Dict("full_physics_executed"=>false,"reason"=>"This probe verifies actions/projectors; full spectrum and residual validation is a separate batch step")
    r["complete"]=true;save();println("BATCH1_KERNELS_COMPLETE");flush(stdout)
end
run_batch1(parse(Int,ARGS[1]),ARGS[2])
