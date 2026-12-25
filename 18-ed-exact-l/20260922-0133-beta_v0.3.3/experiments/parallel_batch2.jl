using LinearAlgebra, Random, Statistics, Serialization, Test, TOML
using FuzzySphereCore
import SO5DQCP
BLAS.set_num_threads(1)
const AM=FuzzySphereCore.AngularMomentum
function measured(f)
    t=@timed f()
    t.value,Dict("seconds"=>t.time,"allocated_bytes"=>t.bytes,"gc_seconds"=>t.gctime)
end
function benchmark(f)
    f(); times=Float64[];bytes=Int[]
    for _ in 1:3
        t=@timed f();push!(times,t.time);push!(bytes,t.bytes)
    end
    Dict("median_seconds"=>median(times),"samples_seconds"=>times,"allocated_bytes"=>bytes)
end
function check_batch2(N,out)
    mkpath(out);rng=MersenneTwister(20260921)
    result=Dict{String,Any}("N"=>N,"threads"=>Threads.nthreads(),"blas_threads"=>BLAS.get_num_threads(),"full_physics_executed"=>false)
    function save()
        open(joinpath(out,"batch2.toml"),"w") do io;TOML.print(io,result;sorted=true);end
    end
    cg_keys=[(j,m,j,-m,k,0) for j in 1:10 for m in -j:2:j for k in 0:2:2j]
    expected=[AM.phase((a-c+M)÷2)*sqrt(J+1.0)*AM.wigner3j(a,c,J,b,d,-M) for (a,b,c,d,J,M) in cg_keys]
    for (name,cache) in (("CG",AM._CG),("SIXJ",AM._SIXJ))
        for i in 1:32;lock(()->empty!(cache.shards[i]),cache.locks[i]);end
    end
    actual=zeros(length(cg_keys))
    SO5DQCP.foreach_chunk(length(cg_keys);grain=1) do i
        actual[i]=AM.cg(cg_keys[i]...)
    end
    @test actual==expected
    sj=[(j,j,k,j,j,k) for j in 1:10 for k in 0:2:2j]
    expected6=[AM.sixj(k...) for k in sj]
    for i in 1:32;lock(()->empty!(AM._SIXJ.shards[i]),AM._SIXJ.locks[i]);end
    actual6=zeros(length(sj))
    SO5DQCP.foreach_chunk(length(sj);grain=1) do i;actual6[i]=AM.sixj(sj[i]...);end
    @test expected6==actual6
    total=0.0;for j in 1:600;total+=log(j);end;@test AM.logfact(600)==total
    result["P07"]=Dict("CG_cold_concurrent_exact"=>true,"SIXJ_cold_concurrent_exact"=>true,"CG_keys"=>length(cg_keys),"SIXJ_keys"=>length(sj),"large_logfact_recurrence_exact"=>true)
    warm=SO5DQCP.build_sector(4)
    serial,t0=measured(()->SO5DQCP.build_sector(N;parallel_assembly=false,strip_transients=false))
    threaded,t1=measured(()->SO5DQCP.build_sector(N;parallel_assembly=true,strip_transients=false))
    for name in fieldnames(SO5DQCP.LazyTransitionTables)
        a=getfield(serial.transition_sector.transitions,name);b=getfield(threaded.transition_sector.transitions,name)
        @test keys(a)==keys(b)
        for key in keys(a)
            @test length(a[key])==length(b[key])
            @test all(SO5DQCP.cluster_key(x)==SO5DQCP.cluster_key(y) && A==B for ((x,A),(y,B)) in zip(a[key],b[key]))
        end
    end
    for name in (:hden_tasks,:hpair_base_tasks,:transfer_forward_tasks)
        a=getfield(serial,name);b=getfield(threaded,name)
        @test length(a)==length(b)
        @test all((x.out_group,x.in_group,x.coefficient)==(y.out_group,y.in_group,y.coefficient) && x.R13==y.R13 && x.R24==y.R24 for (x,y) in zip(a,b))
    end
    x=randn(rng,ComplexF64,serial.dim,3)
    h0=SO5DQCP.hamiltonian(serial,-.8904);h1=SO5DQCP.hamiltonian(threaded,-.8904)
    @test apply(h0,x)==apply(h1,x)
    factor_count(s)=length(IdDict(R=>nothing for name in (:hden_tasks,:hpair_base_tasks,:transfer_forward_tasks) for b in getfield(s,name) for R in (b.R13,b.R24)))
    @test factor_count(serial)==factor_count(threaded)
    result["P04_P05"]=Dict("serial"=>t0,"parallel"=>t1,"transition_matrices_exact"=>true,"task_order_and_factors_exact"=>true,"full_complex_H_action_exact"=>true,"unique_factors"=>factor_count(serial),"scope"=>"Reference-first warms angular coefficients; allocation/physics comparison, not isolated cold speedup")
    println("H_TABLES_TASKS_EXACT");flush(stdout);save()
    # Explicitly overlap two different Towers; also verify shared-Tower locking.
    jobs=[Threads.@spawn SO5DQCP.build_sector(4;parallel_assembly=false) for _ in 1:2]
    a,b=fetch.(jobs);@test a.dim==b.dim
    shared=SO5DQCP.Tower(4)
    jobs=[Threads.@spawn SO5DQCP.build_sector(4;tower=shared,parallel_assembly=false) for _ in 1:2]
    a,b=fetch.(jobs);q=randn(rng,a.dim);@test apply(SO5DQCP.hamiltonian(a,-.7),q)==apply(SO5DQCP.hamiltonian(b,-.7),q)
    io=IOBuffer();serialize(io,shared);seekstart(io);restored=deserialize(io)
    @test restored.N==4 && !islocked(restored.build_lock)
    result["P01"]=Dict("independent_Towers_concurrent"=>true,"shared_Tower_serialized_exact"=>true,"Tower_roundtrip"=>true)
    target=SO5DQCP.observable_sector(threaded;two_L=2)
    a=SO5DQCP.generator_candidates(threaded,target;two_M_source=0,two_M_target=0,parallel_assembly=false)
    b=SO5DQCP.generator_candidates(threaded,target;two_M_source=0,two_M_target=0,parallel_assembly=true)
    @test apply(a.density_squared,x)==apply(b.density_squared,x)
    @test apply(a.pair_squared,x)==apply(b.pair_squared,x)
    charged=SO5DQCP.observable_sector(threaded;q1=1,q2=1)
    c=SO5DQCP.vector_tensor(threaded,charged,:plus;two_M_source=0,two_M_target=0,parallel_assembly=false)
    d=SO5DQCP.vector_tensor(threaded,charged,:plus;two_M_source=0,two_M_target=0,parallel_assembly=true)
    @test apply(c,x)==apply(d,x)
    result["P14"]=Dict("full_complex_candidates_exact"=>true,"full_complex_vector_exact"=>true,
        "vector_serial"=>benchmark(()->SO5DQCP.vector_tensor(threaded,charged,:plus;two_M_source=0,two_M_target=0,parallel_assembly=false)),
        "vector_parallel"=>benchmark(()->SO5DQCP.vector_tensor(threaded,charged,:plus;two_M_source=0,two_M_target=0,parallel_assembly=true)),
        "serial"=>benchmark(()->SO5DQCP.generator_candidates(threaded,target;two_M_source=0,two_M_target=0,parallel_assembly=false)),
        "parallel"=>benchmark(()->SO5DQCP.generator_candidates(threaded,target;two_M_source=0,two_M_target=0,parallel_assembly=true)))
    result["complete"]=true;save();println("BATCH2_COMPLETE");flush(stdout)
end
check_batch2(parse(Int,ARGS[1]),ARGS[2])
