using LinearAlgebra,Random,Statistics,Test,TOML
using FuzzySphereCore
import SO5DQCP
BLAS.set_num_threads(1)
function bench(f)
    f();s=Float64[];b=Int[]
    for _ in 1:3
        t=@timed f();push!(s,t.time);push!(b,t.bytes)
    end
    Dict("median_seconds"=>median(s),"samples_seconds"=>s,"allocated_bytes"=>b)
end
function run(N,out)
    mkpath(out);rng=MersenneTwister(99)
    result=Dict{String,Any}("N"=>N,"threads"=>Threads.nthreads(),"full_physics_executed"=>false)
    a=SO5DQCP.Tower(N);b=SO5DQCP.Tower(N)
    SO5DQCP.prepare_highest_weights!(a;parallel=false);SO5DQCP.prepare_highest_weights!(b;parallel=true)
    @test a.blocks_cache==b.blocks_cache && a.hw_cache==b.hw_cache
    result["P02"]=Dict("highest_weights_exact"=>true,"serial"=>bench(()->SO5DQCP.prepare_highest_weights!(SO5DQCP.Tower(N);parallel=false)),"parallel"=>bench(()->SO5DQCP.prepare_highest_weights!(SO5DQCP.Tower(N);parallel=true)))
    for (L,q1,q2) in ((0,0,0),(2,0,0),(4,0,0),(0,1,1),(0,2N+1,2N+1))
        c,d=SO5DQCP.four_channels(a,L,q1,q2;parallel=false)
        e,f=SO5DQCP.four_channels(b,L,q1,q2;parallel=true)
        @test c==e && d==f
    end
    result["P03"]=Dict("channels_and_offsets_exact"=>true,"serial"=>bench(()->SO5DQCP.four_channels(a,0,0,0;parallel=false)),"parallel"=>bench(()->SO5DQCP.four_channels(a,0,0,0;parallel=true)))
    @test SO5DQCP.pandya_coefficients(N,2(N-1);parallel=false)==SO5DQCP.pandya_coefficients(N,2(N-1);parallel=true)
    result["P06"]=Dict("coefficients_and_residual_exact"=>true,"serial"=>bench(()->SO5DQCP.pandya_coefficients(N,2(N-1);parallel=false)),"parallel"=>bench(()->SO5DQCP.pandya_coefficients(N,2(N-1);parallel=true)))
    source=SO5DQCP.build_sector(N;tower=b)
    target=SO5DQCP.observable_sector(source;two_L=2)
    A=SO5DQCP.density_tensor(source,target;two_rank=2,parallel=false,two_M_source=0,two_M_target=0)
    B=SO5DQCP.density_tensor(source,target;two_rank=2,parallel=true,two_M_source=0,two_M_target=0)
    x=randn(rng,source.dim);y=randn(rng,target.dim)
    @test isapprox(A*x,B*x;rtol=2e-14,atol=2e-14)
    @test isapprox(A'*y,B'*y;rtol=2e-14,atol=2e-14)
    @test isapprox(dot(y,B*x),dot(B'*y,x);rtol=2e-13,atol=2e-13)
    result["P12"]=Dict("rectangular_and_adjoint_checked"=>true,"serial"=>bench(()->A*x),"parallel"=>bench(()->B*x),"tiles"=>length(B.tiles))
    C=SO5DQCP.so5_casimir(source;parallel_assembly=false)
    D=SO5DQCP.so5_casimir(source;parallel_assembly=true)
    z=randn(rng,ComplexF64,source.dim)
    @test C*z==D*z
    result["P15"]=Dict("full_complex_C2_exact"=>true,"serial"=>bench(()->SO5DQCP.so5_casimir(source;parallel_assembly=false)),"parallel"=>bench(()->SO5DQCP.so5_casimir(source;parallel_assembly=true)))
    result["complete"]=true
    open(joinpath(out,"batch3.toml"),"w") do io;TOML.print(io,result;sorted=true);end
    println("BATCH3_COMPLETE")
end
run(parse(Int,ARGS[1]),ARGS[2])
