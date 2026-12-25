using SO5DQCP, FuzzySphereCore, LinearAlgebra, Random, Statistics, TOML, Test
include("shared_observable.jl")
using .SharedObservablePrototype
BLAS.set_num_threads(1)
rows=Dict{String,Any}[]
function timed_samples(f,reps=7)
    f();f()
    # All timing is warm-kernel, not end-to-end time or peak RSS.
    samples=Float64[]
    for _ in 1:reps
        dt=@elapsed begin
            for _ in 1:10
                f()
            end
        end
        push!(samples,dt/10)
    end
    samples
end
@testset "Shared workspace preserves all bilinear phases" begin
    for N in (4,6)
        s=SO5DQCP.build_sector(N;two_L=0)
        for case in (:neutral,:charged)
            t=case==:neutral ? s : SO5DQCP.observable_sector(s;q1=1,q2=1)
            F=zeros(ComplexF64,4,4)
            if case==:neutral
                F[1,1]=1; F[2,2]=im; F[3,3]=-0.3; F[4,4]=-0.7im
            else
                F[1,4]=1; F[2,3]=0.7im
            end
            A=SO5DQCP.flavour_charge(s,t,F;parallel=false)
            B=SharedObservable(A;parallel=false)
            x=randn(MersenneTwister(123),s.dim); xc=complex.(x,randn(MersenneTwister(456),s.dim))
            y=zeros(ComplexF64,t.dim); z=similar(y)
            for v in (x,xc)
                mul!(y,A,v);mul!(z,B,v)
                @test norm(y-z)<=1e-11*max(norm(y),1)
            end
            for parallel in (false,true)
                Ap=SO5DQCP.flavour_charge(s,t,F;parallel)
                Bp=SharedObservable(Ap;parallel)
                for (kind,v) in (("real",x),("complex",xc))
                    mul!(y,Ap,v);mul!(z,Bp,v)
                    @test norm(y-z)<=1e-11*max(norm(y),1)
                    old=timed_samples(()->mul!(y,Ap,v))
                    new=timed_samples(()->mul!(z,Bp,v))
                    oldalloc=@allocated mul!(y,Ap,v)
                    newalloc=@allocated mul!(z,Bp,v)
                    push!(rows,Dict("N"=>N,"case"=>string(case),"input"=>kind,"parallel"=>parallel,
                        "source_dim"=>s.dim,"target_dim"=>t.dim,"flavour_terms"=>length(Ap.terms),
                        "relative_error"=>norm(y-z)/max(norm(y),1),
                        "old_seconds"=>median(old),"new_seconds"=>median(new),
                        "old_samples"=>old,"new_samples"=>new,
                        "old_workspace_bytes"=>workspace_bytes(Ap),"new_workspace_bytes"=>workspace_bytes(Bp),
                        "old_alloc_bytes"=>oldalloc,"new_alloc_bytes"=>newalloc))
                    println(last(rows));flush(stdout)
                end
            end
        end
    end
end
suffix=Threads.nthreads()==1 ? "" : "_$(Threads.nthreads())threads"
open(joinpath(@__DIR__,"shared_observable_results$suffix.toml"),"w") do io
    TOML.print(io,Dict("source_commit"=>"a8d5c4c","julia"=>string(VERSION),"threads"=>Threads.nthreads(),
        "blas_threads"=>BLAS.get_num_threads(),"measurement"=>"warm kernel; buffer bytes not process peak RSS","rows"=>rows))
end
