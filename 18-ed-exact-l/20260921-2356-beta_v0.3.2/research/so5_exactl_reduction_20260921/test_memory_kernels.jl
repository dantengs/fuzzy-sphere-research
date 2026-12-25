# Deterministic arithmetic / allocation / file-contract tests, no physics sectors.
using LinearAlgebra, Random, Test, TOML, Serialization
include("basis.jl")
using .ExactLReduction
using .ExactLReduction.MemoryKernels
BLAS.set_num_threads(1)
old_residual(y,x,c)=norm(y-c*x)
old_hermitian(A)=norm(A-A')
old_orthogonal(W)=norm(W'*W-I)
function old_symmetrize!(H)
    S=(H+H')/2;correction=norm(S-H);H.=S;correction
end
function allocation_metrics(x::Vector{T},y::Vector{T},A::Matrix{T},B::Matrix{T},W::Matrix{T}) where T
    for _ in 1:3
        old_residual(y,x,0.37);residual_norm(y,x,0.37)
        old_hermitian(A);hermitian_defect(A)
        old_orthogonal(W);orthogonality_defect(W)
        copyto!(B,A);old_symmetrize!(B);copyto!(B,A);symmetrize_with_correction!(B)
    end
    metrics=Dict{String,Int}()
    metrics["old_residual"]=@allocated old_residual(y,x,0.37)
    metrics["new_residual"]=@allocated residual_norm(y,x,0.37)
    metrics["old_hermitian"]=@allocated old_hermitian(A)
    metrics["new_hermitian"]=@allocated hermitian_defect(A)
    metrics["old_orthogonality"]=@allocated old_orthogonal(W)
    metrics["new_orthogonality"]=@allocated orthogonality_defect(W)
    copyto!(B,A);metrics["old_symmetrize"]=@allocated old_symmetrize!(B)
    copyto!(B,A);metrics["new_symmetrize"]=@allocated symmetrize_with_correction!(B)
    metrics
end

function run_tests()
    rng=MersenneTwister(20260921)
    results=Dict{String,Any}("scope"=>"Deterministic synthetic arrays and temporary file contracts; no small-N physical calculation",
        "cases"=>Any[],"allocation_bytes"=>Dict{String,Any}())
    @testset "real and complex residuals, Hermitian and Gram norms" begin
        for T in (Float64,ComplexF64),shape in ((0,0),(1,1),(7,3),(3,7),(8,0),(0,4))
            y=randn(rng,T,shape...);x=randn(rng,T,shape...)
            for c in (0.0,0.37,-2.0,0.3+0.4im)
                measured=residual_norm(y,x,c);reference=old_residual(y,x,c)
                @test isapprox(measured,reference;rtol=4e-15,atol=2e-14)
            end
            measured=orthogonality_defect(y);reference=old_orthogonal(y)
            @test isapprox(measured,reference;rtol=4e-15,atol=2e-14)
            push!(results["cases"],Dict("type"=>string(T),"rows"=>shape[1],"cols"=>shape[2],"orthogonality_error"=>abs(measured-reference)))
        end
        for T in (Float64,ComplexF64),n in (0,1,4,13)
            A=randn(rng,T,n,n);B=copy(A);ref=copy(A)
            @test isapprox(hermitian_defect(A),old_hermitian(A);rtol=4e-15,atol=2e-14)
            correction=symmetrize_with_correction!(B);expected=old_symmetrize!(ref)
            @test B==ref
            @test ishermitian(B)
            @test isapprox(correction,expected;rtol=4e-15,atol=2e-14)
        end
        @test_throws DimensionMismatch residual_norm(zeros(3),zeros(4),1.0)
        @test_throws DimensionMismatch hermitian_defect(zeros(2,3))
        @test_throws DimensionMismatch symmetrize_with_correction!(zeros(3,2))
        @test isapprox(residual_norm([1e300,1e-300],zeros(2),1.0),1e300;rtol=2e-15)
        @test isnan(residual_norm([Inf,NaN],zeros(2),1.0))
        @test isinf(residual_norm([Inf,1.0],zeros(2),1.0))
        @test residual_norm(zeros(4),zeros(4),1.0)==0.0
        x=randn(rng,ComplexF64,18);@test residual_norm(view(x,1:2:17),view(x,2:2:18),0.4)≈norm(x[1:2:17]-0.4x[2:2:18])
    end
    @testset "steady-state allocations" begin
        for T in (Float64,ComplexF64)
            x=randn(rng,T,1536);y=randn(rng,T,1536);A=randn(rng,T,48,48);B=copy(A);W=randn(rng,T,96,24)
            metrics=allocation_metrics(x,y,A,B,W)
            for field in ("new_residual","new_hermitian","new_symmetrize");@test metrics[field]==0;end
            gram_payload=sizeof(T)*size(W,2)^2
            @test metrics["new_orthogonality"]<=gram_payload+512
            @test metrics["old_orthogonality"]-metrics["new_orthogonality"]>=gram_payload
            results["allocation_bytes"][string(T)]=metrics
        end
    end
    @testset "immutable payload and atomic report" begin
        mktempdir() do dir
            W=randn(rng,5,3);Hd=Matrix{Float64}(I,3,3);Hp=zeros(3,3);metadata=Dict("target"=>"synthetic")
            save_payload_once(dir;W,Hd,Hp,metadata)
            original=read(joinpath(dir,"reduced.jls"))
            loaded=deserialize(joinpath(dir,"reduced.jls"))
            @test loaded.W==W && loaded.Hd==Hd && loaded.Hp==Hp && loaded.metadata==metadata
            @test_throws ErrorException save_payload_once(dir;W,Hd,Hp,metadata)
            update_report(dir,Dict("status"=>"first"));update_report(dir,Dict("status"=>"second"))
            @test TOML.parsefile(joinpath(dir,"report.toml"))["status"]=="second"
            @test read(joinpath(dir,"reduced.jls"))==original
            @test sort(readdir(dir))==["reduced.jls","report.toml"]
            @test_throws ErrorException ExactLReduction.atomic_file_write(joinpath(dir,"report.toml");replace=true) do io
                write(io,"incomplete");error("simulated writer failure")
            end
            @test TOML.parsefile(joinpath(dir,"report.toml"))["status"]=="second"
            @test sort(readdir(dir))==["reduced.jls","report.toml"]
        end
    end
    results["status"]="PASS_SYNTHETIC_KERNEL_AND_FILE_CONTRACT_TESTS"
    open(joinpath(@__DIR__,"memory_kernel_validation.toml"),"w") do io;TOML.print(io,results);end
    println(results["allocation_bytes"])
end
abspath(PROGRAM_FILE)==(@__FILE__) && run_tests()
