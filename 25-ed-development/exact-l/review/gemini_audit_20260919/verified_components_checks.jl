using FuzzySphereCore, SO5DQCP, O5Vector, LinearAlgebra, Test, TOML
BLAS.set_num_threads(1)
include("verified_small_dqcp.jl")
using .VerifiedSmallDQCP
records=Dict{String,Any}[]
@testset "Retained components and strict small reference" begin
    for (N,L,c0,expected) in ((3,0,0.0,[3.259530126510192,11.271269873489853]),
                             (4,0,0.0,[4.938828309370863,11.917275988948578,16.923389999999937,21.54574570168054]),
                             (4,2,0.0,[14.051689999999992]))
        r=solve_small_dqcp(N;two_L=L,target_casimir=c0,parallel=true)
        @test r.values ≈ expected atol=1e-10
        @test maximum(r.h_residuals)<1e-10
        @test maximum(r.casimir_residuals)<1e-10
        @test r.complete_target_sector
        push!(records,Dict("model"=>"DQCP","N"=>N,"two_L"=>L,"values"=>r.values,"h_residual"=>maximum(r.h_residuals),"c_residual"=>maximum(r.casimir_residuals)))
    end
    @test_throws ErrorException solve_small_dqcp(3;two_L=2,target_casimir=0.0)
    @test_throws ArgumentError solve_small_dqcp(11)
    # O5 fused assembly must equal the independently assembled affine family.
    for N in (3,4)
        p=O5Vector.prepare_exact_l(N;L=0,q1=0,q2=0,parity=0)
        theta=(U1=0.197,h1=-0.0985)
        ref=Matrix(sum(w*M for (w,M) in zip((1.0,-theta.U1,theta.h1),p.family.terms)))
        fused=O5Vector.assemble_fused_hamiltonian(p.space,p.terms,theta;parallel=false)
        fp=O5Vector.assemble_fused_hamiltonian(p.space,p.terms,theta;parallel=true,num_th=Threads.nthreads())
        @test norm(ref-fused)<1e-10
        @test norm(ref-fp)<1e-10
        row=Dict{String,Any}("model"=>"O5","N"=>N,"dim"=>length(p.space),"fused_error"=>norm(ref-fused),"parallel_fused_error"=>norm(ref-fp))
        for (label,kwargs) in (("default",(;)),("explicit_num_th",(;num_th=1)),("supplied_real_C2",(;C2=real.(p.observables.C2))))
            try
                sol=O5Vector.flavour_hw_nullspace(ref,p.space;casimir=0.0,nev=1,kwargs...)
                row[label*"_values"]=sol.values
                row[label*"_residuals"]=sol.residuals
            catch e
                row[label*"_error"]=sprint(showerror,e)
            end
        end
        push!(records,row)
    end
end
open(joinpath(@__DIR__,"verified_components_results.toml"),"w") do io
    TOML.print(io,Dict("source_commit"=>"a8d5c4c","records"=>records))
end
