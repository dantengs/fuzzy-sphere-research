using Test,TOML,LinearAlgebra,Serialization
using FuzzySphereCore,SO5DQCP
include(joinpath(@__DIR__,"..","experiments","dqcp_cft_spectrum.jl"))

@testset "single-L DQCP spectrum fixture" begin
    mktempdir() do temp
        task=Dict("N"=>2,"theta"=>-0.915,"L"=>0,
            "solver"=>Dict("backend"=>"block_ritz","tol"=>1e-10,"atol"=>1e-9,
                "maxiter"=>1200,"max_states"=>160,"blocksize"=>16,"maxspace"=>128,
                "save_vectors"=>true),
            "branches"=>[Dict("id"=>"b000","q1"=>0,"q2"=>0,"states"=>1,
                              "characters"=>Dict{String,Int}()),
                          Dict("id"=>"b001","q1"=>0,"q2"=>0,"states"=>1,
                              "characters"=>Dict("C"=>1))])
        path=joinpath(temp,"task.toml")
        open(io->TOML.print(io,task),path,"w")
        output=joinpath(temp,"out")
        summary=DQCPCFTSpectrum.run_task(path,output)
        @test summary["status"]=="passed"
        @test summary["sector_build_count"]==1
        @test all(b->b["published"]>=1,summary["branches"])
        @test length(readlines(joinpath(output,"spectrum.csv")))>=2
        @test length(readlines(joinpath(output,"branch_status.csv")))==3
        @test summary["maxspace"]==128
        saved=deserialize(joinpath(output,"b001_vectors.jls"))
        @test saved.format_version==2
        @test saved.basis=="compact exact-L character sector"
        @test size(saved.ritz_vectors,1)==saved.isometry.compact_dimension
        @test eltype(saved.ritz_vectors)<:Real
        sector=SO5DQCP.build_sector(2;two_L=0,q1=0,q2=0)
        H=SO5DQCP.hamiltonian(sector,-0.915)
        plan=SO5DQCP.so5_casimir(sector)
        C2=action_workspace(plan)
        x=zeros(ComplexF64,length(sector)); y=similar(x)
        compact=zeros(ComplexF64,size(saved.ritz_vectors,1))
        for j in eachindex(saved.published_order)
            DQCPCFTSpectrum.saved_compact_column!(compact,saved,j)
            mul!(x,saved.isometry,compact)
            mul!(y,H,x)
            @test norm(y-saved.E[j]*x)<=1e-9
            mul!(y,C2,x) # independent full complex action on saved compact states
            @test norm(y-saved.C2[j]*x)<=DQCPCFTSpectrum.C2_TOL
        end
        raw=lowest_states(H;nev=length(sector),tol=1e-10,atol=1e-9)
        real_result=DQCPCFTSpectrum.labelled_full(raw,sector,nothing,H)
        complex_result=DQCPCFTSpectrum.labelled_full(raw,sector,nothing,H;force_complex=true)
        @test real_result.E≈complex_result.E atol=1e-10
        @test sort(real_result.C)≈sort(complex_result.C) atol=1e-9
        @test maximum(real_result.C2_residual)<=DQCPCFTSpectrum.C2_TOL
        @test real_result.gram<=DQCPCFTSpectrum.GRAM_TOL
        if isdefined(SO5DQCP,:so5_casimir_apply_streamed!)
            for X in (raw.V[:,1:2],complex.(raw.V[:,1:2],reverse(raw.V[:,1:2];dims=2)))
                Y=zeros(ComplexF64,size(X)); reference=similar(Y)
                SO5DQCP.so5_casimir_apply_streamed!(Y,plan,X;purge_terms=true)
                for j in axes(X,2)
                    copyto!(x,view(X,:,j)); mul!(view(reference,:,j),C2,x)
                end
                @test Y≈reference atol=1e-10 rtol=1e-10
            end
        end
        @test DQCPCFTSpectrum.csvcell("a,\"b\"\nc")=="\"a,\"\"b\"\"\nc\""
        @test isnothing(DQCPCFTSpectrum.characters(task["branches"][1]))
    end
end
