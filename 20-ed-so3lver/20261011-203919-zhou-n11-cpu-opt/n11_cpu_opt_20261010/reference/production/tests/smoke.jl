using Test
module Spectrum
include(joinpath(@__DIR__,"../code/extend_targets.jl"))
end
module KK
include(joinpath(@__DIR__,"../code/run_kk.jl"))
end
using TOML, Serialization, SHA, LinearAlgebra
length(ARGS)==3||error("smoke.jl N FROZEN_LOWN_SOURCE OUTPUT")
N=parse(Int,ARGS[1]);N in (4,6)||error("Low-N only")
source=abspath(ARGS[2]);out=abspath(ARGS[3]);mkpath(out)
old=Spectrum.checked_checkpoint(joinpath(source,"run.ckpt")).meta
profile=joinpath(out,"profile.toml")
p=Dict("N"=>N,"g"=>old.g,"source_root"=>source,"output_root"=>joinpath(out,"results"),
    "source_run_sha256"=>Spectrum.hashfile(joinpath(source,"run.ckpt/payload.jls")),
    "basis_sha256"=>Spectrum.hashfile(joinpath(source,"segment_spaces.ckpt/payload.jls")),
    "build_native"=>2,"build_blas"=>2,"action_threads"=>2,"initial_nev"=>8,"maximum_nev"=>160)
Spectrum.write_toml(profile,p)
@testset "frontier and finite resource bounds" begin
    @test !Spectrum.frontier_status([1.,2.],100,3.)
    @test !Spectrum.frontier_status([1.,2.,2.],100,1.)
    @test Spectrum.frontier_status([1.,2.,3.],100,2.)
    @test Spectrum.frontier_status([1.,2.],2,100.)
    @test Spectrum.requests(8,30,100)==[8,16,24,30]
end
Spectrum.extend_pair(profile,0,0)
KK.kk_pair(profile,0,0)
@testset "independent rank-one CG weights and reverse actions" begin
    cg=Spectrum.FuzzifiED.SO3lver.WignerSymbols.clebschgordan
    for lf in 1:3, m in -2:2
        # Direct magnetic-component sum, separate from the production weight rule.
        w=sum(abs2(Float64(cg(2,m,1,q,lf,m+q))) for q in -1:1 if abs(m+q)<=lf)
        @test isapprox(w,[3/5,1.,7/5][lf];atol=1e-14)
    end
    terms=KK.generator_candidates(N)
    sp=KK.basis_pair(p,0,0)
    S=KK.frozen_window(p,0,0,2)
    ss=KK.BuildCompSpace(sp,[2N,0,0],4)
    for lf in 1:3
        e=Spectrum.checked_checkpoint(joinpath(p["output_root"],"kk/edges","s0_s0_L2_to_L$(lf).ckpt"))
        T=KK.target_window(p,0,0,lf,profile)
        ts=KK.BuildCompSpace(sp,[2N,0,0],2lf)
        for (candidate,t) in enumerate((terms.density_squared,terms.symplectic_pair_squared))
            KK.threads(p,:build)
            reverse=KK.BuildCompOperator(ts,ss,t,KK.BuildSegOperators(sp,t),2;disp_std=false)
            KK.threads(p,:action)
            R=hcat([S.V'*(reverse*T.V[:,j]) for j in eachindex(T.E)]...)
            factor=(-1)^(2-lf)*sqrt((2lf+1)/5)
            @test norm(R-factor*e.overlaps[candidate]')<=1e-7*max(1,norm(R))
        end
    end
end
receipt=Dict{String,Any}("status"=>"passed","N"=>N,"g"=>old.g,"scope"=>"pair00 all saved L0/L1/L2 sources; all target L0/L1/L2/L3; independent lowest-window solve","profile_sha"=>Spectrum.hashfile(profile),"code_sha"=>Spectrum.code_sha(),"test_sha"=>Spectrum.hashfile(@__FILE__))
@testset "source coverage and independent algebra replay" begin
    for l in 0:2
        q=Spectrum.checked_checkpoint(joinpath(p["output_root"],"kk/projections",Spectrum.key(0,0,l)*".ckpt"))
        @test sum(length(c.source_ids) for c in q.channels)==length(q.source_E)
        @test all(isempty(c.excluded_ids)&&isempty(c.missing_L) for c in q.channels)
        for c in q.channels
            @test minimum(eigvals(Hermitian(c.K2)))>=-1e-8
            @test norm(c.Q'*c.Q-I)<=1e-7
            @test norm(c.Q'*Diagonal(q.source_E[c.source_ids])*c.Q-Diagonal(c.energies))<=1e-7
        end
        receipt["L$(l)_sources"]=length(q.source_E)
    end
    fakeS=(E=[1.,2.],C2=[0.,0.])
    missing=KK.classify_edges(Any[],fakeS,2,[1.,0.])
    @test missing[1].status=="incomplete"&&missing[1].K2===nothing
    @test missing[1].missing_L==[1,2,3]
end
Spectrum.write_toml(joinpath(out,"acceptance.toml"),receipt)
println("N11_GENERIC_SMOKE_PASS N=",N)
