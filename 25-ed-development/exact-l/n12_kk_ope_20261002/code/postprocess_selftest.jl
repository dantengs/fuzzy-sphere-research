#!/usr/bin/env julia
# Small numerical convention/coverage regression checks. These do not replace
# the actual frozen low-N state/operator test.
using Test
include(joinpath(@__DIR__,"run_n12_postprocess.jl"))

@testset "SO5 irrep type and first integer Casimir alias" begin
    @test so5_types(5)==["B2[2;0]_dim14"]
    @test so5_types(14)==["B2[4;0]_dim55"]
    @test length(so5_types(15))==2
end

function fixture(li,lf,SE,SC,TE,TC,M;B=zeros(0,0))
    s=(E=Float64.(SE),C2=Float64.(SC),sha="source")
    t=(E=Float64.(TE),C2=Float64.(TC),sha="target")
    G=zeros(2,2,length(SE))
    for j in eachindex(SE);G[1,1,j]=sum(abs2,M[:,j])+1;end
    (li=li,lf=lf,source=s,target=t,overlaps=[Float64.(M),zeros(size(M))],
     image_gram=G,basis_overlap=B)
end

@testset "strict global frontier and honest missing angular coverage" begin
    # An absent C2=5 in the complete target low-energy window is useful evidence
    # below the global guard, but must not authorize the high source at E=4.
    e=fixture(0,1,[1.,4.],[5.,5.],[0.,3.],[0.,2.],zeros(2,2))
    ch=only(classify([e],0,[1.,0.]))
    @test ch.source_ids==[1]
    @test ch.excluded_ids==[2]
    @test ch.result.no_matching_target_but_global_guard==[1]
    @test ch.result.k2_values==[0.]
    e2=fixture(2,1,[1.],[5.],[0.,3.],[0.,2.],zeros(2,1))
    ch2=only(classify([e2],2,[1.,0.]))
    @test ch2.status=="missing_angular_component"
    @test ch2.missing_l==[2,3]
    @test ch2.result===nothing
end

@testset "all three rank-one angular weights" begin
    # Exactly one lowering amplitude in each edge: weights sum to 3 for L1.
    es=[fixture(1,l,[2.],[2.],[1.,4.],[2.,2.],reshape([1.,0.],2,1)) for l in 0:2]
    ch=only(classify(es,1,[1.,0.];threshold=4.))
    @test only(ch.result.k2_values) ≈ 3. atol=1e-14
    es2=[fixture(2,l,[2.],[2.],[1.,4.],[2.,2.],reshape([1.,0.],2,1)) for l in 1:3]
    ch2=only(classify(es2,2,[1.,0.];threshold=4.))
    @test only(ch2.result.k2_values) ≈ 3. atol=1e-14
end

@testset "expanded same-L target phase and mu ambiguity" begin
    # Expanded target is independently rephased: I would be dimensionally and
    # physically wrong, whereas T'S is the correct rotation-generator overlap.
    B=[-1. 0.;0. 1.;0. 0.]
    M=sqrt(2)*2.3B + [0. 0.7;0. 0.;0.4 0.]
    e=fixture(1,1,[1.,2.],[2.,2.],[1.,2.,4.],[2.,2.,2.],M;B)
    mktempdir() do output
        d=mu_diagnostic(output,e,[1.,0.])
        @test d["fitted_mu_identity_component"] ≈ 2.3 atol=1e-14
        @test d["lowering_shift_error"] < 1e-14
    end
end
println("PASS numerical guard/weight/phase selftests; actual low-N operator gate still required")
