using Test, LinearAlgebra
include("parent.jl")
using .SO5ParentFock
const D=SO5ParentFock.D

@testset "deterministic parent recursion N4" begin
    reference=[11.258669497628308,14.325675977214143,
               15.624067052678782,19.804987472478768]
    result=build_parent_target(4)
    @test result.complete
    @test result.singlet_rank==6
    @test result.target_rank==4
    @test all(z->z.character_verified,result.layers)
    @test maximum(z.multiplet_covariance_spot_error for z in result.layers)<2e-10
    @test [z.accepted for z in result.layers]==[2,9,16,6]
    @test sum(z.candidates for z in result.layers)==101
    checked=D.validate_target(result.basis,4;reference)
    @test maximum(values(checked.checks))<2e-10
    path,pathmeta=D.build_target(4)
    @test pathmeta.attempts==170
    overlap=[D.dot_sparse(a,b) for a in path,b in result.basis]
    @test norm(overlap'*overlap-I)<2e-10
end

@testset "bounded N6 intermediate layers" begin
    result=build_parent_target(6;max_seconds=Inf,max_live_entries=1_400_000,
                               max_candidate_entries=200_000,
                               max_candidates_per_layer=5_000)
    @test !result.complete
    @test occursin("live Fock-entry budget at layer 4",result.reason)
    @test [z.accepted for z in result.layers[1:3]]==[3,25,115]
    @test all(z->z.character_verified,result.layers[1:3])
    @test maximum(z.multiplet_covariance_spot_error for z in result.layers[1:3])<2e-10
    @test !result.layers[4].character_verified
    @test result.layers[3].ranks_by_L==D.character_singlet_multiplicities(6,6)
    reachable=SO5ParentFock.reachable_angular_momenta(6,2,[1,3,5])
    expected_fourth=Dict(k=>v for (k,v) in D.character_singlet_multiplicities(6,8)
                         if k in reachable[4])
    @test sum(values(expected_fourth))==354
    @test result.layers[4].accepted<sum(values(expected_fourth))
end
