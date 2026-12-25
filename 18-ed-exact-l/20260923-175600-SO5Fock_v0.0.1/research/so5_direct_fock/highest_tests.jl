using Test, LinearAlgebra
include("highest.jl")
using .SO5HighestFock
const D=SO5HighestFock.D
const P=SO5HighestFock.P

@testset "highest-weight-only N4 physics" begin
    high=build_highest_target(4)
    allM=P.build_parent_target(4)
    @test high.complete && allM.complete
    @test high.singlet_rank==allM.singlet_rank==6
    @test high.target_rank==allM.target_rank==4
    @test [z.ranks_by_L for z in high.layers]==[z.ranks_by_L for z in allM.layers]
    @test all(z->z.character_verified && z.ladder_verified,high.layers)
    @test maximum(z.ladder_spot_error for z in high.layers)<2e-8
    @test high.layers[end].live_highest_entries<allM.layers[end].live_fock_entries
    overlap=[D.dot_sparse(a,b) for a in high.basis,b in allM.basis]
    @test norm(overlap'*overlap-I)<2e-10
    reference=[11.258669497628308,14.325675977214143,
               15.624067052678782,19.804987472478768]
    checked=D.validate_target(high.basis,4;reference)
    @test maximum(values(checked.checks))<2e-10

    pair=D.pair_multiplet(4,3)
    n=D.norm_sparse(pair[3])
    highest=Dict(s=>x/n for (s,x) in pair[3])
    stage,_=materialize_multiplet(highest,4,3,Inf,typemax(Int),100_000)
    for M in -3:3
        direct=Dict(s=>x/n for (s,x) in pair[M])
        delta=copy(stage[M]);D.add_scaled!(delta,direct,-1.0;trim=false)
        @test D.norm_sparse(delta)<2e-12
    end
end
