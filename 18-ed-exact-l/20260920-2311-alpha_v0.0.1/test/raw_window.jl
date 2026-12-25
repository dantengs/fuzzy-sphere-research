using Test, LinearAlgebra, TOML
include("../experiments/raw_pipeline.jl")

@testset "Raw windows grow across complete boundary multiplets" begin
    c=Dict("min_states"=>2,"initial_nev"=>3,"guard"=>2,
        "max_states"=>12,"tol"=>1e-9,"atol"=>1e-8)
    H=Diagonal([0.,1.,1.,1.,2.,3.,4.,5.,6.,7.,8.,9.])
    result=raw_window(H,c)
    @test result.window_closed
    @test result.published_indices==collect(1:4)
    @test result.guard_states>=2
    @test result.requested_history==[4,8]
    @test length(result.states.E)==8 # Guard vectors are retained, not discarded.
    gap=raw_window(H,merge(c,Dict("energy_gap"=>4.5)))
    @test gap.published_indices==collect(1:7)
    @test gap.states.E[gap.published_indices]==[0.,1.,1.,1.,2.,3.,4.]
    @test gap.guard_states>=2
    captured=Any[]
    @test_throws ErrorException raw_window(H,merge(c,Dict("max_states"=>4));
        on_solved=x->push!(captured,x))
    @test !last(captured).window_closed
    @test length(last(captured).states.E)==4
    recovered=raw_window(H,c;resume=last(captured))
    @test recovered.requested_history==[4,8]
    @test recovered.states.E==result.states.E
    reused=raw_window(H,c;resume=recovered)
    @test reused.states===recovered.states
    @test reused.requested_history==[4,8]
    small=raw_window(Diagonal([0.,1.,1.]),c)
    @test small.window_closed && small.guard_states==0
    @test length(small.states.E)==3
end
