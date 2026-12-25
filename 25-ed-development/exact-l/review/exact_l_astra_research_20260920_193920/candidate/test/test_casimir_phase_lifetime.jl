using Test,LinearAlgebra,Random,FuzzySphereCore,SO5DQCP

@testset "Phase-local complete Casimir executor" begin
    sector=SO5DQCP.build_sector(2;two_L=0)
    rng=MersenneTwister(20260920)
    X=randn(rng,ComplexF64,length(sector),3)
    reference=FuzzySphereCore.MemoryGovernance.with_workspace_arena() do
        FuzzySphereCore.apply(SO5DQCP.so5_casimir(sector),X)
    end
    fallback_before=FuzzySphereCore.MemoryGovernance.workspace_cache_size()
    observed=SO5DQCP.with_so5_casimir_workspace(sector) do executor
        ws=executor.ws
        first=FuzzySphereCore.apply(executor,X)
        second=FuzzySphereCore.apply(executor,X)
        @test executor.ws===ws
        @test first≈reference atol=1e-12 rtol=1e-12
        @test second≈first atol=1e-12 rtol=1e-12
        first
    end
    @test observed≈reference atol=1e-12 rtol=1e-12
    @test FuzzySphereCore.MemoryGovernance.workspace_cache_size()==fallback_before
    @test_throws ErrorException SO5DQCP.with_so5_casimir_workspace(sector) do executor
        executor*view(X,:,1)
        error("intentional verification failure")
    end
    @test FuzzySphereCore.MemoryGovernance.workspace_cache_size()==fallback_before
end
