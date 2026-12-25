using Test, LinearAlgebra, Random
import SO5DQCP
import FuzzySphereCore

@testset "Complex H action reuses task-owned real planes" begin
    rng=MersenneTwister(20260920)
    sector=SO5DQCP.build_sector(4)
    A=SO5DQCP.hamiltonian(sector,-0.8904)
    x=randn(rng,ComplexF64,size(A,1))
    expected=A*real.(x)+im*(A*imag.(x))
    y=similar(x)
    FuzzySphereCore.MemoryGovernance.with_workspace_arena() do arena
        mul!(y,A,x)
        @test y ≈ expected atol=2e-11 rtol=2e-11
        buffers=arena.entries[A]
        @test length(buffers)==2
        mul!(y,A,x)
        @test arena.entries[A] === buffers
        @test y ≈ expected atol=2e-11 rtol=2e-11
        overlapping=copy(x)
        mul!(overlapping,A,overlapping)
        @test overlapping ≈ expected atol=2e-11 rtol=2e-11
    end
end
