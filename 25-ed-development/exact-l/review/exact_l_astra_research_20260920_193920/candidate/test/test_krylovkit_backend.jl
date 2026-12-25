using Test, LinearAlgebra, Random, FuzzySphereCore

@testset "KrylovKit rotated exact degeneracy" begin
    rng=MersenneTwister(19092026)
    n=48
    U=Matrix(qr(randn(rng,n,n)).Q)
    energies=vcat(fill(-3.0,3),collect(0.0:n-4))
    H=Hermitian(U*Diagonal(energies)*U')
    # Deliberately wrong warm start: random block must recover all three lows.
    seed=U[:,end-2:end]
    state=lowest_states(H;nev=4,method=:iterative,backend=:krylovkit,
        blocksize=6,maxspace=36,maxiter=100,tol=1e-9,atol=1e-9,seed,rng)
    reference=lowest_states(H;nev=4,method=:dense,tol=1e-9,atol=1e-9)
    @test state.info.method==:krylovkit_block_lanczos
    @test state.info.library_converged>=4
    @test state.E≈reference.E atol=1e-8 rtol=0
    @test norm(state.V'*state.V-I)<1e-8
    @test minimum(svdvals(U[:,1:3]'*state.V[:,1:3]))>1-1e-8
    @test maximum(state.residuals)<=1e-9
    @test maximum(state.info.absolute_residuals)<=1e-9
    @test state.info.actual_blocksize>=state.info.random_blocksize
    @test !state.info.complete
end
