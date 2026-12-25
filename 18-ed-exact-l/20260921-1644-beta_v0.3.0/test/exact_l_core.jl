using FuzzySphereCore, FuzzySphereCore.AngularMomentum, LinearAlgebra, Random, Test

@testset "Shared angular algebra and projected physical actions" begin
    # Complete coupling of two spin-one particles: all nine product states.
    labels=[(J,M) for J in 0:2:4 for M in -J:2:J]
    products=[(m1,m2) for m1 in -2:2:2 for m2 in -2:2:2]
    Q=[cg(2,m1,2,m2,J,M) for (m1,m2) in products,(J,M) in labels]
    @test Q'*Q ≈ I atol=2e-14
    @test cg(1,1,1,-1,0,0) ≈ inv(sqrt(2))
    @test cg(1,-1,1,1,0,0) ≈ -inv(sqrt(2))
    @test sixj(1,1,0,1,1,0) ≈ -0.5
    rng=MersenneTwister(48)
    U=Matrix(qr(randn(rng,ComplexF64,7,3)).Q)
    V=Matrix(qr(randn(rng,ComplexF64,9,4)).Q)
    O=randn(rng,ComplexF64,9,7)
    A=IsometryAction(O,U,V)
    x=randn(rng,ComplexF64,3)
    @test A*x ≈ V'*O*U*x atol=2e-14
    @test apply(A,Matrix{ComplexF64}(I,3,3)) ≈ V'*O*U atol=2e-14
    @test apply(A',Matrix{ComplexF64}(I,4,4)) ≈ U'*O'*V atol=2e-14
    B=action_workspace(A)
    @test B.source_work !== A.source_work && B.target_work !== A.target_work
    # Hermitian restriction preserves the actual scalar Hamiltonian spectrum.
    H=Hermitian(randn(rng,ComplexF64,7,7))
    projected=IsometryAction(H,U)
    s=lowest_states(projected;nev=3,tol=1e-12,method=:dense)
    @test s.E ≈ eigvals(Hermitian(U'*H*U)) atol=2e-13
end
