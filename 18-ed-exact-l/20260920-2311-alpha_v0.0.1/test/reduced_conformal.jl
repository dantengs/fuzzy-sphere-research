using Test, LinearAlgebra, Random
using FuzzySphereCore

@testset "Affine reduced basis and complex rectangular contraction" begin
    rng = MersenneTwister(182)
    U = Matrix(qr(randn(rng, ComplexF64, 7, 7)).Q)
    H0 = U * Diagonal(collect(0.0:6.0)) * U'
    B = zeros(ComplexF64, 7, 7)
    B[1, 2] = 0.3im; B[2, 1] = -0.3im
    B[2, 3] = B[3, 2] = 0.2
    H1 = U * B * U'
    family = AffineFamily((H0, H1), t -> (1.0, t))
    training = [lowest_states(at(family, t); nev=2, method=:dense) for t in (-1.0, 1.0)]
    rb = reduced_basis(family, training)
    @test rb.Q' * rb.Q ≈ I
    for t in (-0.63, 0.17, 0.81)
        exact = lowest_states(at(family, t); nev=2, method=:dense)
        reduced = reduced_states(rb, t; nev=2)
        @test reduced.E ≈ exact.E atol=2e-12
        @test maximum(reduced.info.absolute_residuals) < 1e-12
        @test minimum(svdvals(exact.V' * reduced.V)) > 1 - 1e-12
    end
    rbsmall = reduced_basis(family, training[1].V)
    s = reduced_states(rbsmall, 0.41; nev=2)
    @test s.info.absolute_residuals ≈
        [norm((H0 + 0.41H1) * s.V[:, j] - s.E[j] * s.V[:, j]) for j in 1:2] atol=1e-14
    targetQ = Matrix(qr(randn(rng, ComplexF64, 5, 3)).Q)[:, 1:3]
    target = reduced_basis(AffineFamily((Matrix{ComplexF64}(I, 5, 5),), t -> (1.0,)), targetQ)
    O = randn(rng, ComplexF64, 5, 7)
    @test reduce_operator(O, target, rb) ≈ target.Q' * O * rb.Q
    source_states = StateSet([0., 1.], rb.Q[:, 1:2], zeros(2))
    target_states = StateSet([0., 1., 2.], target.Q, zeros(3))
    @test matrix_elements(O, source_states, target_states) ≈ target.Q' * O * source_states.V
    greedy = greedy_basis(family, [-1.0, 0.0, 1.0]; nev=2, tol=1e-10, max_steps=3)
    @test last(greedy.residual_history) < 1e-10
    # Individual affine terms need not be Hermitian: coefficients restore H=H†.
    raising = ComplexF64[0 1 0; 0 0 im; 0 0 0]
    paired = AffineFamily((raising, raising', Diagonal([0., 2., 5.])),
                          t -> (exp(im*t), exp(-im*t), 1.0))
    pair_rb = reduced_basis(paired, Matrix{ComplexF64}(I, 3, 3))
    for t in (0.13, 0.71)
        @test reduced_states(pair_rb, t; nev=2).E ≈
            lowest_states(at(paired, t); nev=2, method=:dense).E
        @test maximum(reduced_states(pair_rb, t; nev=2).residuals) < 1e-12
    end
end

@testset "Conformal algebra retains phases and projected energy mixing" begin
    A = ComplexF64[1 im; im 2; 2-im 1+im]
    c = [0.4, -0.7]
    fit = fit_coefficients(A, A*c; weights=[1., 2., 0.5])
    @test fit.coefficients ≈ c
    @test fit.rank == 2
    @test norm(fit.residual) < 1e-12
    phased = Diagonal(exp.(im .* [0.7, 1.2, -0.4]))
    @test fit_coefficients(phased*A, phased*A*c).coefficients ≈ c
    K = lowering_matrix(ComplexF64[1 im 2; 3 4im 5], [0., 2.], [1., 2., 3.])
    @test K == ComplexF64[1 im 2; 0 0 5]
    @test Matrix(k2_operator((K, 2K); weights=(1., 0.25))) ≈ 2K'*K
    @test_throws ArgumentError k2_operator((K,); weights=(-1.,))
    Q = ComplexF64[1 0; 0 1; im 0] * Diagonal([1/sqrt(2), 1.])
    K2 = 3 * (I - Q*Q')
    H = ComplexF64[0 0.4im 0; -0.4im 1 0; 0 0 4]
    result = project_small_k(H, K2; threshold=0.1)
    @test result.states.E ≈ eigvals(Hermitian(Q'*H*Q))
    @test result.states.V' * H * result.states.V ≈ Diagonal(result.states.E) atol=1e-12
    @test result.gap ≈ 3
    @test result.states.info.absolute_residuals ≈
        [norm(H*v - e*v) for (v,e) in zip(eachcol(result.states.V),result.states.E)]
end

@testset "Degenerate subspaces and near-degenerate energy matrices" begin
    Q = ComplexF64[1 0; 0 1; 0 0]
    R = ComplexF64[1 im; im 1] / sqrt(2)
    aligned = align_subspace(Q, Q*R)
    @test aligned.V ≈ Q
    @test aligned.fidelity ≈ 1
    old = StateSet([1., 1.], Q, zeros(2))
    current = StateSet([1., 1. + 1e-5], Q*R, zeros(2))
    tracked = track_subspaces(old, current, [(1:2, 1:2)])
    @test tracked.V ≈ Q
    @test eigvals(Hermitian(tracked.energy_matrix)) ≈ current.E
    @test abs(tracked.energy_matrix[1,2]) > 1e-6
    @test tracked.V * tracked.energy_matrix * tracked.V' ≈
        current.V * Diagonal(current.E) * current.V'
end
