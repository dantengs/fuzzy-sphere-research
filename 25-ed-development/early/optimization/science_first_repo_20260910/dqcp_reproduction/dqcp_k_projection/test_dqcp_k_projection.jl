using Test

include(joinpath(@__DIR__, "dqcp_k_projection.jl"))

struct KetOnlyOperator
    factor::Float64
end
Base.:*(operator::KetOnlyOperator, ket::AbstractVector) = operator.factor .* ket

@testset "SO(5) DQCP model boundary" begin
    spec = dqcp_model_spec(5, 1.0, -0.86429)
    @test assert_dqcp_model(spec)
    @test spec.model_id == "so5_dqcp_sp4_half_filled"
    @test spec.nf == 4
    @test spec.ne == 10
    @test spec.filling == 2.0
    @test spec.hamiltonian == "GetDenIntTerms + GetPairIntTerms"
    @test size(spec.omega) == (4, 4)
    @test count(value -> !iszero(value), spec.omega) == 2

    wrong = merge(spec, (nf=6, ne=5, filling=1.0))
    @test_throws ErrorException assert_dqcp_model(wrong)
end

@testset "CLI rejects unregistered DQCP tuning" begin
    @test_throws ErrorException parse_cli(["--nm=4"])
    explicit = parse_cli(["--nm=4", "--v0=-0.86429", "--states=8", "--target-states=8"])
    @test explicit.nm == 4
    @test explicit.v0 == -0.86429
    @test !explicit.include_gradient
    @test explicit.max_fit_condition == 1e5
end

@testset "quantum number decoding" begin
    @test spin_from_l2(0.0) == 0
    @test spin_from_l2(2.0) == 1
    @test spin_from_l2(6.0 + 1e-9) == 2
end

@testset "operator contraction and K2 closure physics gates" begin
    bra = ComplexF64[1, -im]
    ket = ComplexF64[2, 3im]
    @test operator_matrix_element(bra, KetOnlyOperator(2.0), ket) == dot(bra, 2 .* ket)

    # The high-energy target is wrong-spin/wrong-C2 and must not extend the
    # scalar source window.  The old implementation used its energy as the
    # closure ceiling and incorrectly retained the scalar at E=3.
    source = [(ell=0, c2=2.0, energy=1.0), (ell=0, c2=2.0, energy=3.0)]
    target = [(ell=1, c2=2.0, energy=2.0), (ell=2, c2=2.0, energy=9.0),
              (ell=1, c2=5.0, energy=11.0)]
    closure = k2_closure_levels(source, target, 2.0)
    @test closure.target_ceiling == 2.0
    @test length(closure.vectors) == 1
    @test closure.scalars == source[1:1]
end

@testset "eigensolver output gates" begin
    @test isnothing(validate_eigenpair_buffer("test", 3, 2, [1.0, 2.0], ones(3, 2)))
    @test_throws ErrorException validate_eigenpair_buffer("test", 3, 2, [1.0], ones(3, 2))
    @test_throws ErrorException validate_eigenpair_buffer("test", 3, 2, [1.0, Inf], ones(3, 2))
    @test_throws ErrorException validate_eigenpair_buffer("test", 3, 2, [1.0, 2.0], fill(NaN, 3, 2))
    limits = assert_selected_state_diagnostics(
        "test", 1e-10, 1e-8, 1e-8, 1e-10; eig_tol=1e-10,
    )
    @test limits.h_residual_limit ≈ 1e-8
    @test limits.symmetry_residual_limit ≈ 1e-7
    @test limits.normalization_limit ≈ 1e-8
    @test_throws ErrorException assert_selected_state_diagnostics("test", 1e-10, 1e-6, 1e-8, 1e-10; eig_tol=1e-10)
    @test_throws ErrorException assert_selected_state_diagnostics("test", 1e-10, 1e-8, 1e-8, 1e-5; eig_tol=1e-10)
end
