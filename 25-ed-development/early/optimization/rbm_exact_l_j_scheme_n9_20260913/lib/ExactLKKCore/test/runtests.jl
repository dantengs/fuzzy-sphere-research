using ExactLKKCore
using LinearAlgebra
using SparseArrays
using Test

struct MockAdapter <: AbstractExactLAdapter end
struct MockKey
    label::Symbol
end

ExactLKKCore.supports(::MockAdapter, ::HamiltonianFeature, ::BlockSpec) = true
ExactLKKCore.basis_fingerprint(::MockAdapter, basis) =
    "mock-basis-$(length(basis))"
function ExactLKKCore.build_block(adapter::MockAdapter, spec::BlockSpec; kwargs...)
    basis = [:a, :b, :c]
    return checked_block(adapter, spec, basis, Diagonal([0.0, 1.0, 2.0]))
end

@testset "adapter protocol and checked containers" begin
    adapter = MockAdapter()
    spec = BlockSpec(MockKey(:even); two_L=0, parameters=(coupling=1.0,))
    @test supports(adapter, spec)
    @test supports(adapter, HamiltonianFeature, spec)
    block = build_block(adapter, spec)
    @test hamiltonian(block) == Diagonal([0.0, 1.0, 2.0])
    @test block.fingerprint == "mock-basis-3"
    @test check_block(block) === block

    unsupported = TransitionSpec(
        spec, spec; feature=TensorTransition(:probe, 2, 0))
    @test !supports(adapter, unsupported)
    @test !supports(adapter, TensorTransition, unsupported)
    @test_throws UnsupportedFeatureError build_transition(adapter, unsupported)

    good = ExactLTransition(unsupported, block.basis, block.basis,
        sparse([1.0 0 0; 0 2 0; 0 0 3.0]),
        block.fingerprint, block.fingerprint, NamedTuple())
    @test check_transition(good) === good
    bad_shape = ExactLTransition(unsupported, block.basis, block.basis,
        zeros(2, 3), block.fingerprint, block.fingerprint, NamedTuple())
    @test_throws DimensionMismatch check_transition(bad_shape)
    bad_value = ExactLBlock(spec, block.basis,
        Diagonal([0.0, NaN, 2.0]), block.fingerprint, NamedTuple())
    @test_throws ArgumentError check_block(bad_value)
    nonhermitian = ExactLBlock(spec, [:a, :b], [0.0 1.0; 0.0 0.0],
                              "mock", NamedTuple())
    @test_throws ArgumentError check_block(nonhermitian)
end

@testset "complete dense certified solver" begin
    matrix = [2.0 -1.0 0.0; -1.0 2.0 -1.0; 0.0 -1.0 2.0]
    solved = solve_lowest(matrix;
        config=ExactLSolverConfig(requested_states=1, residual_tol=1e-12))
    @test solved.solved_values ≈ eigen(Symmetric(matrix)).values atol=1e-13
    @test solved.report.multiplicity_certified
    @test solved.report.multiplicity_certificate == "complete_dense_spectrum"

    triple_zero = solve_lowest(Diagonal(vcat(zeros(3), collect(1.0:97.0)));
        config=ExactLSolverConfig(requested_states=2, residual_tol=1e-8))
    @test triple_zero.report.published_states == 3
    @test triple_zero.values ≈ zeros(3) atol=1e-14 rtol=0
    @test_throws ErrorException solve_lowest(Diagonal(collect(1.0:513.0));
        config=ExactLSolverConfig(requested_states=2, dense_limit=512))
    @test_throws ErrorException solve_lowest([0.0 1.0; 0.0 1.0];
        config=ExactLSolverConfig(requested_states=1))
    @test_throws ErrorException solve_lowest(Diagonal([0.0, Inf, 2.0]);
        config=ExactLSolverConfig(requested_states=1))
end

@testset "target-by-source small-mode algebra" begin
    source_energies = [1.0, 2.0, 3.0]
    target_energies = [0.0, 1.5]
    transition = [0.0 1.0 0.0; 9.0 0.0 2.0]
    mask = energy_lowering_mask(target_energies, source_energies)
    @test size(mask) == (2, 3)
    @test !mask[2, 1]
    lowering = lowering_matrix(transition, target_energies, source_energies)
    @test lowering == [0.0 1.0 0.0; 0.0 0.0 2.0]
    @test_throws UndefKeywordError k2_operator(lowering)
    k2 = k2_operator(lowering; component_factor=3.0)
    @test Matrix(k2) ≈ Diagonal([0.0, 3.0, 12.0])
    rank_report = singular_rank(lowering)
    @test rank_report.rank == 2
    @test rank_report.singular_values ≈ [2.0, 1.0]

    result = analyze_small_k(
        transition, target_energies, source_energies;
        component_factor=3.0, threshold=0.1, requested_states=1,
        requested_ceiling=-0.5)
    @test result.projection_dimension == 1
    @test result.small_k_projector == result.threshold_projector
    @test result.primary_projector == result.small_k_projector
    @test result.projected_energies ≈ [1.0]
    @test result.projected_energy_variances ≈ [0.0] atol=1e-14
    @test result.k2_gap ≈ 3.0
    @test result.window_covered
    @test result.publication_accepted

    uncovered = analyze_small_k(
        transition, target_energies, source_energies;
        component_factor=3.0, threshold=0.1, requested_states=1)
    @test !uncovered.window_covered
    @test !uncovered.publication_accepted
    @test_throws DimensionMismatch lowering_matrix(
        zeros(3, 2), target_energies, source_energies)
end

@testset "phase fixing and scaled real constraints" begin
    row, imaginary_fraction = phase_fixed_real_row(
        exp(im * 0.37) .* ComplexF64[1, -2, 3])
    @test row ≈ [1.0, -2.0, 3.0] atol=1e-14
    @test imaginary_fraction <= 1e-14

    constraints = [1.0e-9 0.0; 0.0 2.0; 1.0e-9 2.0]
    target = [2.0e-9, -6.0, -6.0 + 2.0e-9]
    fit = scaled_real_constraint_solve(constraints, target)
    @test fit.coefficients ≈ [2.0, -3.0] atol=1e-6
    @test fit.diagnostics.full_rank
    @test fit.diagnostics.accepted
    @test fit.diagnostics.residual_norm <= 1e-12
end


@testset "core source dependency boundary" begin
    source_root = normpath(joinpath(@__DIR__, "..", "src"))
    forbidden_tokens = [
        "Fuzzifi" * "ED",
        string(Char(0x4f), Char(0x35)),
        string(Char(0x30), Char(0x30), Char(0x70)),
        "NFLA" * "VOURS",
        "JSch" * "eme",
        string(Char(0x72), Char(0x6d), Char(0x65)),
    ]
    for path in filter(path -> endswith(path, ".jl"), readdir(source_root; join=true))
        source = read(path, String)
        @test all(token -> !occursin(token, source), forbidden_tokens)
    end
end
