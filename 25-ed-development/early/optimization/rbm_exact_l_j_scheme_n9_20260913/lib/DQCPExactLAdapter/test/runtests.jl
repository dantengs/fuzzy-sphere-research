const CHECKPOINT_ROOT = normpath(joinpath(@__DIR__, "..", "..", ".."))
pushfirst!(LOAD_PATH, joinpath(CHECKPOINT_ROOT, "lib", "DQCPExactLAdapter"))
pushfirst!(LOAD_PATH, joinpath(CHECKPOINT_ROOT, "lib", "ExactLKKCore"))

using DQCPExactLAdapter
using ExactLKKCore
using LinearAlgebra
using Test

@testset "four-flavour adapter keys and fail-closed capabilities" begin
    adapter = DQCPAdapter()
    parameters = DQCPHamiltonianParameters()
    spec = BlockSpec(DQCPBlockKey(4, 0, 0), 0, parameters)
    @test supports(adapter, spec)
    @test supports(adapter, HamiltonianFeature, spec)
    @test !supports(adapter, BlockSpec(DQCPBlockKey(6, 0, 0), 0, parameters))
    @test !supports(adapter, BlockSpec(DQCPBlockKey(8, 0, 0), 0, parameters))
    @test !supports(adapter, BlockSpec(DQCPBlockKey(9, 0, 0), 0, parameters))
    @test !supports(adapter, BlockSpec(DQCPBlockKey(4, 1, 0), 0, parameters))
    @test !supports(adapter, BlockSpec(DQCPBlockKey(4, 0, 1), 0, parameters))
    @test !supports(adapter, BlockSpec(DQCPBlockKey(4, 0, 0), 2, parameters))
    @test !supports(adapter, BlockSpec(DQCPBlockKey(4, 0, 0), 0, :invalid))
    @test_throws MethodError DQCPBlockKey(4, "00p")
    @test_throws UnsupportedFeatureError build_block(
        adapter, BlockSpec(DQCPBlockKey(6, 0, 0), 0, parameters))

    for feature in (
        TensorTransition(:rank_one, 2, 0),
        CoordinateLift(:mscheme),
        KDagKFeature(:direct),
        OPEFeature(:three_point),
    )
        transition = TransitionSpec(spec, spec; feature=feature)
        @test !supports(adapter, transition)
        @test_throws UnsupportedFeatureError build_transition(adapter, transition)
    end

    noncore = noncore_capabilities(adapter)
    @test noncore.n6_dense.dimension == 556
    @test !noncore.n6_dense.protocol_supported
    @test noncore.n8_matrix_free.available
    @test !noncore.n8_matrix_free.protocol_supported
    @test noncore.n9_matrix_free.available
    @test !noncore.n9_matrix_free.protocol_supported
end

@testset "checked N=4 block and complete-dense solve equivalence" begin
    parameters = DQCPHamiltonianParameters(V0=-0.915)
    block = build_dqcp_block(4; parameters=parameters)
    @test check_block(block) === block
    @test size(block.operator) == (26, 26)
    @test length(block.basis) == 26
    @test startswith(block.fingerprint, "dqcp-four-tower-fnv1a64:")
    @test block.basis.particle_number == 8
    @test block.basis.q1 == 0
    @test block.basis.q2 == 0
    @test block.basis.two_L == 0
    @test block.basis.coupling_tree == "(1,3)|(2,4)"

    hden = block.metadata.components.Hden
    hpair = block.metadata.components.Hpair
    reference = hden .+ parameters.V0 .* hpair
    @test block.operator == reference
    @test hamiltonian(block) === block.operator
    @test norm(block.operator - block.operator') / norm(block.operator) <= 2e-12
    @test block.metadata.flavour_count == 4
    @test block.metadata.particle_number == 8
    @test block.metadata.hamiltonian == "Hden + V0*Hpair"

    solved = solve_lowest(block.operator; config=ExactLSolverConfig(
        requested_states=4, residual_tol=1e-12))
    direct = eigen(Symmetric(reference))
    @test solved.solved_values ≈ direct.values atol=2e-12 rtol=0
    @test maximum(solved.residuals) <= 1e-12
    @test solved.report.multiplicity_certified
    @test solved.report.multiplicity_certificate == "complete_dense_spectrum"
end
