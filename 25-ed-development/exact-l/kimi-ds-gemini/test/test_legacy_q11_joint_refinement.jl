module LegacyQ11JointRefinementTests

using Test
using LinearAlgebra

include(joinpath(@__DIR__, "..", "experiments", "legacy_q11_joint_refinement.jl"))
const Q11REFINE = LegacyQ11JointRefinement

function q11_unit(index::Int, dimension::Int)
    vector = zeros(Float64, dimension)
    vector[index] = 1.0
    vector
end

function q11_levels(vectors, h, l2, c2; ells)
    [begin
        energy = real(dot(vector, h * vector))
        (; index=i, energy=Float64(energy), state=Float64.(vector), ell=Int(ells[i]))
    end for (i, vector) in enumerate(vectors)]
end

function q11_refine(levels, h, l2, c2; kwargs...)
    Q11REFINE.refine_sector(levels, v -> h * v, v -> l2 * v, v -> c2 * v; kwargs...)
end

@testset "q11 joint-degenerate polar/Ritz refinement" begin
    h = Matrix(Diagonal([0.0, 5e-9, 1.0, 2.0, 3.0]))
    l2 = Matrix(Diagonal([0.0, 0.0, 2.0, 2.0, 6.0]))
    c2 = Matrix(Diagonal([1.0, 1.0, 2.0, 2.0, 3.0]))
    e1 = q11_unit(1, 5)
    e2 = q11_unit(2, 5)
    vectors = [e1, normalize(e1 + 0.2 * e2), q11_unit(3, 5),
        q11_unit(4, 5), q11_unit(5, 5)]
    levels = q11_levels(vectors, h, l2, c2; ells=[0, 0, 1, 1, 2])

    result = q11_refine(levels, h, l2, c2;
        target_states=3, minimum_guard_states=2,
        energy_cluster_tol=1e-8, l2_label_tol=1e-8, c2_label_tol=1e-8,
        h_residual_tol=1e-7, l2_residual_tol=5e-7,
        c2_residual_tol=5e-7, gram_tol=1e-8, vector_norm_tol=1e-8)

    @test length(result.target_levels) == 3
    @test length(result.guard_levels) == 2
    @test result.window.boundary_verified
    @test result.window.boundary_cluster_size == 1
    @test result.window.guards_after_boundary_cluster == 2
    @test result.pre_full_gram_max_abs_deviation > 1e-3
    @test result.post_full_gram_max_abs_deviation <= 1e-8
    @test result.post_full_gram_frobenius_defect <= 1e-8
    @test any(cluster -> cluster.status == "polar_orthogonalized_and_ritz",
        result.evidence.clusters)
    @test result.evidence.pre.full_gram_max_abs_deviation == result.pre_full_gram_max_abs_deviation
    @test result.evidence.post.full_gram_frobenius_defect == result.post_full_gram_frobenius_defect
    @test result.evidence.refinement_version == Q11REFINE.REFINEMENT_VERSION
    @test all(level -> level.h_residual <= 1e-7 && level.l2_residual <= 5e-7 &&
        level.c2_residual <= 5e-7, result.levels)
end

@testset "guard-tail span can be refined without claiming unseen completeness" begin
    h = Matrix(Diagonal([0.0, 1.0, 2.0, 3.0, 3.0]))
    l2 = Matrix(Diagonal([0.0, 2.0, 6.0, 2.0, 2.0]))
    c2 = Matrix(Diagonal([1.0, 2.0, 3.0, 2.0, 2.0]))
    e4 = q11_unit(4, 5)
    e5 = q11_unit(5, 5)
    vectors = [q11_unit(1, 5), q11_unit(2, 5), q11_unit(3, 5),
        e4, normalize(e4 + 0.2 * e5)]
    levels = q11_levels(vectors, h, l2, c2; ells=[0, 1, 2, 1, 1])
    result = q11_refine(levels, h, l2, c2;
        target_states=3, minimum_guard_states=2, energy_cluster_tol=1e-8)

    @test result.post_full_gram_max_abs_deviation <= 1e-8
    @test result.window.boundary_verified
    @test result.window.oversample_tail_completeness == "not_assessed_beyond_requested_states"
    @test any(cluster -> cluster.status ==
        "polar_orthogonalized_tail_span_completeness_not_assessed", result.evidence.clusters)
end

@testset "energy clusters do not chain beyond their anchor tolerance" begin
    tolerance = 1e-8
    clusters = Q11REFINE._energy_clusters([0.0, 0.9tolerance, 1.8tolerance], tolerance)
    @test clusters == [[1, 2], [3]]
end

@testset "rank loss and unlike-label overlap fail closed" begin
    h = Matrix(Diagonal([0.0, 0.0, 1.0, 2.0, 3.0]))
    l2 = Matrix(Diagonal([0.0, 0.0, 2.0, 2.0, 6.0]))
    c2 = Matrix(Diagonal([1.0, 1.0, 2.0, 2.0, 3.0]))
    e1 = q11_unit(1, 5)
    duplicate_levels = q11_levels([e1, e1, q11_unit(3, 5),
        q11_unit(4, 5), q11_unit(5, 5)], h, l2, c2; ells=[0, 0, 1, 1, 2])
    @test_throws ErrorException q11_refine(duplicate_levels, h, l2, c2;
        target_states=3, minimum_guard_states=2)

    theta = 1e-7
    almost_ell0 = normalize(q11_unit(1, 5) + theta * q11_unit(2, 5))
    unlike_label_levels = q11_levels([almost_ell0, q11_unit(2, 5),
        q11_unit(3, 5), q11_unit(4, 5), q11_unit(5, 5)], h,
        Matrix(Diagonal([0.0, 2.0, 2.0, 2.0, 6.0])),
        Matrix(Diagonal([1.0, 2.0, 2.0, 2.0, 3.0]));
        ells=[0, 1, 1, 1, 2])
    unlike_l2 = Matrix(Diagonal([0.0, 2.0, 2.0, 2.0, 6.0]))
    unlike_c2 = Matrix(Diagonal([1.0, 2.0, 2.0, 2.0, 3.0]))
    @test_throws ErrorException q11_refine(unlike_label_levels, h, unlike_l2, unlike_c2;
        target_states=3, minimum_guard_states=2)
end

@testset "polar-Ritz cannot promote near-duplicate low states into a high-energy state" begin
    h = Matrix(Diagonal([0.0, 1.0, 2.0, 3.0, 4.0]))
    l2 = Matrix(Diagonal(fill(0.0, 5)))
    c2 = Matrix(Diagonal(fill(1.0, 5)))
    epsilon = 9e-8
    low0 = q11_unit(1, 5)
    almost_duplicate = normalize(low0 + epsilon * q11_unit(2, 5))
    vectors = [low0, almost_duplicate, q11_unit(3, 5),
        q11_unit(4, 5), q11_unit(5, 5)]
    levels = q11_levels(vectors, h, l2, c2; ells=zeros(Int, 5))
    @test_throws ErrorException q11_refine(levels, h, l2, c2;
        target_states=2, minimum_guard_states=2, energy_cluster_tol=1e-8,
        h_residual_tol=1e-7, l2_residual_tol=5e-7,
        c2_residual_tol=5e-7, gram_tol=1e-8)
end

@testset "target boundary needs a real gap and closed guard count" begin
    h_crossing = Matrix(Diagonal([0.0, 0.0, 1.0, 1.0 + 5e-9, 2.0]))
    l2 = Matrix(Diagonal([0.0, 0.0, 2.0, 2.0, 6.0]))
    c2 = Matrix(Diagonal([1.0, 1.0, 2.0, 2.0, 3.0]))
    vectors = [q11_unit(i, 5) for i in 1:5]
    levels = q11_levels(vectors, h_crossing, l2, c2; ells=[0, 0, 1, 1, 2])
    @test_throws Q11REFINE.WindowIncomplete q11_refine(levels, h_crossing, l2, c2;
        target_states=3, minimum_guard_states=2, energy_cluster_tol=1e-8)
    @test_throws Q11REFINE.WindowIncomplete q11_refine(levels[1:4], h_crossing, l2, c2;
        target_states=3, minimum_guard_states=2, energy_cluster_tol=1e-8)
end

@testset "minimum forty expands through the complete boundary multiplet" begin
    energies = collect(0.0:47.0)
    energies[41] = energies[40]
    h = Matrix(Diagonal(energies))
    l2 = zeros(48, 48)
    c2 = Matrix{Float64}(I, 48, 48)
    levels = q11_levels([q11_unit(i, 48) for i in 1:48], h, l2, c2;
        ells=zeros(Int, 48))
    result = q11_refine(levels, h, l2, c2; target_states=40, minimum_guard_states=2)
    @test length(result.target_levels) == 41
    @test length(result.guard_levels) == 7
    @test result.window.minimum_states == 40
    @test result.window.published_states == 41
    @test result.window.boundary_cluster_start == 40
    @test result.window.boundary_cluster_end == 41
    @test result.window.boundary_gap_after_published == 2.0
    @test result.post_full_gram_max_abs_deviation <= 1e-8
    @test [level.energy for level in result.levels] ≈ energies
    @test_throws Q11REFINE.WindowIncomplete Q11REFINE._window_evidence(fill(0.0, 48), 40, 2, 1e-8)
    chained = Q11REFINE._window_evidence([0.0, 0.9e-8, 1.8e-8, 1.0, 2.0], 1, 2, 1e-8)
    @test chained.published_states == 3
end

end # module LegacyQ11JointRefinementTests
