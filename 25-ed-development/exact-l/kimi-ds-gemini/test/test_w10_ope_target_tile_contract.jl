# W10 contract coverage for target-row-tiled transition/OPE contractions.
# A custom action opts in only by implementing both
# `_matrix_elements_has_row_tiles(::T)` and
# `_matrix_elements_tile_block(::T, rows)`; the latter must return selected
# output rows directly. The ReviewAction fixture in independent_core.jl is the
# explicit example. Vector-only matrix-free actions stay fail-closed.
# This file is intentionally authored but not executed locally; run it only
# through the cluster-example Slurm validation suite.
using FuzzySphereCore, O5Vector, LinearAlgebra, Random, SparseArrays, Test

@testset "W10 target-tiled matrix elements" begin
    rng = MersenneTwister(20260920)
    nt, ns = 9, 13
    nr_t, nr_s = 5, 7
    source_real = randn(rng, Float64, ns, nr_s)
    target_real = randn(rng, Float64, nt, nr_t)
    source_complex = randn(rng, ComplexF64, ns, nr_s)
    target_complex = randn(rng, ComplexF64, nt, nr_t)

    for T in (Float64, ComplexF64)
        O = randn(rng, T, nt, ns)
        Vs = T === Float64 ? source_real : source_complex
        Vt = T === Float64 ? target_real : target_complex
        source = (;V=Vs)
        target = (;V=Vt)
        reference = Vt' * (O * Vs)

        dense_tiled = FuzzySphereCore.matrix_elements(O, source, target;
            target_tile_rows=3, rhs_block=2, tile_budget_bytes=4 * 1024^2)
        sparse_tiled = FuzzySphereCore.matrix_elements(sparse(O), source, target;
            target_tile_rows=2, rhs_block=3, tile_budget_bytes=4 * 1024^2)
        sparse_adjoint = FuzzySphereCore.matrix_elements(adjoint(sparse(O)), target, source;
            target_tile_rows=2, rhs_block=3, tile_budget_bytes=4 * 1024^2)
        @test dense_tiled ≈ reference atol=2e-12 rtol=2e-12
        @test sparse_tiled ≈ reference atol=2e-12 rtol=2e-12
        @test sparse_adjoint ≈ adjoint(reference) atol=2e-12 rtol=2e-12

        reverse = FuzzySphereCore.matrix_elements(adjoint(O), target, source;
            target_tile_rows=4, rhs_block=2, tile_budget_bytes=4 * 1024^2)
        @test reverse ≈ adjoint(reference) atol=2e-12 rtol=2e-12
    end

    # A real operator acting on complex states must retain both components and
    # their relative phase through target and RHS tiling.
    Oreal = randn(rng, Float64, nt, ns)
    real_complex_reference = target_complex' * (Oreal * source_complex)
    real_complex_tiled = FuzzySphereCore.matrix_elements(sparse(Oreal),
        (;V=source_complex), (;V=target_complex);
        target_tile_rows=2, rhs_block=2, tile_budget_bytes=4 * 1024^2)
    @test real_complex_tiled ≈ real_complex_reference atol=2e-12 rtol=2e-12

    # Exercise the row-oriented sparse owner and a tiled affine sum.
    A = sparse(randn(rng, Float64, nt, ns))
    B = sparse(randn(rng, Float64, nt, ns))
    row_action = FuzzySphereCore.RowSparseAction(A; workers=2, parallel=false)
    row_result = FuzzySphereCore.matrix_elements(row_action,
        (;V=source_complex), (;V=target_complex);
        target_tile_rows=2, rhs_block=2, tile_budget_bytes=4 * 1024^2)
    @test row_result ≈ target_complex' * (FuzzySphereCore.apply(row_action, source_complex)) atol=2e-12 rtol=2e-12

    family = FuzzySphereCore.AffineFamily((A, B), _ -> (0.375, -0.625))
    affine = FuzzySphereCore.at(family, nothing)
    affine_result = FuzzySphereCore.matrix_elements(affine,
        (;V=source_complex), (;V=target_complex);
        target_tile_rows=2, rhs_block=2, tile_budget_bytes=4 * 1024^2)
    affine_reference = target_complex' * FuzzySphereCore.apply(affine, source_complex)
    @test affine_result ≈ affine_reference atol=2e-12 rtol=2e-12

    # Unsupported matrix-free actions must fail closed instead of constructing
    # a hidden full-target output.
    H = sparse(Matrix{Float64}(I, nt, nt))
    C = sparse(Matrix{Float64}(I, nt, nt))
    penalty = FuzzySphereCore.PenaltyAction(H, C)
    @test_throws ArgumentError FuzzySphereCore.matrix_elements(penalty,
        (;V=Matrix{Float64}(I, nt, 2)), (;V=Matrix{Float64}(I, nt, 2));
        target_tile_rows=2, rhs_block=1, tile_budget_bytes=4 * 1024^2)

    # The selected-row planner rejects a tile budget too small for one row
    # and one RHS instead of silently allocating a larger action result.
    @test_throws ArgumentError FuzzySphereCore.matrix_elements(Oreal,
        (;V=source_real), (;V=target_real);
        target_tile_rows=2, rhs_block=2, tile_budget_bytes=1)
end

@testset "W10 Exact-L transition tile oracle" begin
    rng = MersenneTwister(20260921)
    N = 4
    ctx = O5Vector.ExactLContext(N)
    source = O5Vector.build_exact_l_space(N; L=0, M=0, q1=0, q2=0,
        parity=0, context=ctx)
    target = O5Vector.build_exact_l_space(N; L=0, M=0, q1=1, q2=0,
        parity=1, context=ctx)
    A = O5Vector.transition(source, target; channel=:vector, component=1, l=0)

    # The reduced state counts and sector dimensions are intentionally
    # independent, and seven source RHS columns are split into batches of two.
    for T in (Float64, ComplexF64)
        Ws = randn(rng, T, length(source), 7)
        Wt = randn(rng, T, length(target), 5)
        reference = Wt' * (A * Ws)
        tiled = O5Vector.transition_reduced(source, target, Ws, Wt;
            channel=:vector, component=1, l=0,
            column_block=5, rhs_block=2, target_tile_rows=2,
            tile_budget_bytes=4 * 1024^2, num_th=1, parallel=false)
        @test size(tiled) == (5, 7)
        @test tiled ≈ reference atol=2e-12 rtol=2e-12
    end
end
