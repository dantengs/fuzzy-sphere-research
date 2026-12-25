# W10 contracts for the production SO5DQCP ObservableSum/DensityTensorPlan path.
# These tests are authored for the cluster-example validation suite and are not run
# from the local workstation.
using FuzzySphereCore, SO5DQCP, LinearAlgebra, Random, Test

const DO = SO5DQCP

function _w10_dqcp_dense_oracle(A)
    m, n = size(A)
    dense = zeros(ComplexF64, m, n)
    x = zeros(Float64, n)
    y = zeros(ComplexF64, m)
    for column in 1:n
        x[column] = 1.0
        mul!(y, A, x)
        copyto!(view(dense, :, column), y)
        x[column] = 0.0
    end
    return dense
end

function _w10_dqcp_lift_columns(U, V)
    lifted = Matrix{eltype(V)}(undef, size(U, 1), size(V, 2))
    for column in axes(V, 2)
        mul!(view(lifted, :, column), U, view(V, :, column))
    end
    return lifted
end

function _w10_dqcp_nonempty_c_isometry(sector)
    for character in (1, -1)
        U = DO.compact_isometry(sector; C=character,
            X1=nothing, X2=nothing, X=nothing)
        size(U, 2) > 0 && return U
    end
    error("both C characters produced an empty SO5DQCP isometry")
end

@testset "W10 SO5DQCP owner-row OPE matrix elements" begin
    rng = MersenneTwister(20260920)

    # A genuine charged gamma-plus tensor has complex flavour coefficients and
    # unequal source/target sectors. Two and four RHS batches cross different
    # batch boundaries while one- and two-row target tiles exercise owner maps.
    source_sector = DO.build_sector(2; two_L=0, q1=0, q2=0)
    target_sector = DO.observable_sector(source_sector;
        two_L=0, q1=1, q2=1)
    O = DO.vector_tensor(source_sector, target_sector, :plus;
        two_rank=0, two_M_source=0, two_M_target=0)
    @test target_sector.dim > 0
    @test size(O, 1) != size(O, 2)
    @test !isempty(O.terms)
    @test all(B isa DO.DensityTensorPlan for (_, B) in O.terms)
    dense = _w10_dqcp_dense_oracle(O)

    for T in (Float64, ComplexF64)
        Vs = randn(rng, T, source_sector.dim, 5)
        Vt = randn(rng, T, target_sector.dim, 3)
        expected = Vt' * (dense * Vs)
        tiled_narrow = FuzzySphereCore.matrix_elements(O,
            (;V=Vs), (;V=Vt); target_tile_rows=1, rhs_block=2,
            tile_budget_bytes=4 * 1024^2)
        tiled_wide = FuzzySphereCore.matrix_elements(O,
            (;V=Vs), (;V=Vt); target_tile_rows=2, rhs_block=4,
            tile_budget_bytes=4 * 1024^2)
        @test isapprox(tiled_narrow, expected; atol=3e-12, rtol=3e-12)
        @test isapprox(tiled_wide, expected; atol=3e-12, rtol=3e-12)
        @test isapprox(tiled_narrow, tiled_wide; atol=3e-12, rtol=3e-12)
    end

    Vs_complex = randn(rng, ComplexF64, source_sector.dim, 5)
    Vt_complex = randn(rng, ComplexF64, target_sector.dim, 3)
    reference = Vt_complex' * (dense * Vs_complex)
    reverse = FuzzySphereCore.matrix_elements(adjoint(O),
        (;V=Vt_complex), (;V=Vs_complex); target_tile_rows=1,
        rhs_block=2, tile_budget_bytes=4 * 1024^2)
    @test isapprox(reverse, reference'; atol=3e-12, rtol=3e-12)

    # The production compact path is IsometryAction(ObservableSum,
    # OrbitIsometry). The Core adapter must lift both Ritz blocks and delegate
    # to the same selected-row SO5 contraction without a full action fallback.
    source_isometry = _w10_dqcp_nonempty_c_isometry(source_sector)
    target_isometry = _w10_dqcp_nonempty_c_isometry(target_sector)
    Vs_compact = randn(rng, ComplexF64, size(source_isometry, 2), 5)
    Vt_compact = randn(rng, ComplexF64, size(target_isometry, 2), 3)
    Vs_full = _w10_dqcp_lift_columns(source_isometry, Vs_compact)
    Vt_full = _w10_dqcp_lift_columns(target_isometry, Vt_compact)
    compact_reference = Vt_full' * (dense * Vs_full)
    compact_action = FuzzySphereCore.IsometryAction(O,
        source_isometry, target_isometry)
    compact_result = FuzzySphereCore.matrix_elements(compact_action,
        (;V=Vs_compact), (;V=Vt_compact); target_tile_rows=1,
        rhs_block=2, tile_budget_bytes=4 * 1024^2)
    @test isapprox(compact_result, compact_reference; atol=4e-12, rtol=4e-12)
    compact_adjoint = FuzzySphereCore.matrix_elements(adjoint(compact_action),
        (;V=Vt_compact), (;V=Vs_compact); target_tile_rows=1,
        rhs_block=2, tile_budget_bytes=4 * 1024^2)
    @test isapprox(compact_adjoint, compact_reference'; atol=4e-12, rtol=4e-12)

    # Direct DensityTensorPlan dispatch and a multi-term physical candidate
    # ensure both levels of the DQCP observable representation are covered.
    plan = last(first(O.terms))
    single_term = DO.ObservableSum(size(O), [(1.0 + 0.0im, plan)])
    single_dense = _w10_dqcp_dense_oracle(single_term)
    plan_result = FuzzySphereCore.matrix_elements(plan,
        (;V=Vs_complex), (;V=Vt_complex); target_tile_rows=1,
        rhs_block=2, tile_budget_bytes=4 * 1024^2)
    @test isapprox(plan_result, Vt_complex' * (single_dense * Vs_complex);
        atol=3e-12, rtol=3e-12)

    # Contact-moment candidates are neutral and preserve both source charges;
    # the charged q=(1,1) target above belongs only to the vector tensor case.
    target_rank2 = DO.observable_sector(source_sector;
        two_L=2, q1=0, q2=0)
    candidates = DO.generator_candidates(source_sector, target_rank2;
        two_M_source=0, two_M_target=0)
    multi_term = candidates.density_squared
    @test length(multi_term.terms) == 2
    multi_dense = _w10_dqcp_dense_oracle(multi_term)
    Vs_multi = randn(rng, ComplexF64, source_sector.dim, 3)
    Vt_multi = randn(rng, ComplexF64, target_rank2.dim, 2)
    multi_result = FuzzySphereCore.matrix_elements(multi_term,
        (;V=Vs_multi), (;V=Vt_multi); target_tile_rows=1, rhs_block=1,
        tile_budget_bytes=4 * 1024^2)
    @test isapprox(multi_result, Vt_multi' * (multi_dense * Vs_multi);
        atol=4e-12, rtol=4e-12)

    unsupported = DO.ObservableSum(size(O),
        [(1.0 + 0.0im, Matrix{Float64}(I, size(O)...))])
    @test_throws ArgumentError FuzzySphereCore.matrix_elements(unsupported,
        (;V=Vs_complex), (;V=Vt_complex); target_tile_rows=1,
        rhs_block=1, tile_budget_bytes=4 * 1024^2)

    @test_throws ArgumentError FuzzySphereCore.matrix_elements(O,
        (;V=Vs_complex), (;V=Vt_complex); target_tile_rows=2,
        rhs_block=2, tile_budget_bytes=1)
end
