#!/usr/bin/env julia

using Test
include(joinpath(@__DIR__, "o5_vector_scan.jl"))

@testset "O(5) Casimir normalization" begin
    nm, nf = 1, 6
    no = nm * nf
    mat_u = Matrix{ComplexF64}(I, nf, nf)
    for i in (1, 3)
        mat_u[i:(i + 1), i:(i + 1)] = [
            1 / sqrt(2)  1 / sqrt(2)
            im / sqrt(2) -im / sqrt(2)
        ]
    end
    mat_a = [
        mat_u' * (mat_one(nf, i, j) - mat_one(nf, j, i)) * mat_u
        for i in 1:(nf - 2) for j in (i + 1):(nf - 1)
    ]
    cfs = Confs(no, [1], [GetNeQNDiag(no)])
    basis = Basis(cfs)
    c2 = Matrix(OpMat(Operator(basis, 2 * GetC2Terms(nm, nf, mat_a)); disp_std=false))
    @test sort(real.(eigvals(Hermitian(c2)))) ≈ [0.0, 2.0, 2.0, 2.0, 2.0, 2.0] atol=1e-10
end

@testset "protected relative spectral cost" begin
    targets = Float64[3, 2, 1, 1, 1, 2]
    alpha, cost, ratios, residuals = relative_spectral_cost(targets, targets)
    @test alpha == 1.0
    @test cost == 0.0
    @test ratios == ones(6)
    @test residuals == zeros(6)

    energies = 2.5 .* targets
    alpha, cost, _, residuals = relative_spectral_cost(energies, targets)
    @test alpha ≈ 0.4 atol=1e-15
    @test cost < 1e-15
    @test maximum(abs, residuals) < 1e-15
end

@testset "highest-weight / zero-weight cross-check" begin
    u1, h1 = 0.197, -0.0985
    highest = build_workspace(4; sector_mode=:highest)
    weyl = build_workspace(4; sector_mode=:weyl)
    levels_h, data_h = solve_point(highest, u1, h1; nstates=14)
    levels_w, data_w = solve_point(weyl, u1, h1; nstates=14)
    @test data_h.valid && data_w.valid
    for key in (:alpha, :cost_full, :delta_phi, :delta_s, :delta_t2,
                :delta_j, :delta_stress, :delta_t4,
                :alpha_protected, :cost_protected,
                :delta_phi_protected, :delta_s_protected,
                :delta_t2_protected, :delta_j_protected,
                :delta_stress_protected, :delta_t4_protected)
        @test getproperty(data_h, key) ≈ getproperty(data_w, key) atol=2e-9
    end
    @test maximum(level.l2_residual for level in levels_h[1:min(end, 20)]) < 2e-6
    @test maximum(level.c2_residual for level in levels_h[1:min(end, 20)]) < 2e-6
end

println("O(5) validation passed")
