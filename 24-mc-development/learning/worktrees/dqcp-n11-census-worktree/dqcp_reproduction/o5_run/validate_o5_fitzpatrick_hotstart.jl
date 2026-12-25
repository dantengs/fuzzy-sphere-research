#!/usr/bin/env julia

using Test

include(joinpath(@__DIR__, "o5_fitzpatrick_generator.jl"))

@testset "O(5) Fitzpatrick canonical warm start" begin
    mktempdir() do checkpoint_dir
        point = (u1=DEFAULT_U1, h1=DEFAULT_H1)

        cold_workspace = build_workspace(
            4; sector_mode=:highest, highest_weights=((0, 0, 0),),
        )
        cold_sector = find_sector(cold_workspace, 0, 0, 0, 1)
        cold_terms = SimplifyTerms(
            cold_workspace.density_terms - point.u1 * cold_workspace.gradient_terms +
            point.h1 * cold_workspace.field_terms,
        )
        cold, cold_diag = diagonalize_sector(
            cold_workspace, cold_sector, cold_terms, point;
            nstates=6, eig_tol=1e-9, ncv=16, num_th=1,
            checkpoint_dir=checkpoint_dir, resume=false,
            save_seed=:ground, seed_noise=1e-6,
        )
        @test !cold_diag.warm_started
        @test cold_diag.seed_write_bytes > 0
        @test cold_diag.max_h_residual < 2e-7

        # Rebuild the complete Basis to exercise canonical coordinate loading,
        # rather than reusing the in-memory Julia object from the cold solve.
        warm_workspace = build_workspace(
            4; sector_mode=:highest, highest_weights=((0, 0, 0),),
        )
        warm_sector = find_sector(warm_workspace, 0, 0, 0, 1)
        warm_terms = SimplifyTerms(
            warm_workspace.density_terms - point.u1 * warm_workspace.gradient_terms +
            point.h1 * warm_workspace.field_terms,
        )
        warm, warm_diag = diagonalize_sector(
            warm_workspace, warm_sector, warm_terms, point;
            nstates=6, eig_tol=1e-9, ncv=16, num_th=1,
            checkpoint_dir=checkpoint_dir, resume=true,
            save_seed=:ground, seed_noise=1e-6,
        )
        @test warm_diag.warm_started
        @test warm_diag.seed_read_bytes > 0
        @test warm_diag.max_h_residual < 2e-7
        @test [row.energy for row in warm] ≈ [row.energy for row in cold] atol=2e-8 rtol=0
        @test [row.ell for row in warm] == [row.ell for row in cold]
        @test [row.c2 for row in warm] ≈ [row.c2 for row in cold] atol=5e-8 rtol=0
    end
end
