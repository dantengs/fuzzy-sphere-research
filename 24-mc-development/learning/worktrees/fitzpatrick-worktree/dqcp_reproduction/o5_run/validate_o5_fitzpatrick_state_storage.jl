#!/usr/bin/env julia

# Bounded N=4 physics check for shared eigensystem-column ownership.
using Test
include(joinpath(@__DIR__, "o5_fitzpatrick_generator.jl"))

@testset "Fitzpatrick state-column ownership" begin
    FuzzifiED.NumThreads = 1
    BLAS.set_num_threads(1)
    workspace = build_workspace(4; sector_mode=:highest,
        highest_weights=((0, 0, 0),), materialize_observables=false)
    sector = find_sector(workspace, 0, 0, 0, 1)
    point = (u1=DEFAULT_U1, h1=DEFAULT_H1)
    h_terms = SimplifyTerms(workspace.density_terms - point.u1 *
        workspace.gradient_terms + point.h1 * workspace.field_terms)
    levels, diagnostics = diagonalize_sector(
        workspace, sector, h_terms, point;
        nstates=6, eig_tol=1e-9, ncv=16, num_th=1,
    )

    @test length(levels) == 6
    @test diagnostics.max_h_residual <= 1e-7
    @test all(row -> row.state isa AbstractVector{Float64}, levels)
    @test all(row -> row.state isa SubArray, levels)
    owner = parent(levels[1].state)
    @test size(owner) == (sector.basis.dim, 6)
    @test all(row -> parent(row.state) === owner, levels)

    materialized = fitz_native_state(levels[1].state)
    @test materialized isa Vector{Float64}
    @test materialized == levels[1].state
    @test fitz_native_state(materialized) === materialized
end

println("Fitzpatrick state-storage validation passed")
