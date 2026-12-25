#!/usr/bin/env julia

using LinearAlgebra
using Random
using Test

include(joinpath(@__DIR__, "RBMCore.jl"))
using .RBMCore

@testset "RBM residual certificate and subspace checks" begin
    rng = MersenneTwister(20260913)
    dimension = 12
    raw0 = randn(rng, dimension, dimension)
    raw1 = randn(rng, dimension, dimension)
    h0 = Symmetric((raw0 + raw0') / 2 + Diagonal(collect(1.0:dimension)))
    h1 = Symmetric((raw1 + raw1') / 20)

    snapshots = zeros(Float64, dimension, 0)
    for coupling in (-0.3, 0.0, 0.3)
        vectors = eigen(Symmetric(h0 + coupling * h1)).vectors[:, 1:3]
        snapshots, accepted, innovations = append_orthonormal_block(
            snapshots, vectors; drop_tol=1e-12,
        )
        @test all(isfinite, innovations)
        @test any(accepted)
    end
    model = build_reduced_model(x -> h0 * x, x -> h1 * x, snapshots)
    diagnostics = orthogonality_diagnostics(model.Q)
    @test diagnostics.error_inf <= 1e-12
    @test diagnostics.condition <= 1 + 1e-12

    for coupling in (-0.21, 0.11)
        prediction = ritz(model, coupling, 3)
        direct_abs, direct_normalized = direct_residuals(
            x -> (h0 + coupling * h1) * x,
            prediction.energies, prediction.states,
        )
        @test maximum(abs.(direct_abs .- prediction.residual_absolute)) <= 1e-12
        @test maximum(abs.(direct_normalized .- prediction.residual_normalized)) <= 1e-12
        exact = eigen(Symmetric(h0 + coupling * h1))
        @test all(prediction.energies .+ 1e-12 .>= exact.values[1:3])
        fidelity = principal_subspace_fidelity(
            exact.vectors[:, 1:3], prediction.states,
        )[1]
        @test 0 <= fidelity <= 1 + 1e-12
    end

    timing = online_timing(3) do
        sum(ritz(model, 0.07, 3).energies)
    end
    @test length(timing.samples) == 3
    @test timing.minimum >= 0
end
