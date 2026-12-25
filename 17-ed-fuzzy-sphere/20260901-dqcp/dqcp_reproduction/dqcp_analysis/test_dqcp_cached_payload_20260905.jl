#!/usr/bin/env julia

using Test
using Serialization

include(joinpath(@__DIR__, "dqcp_cached_projected_ope_20260905.jl"))

function payload_fixture_20260905(root; duplicate_full=false, duplicate_candidate=false)
    sector_index = 1
    labels = weight11_sector_labels_20260905(sector_index)
    basis_dim = 50
    levels = [begin
        state = zeros(Float64, basis_dim)
        state[index] = 1.0
        (
            state_index=duplicate_full && index == 50 ? 49 : index,
            operator_id="nm10_w11_s1_k$index", energy=Float64(index),
            ell=index <= 2 ? 0 : 1, l2=index <= 2 ? 0.0 : 2.0,
            c2=5.0, h_residual=index * 1e-9, state=state,
        )
    end for index in 1:50]
    candidate_indices = duplicate_candidate ? (1, 1) : (1, 2)
    candidates = [begin
        level = levels[index]
        (
            target="tensor", state_index=level.state_index, energy=level.energy,
            ell=level.ell, l2=level.l2, c2=level.c2,
            h_residual=level.h_residual, state=copy(level.state),
        )
    end for index in candidate_indices]
    full = (
        nm=10, u0=1.0, v0=-0.9437, sector_index=sector_index,
        sector=labels, basis_dim=basis_dim, levels=levels,
    )
    compact = (
        nm=10, u0=1.0, v0=-0.9437, sector_index=sector_index,
        sector=labels, basis_dim=basis_dim, ncv=110, h_nnz=1000,
        candidates=candidates,
    )
    state_path = joinpath(root, "weight11_sector_1_states.jls")
    metadata_path = joinpath(root, "weight11_sector_1.jls")
    open(io -> serialize(io, full), state_path, "w")
    open(io -> serialize(io, compact), metadata_path, "w")
    return (
        cache_kind="weight11", sector_index=sector_index, role="tensor_source",
        state_path=state_path, metadata_path=metadata_path,
    )
end

@testset "full/compact payload state identity and role are fail-closed" begin
    mktempdir() do root
        record = payload_fixture_20260905(root)
        full, levels = validate_payload_pair_cached_20260905(record)
        @test length(full.levels) == 50
        @test [level.state_index for level in levels] == collect(1:50)
    end
    mktempdir() do root
        record = payload_fixture_20260905(root; duplicate_full=true)
        @test_throws ErrorException validate_payload_pair_cached_20260905(record)
    end
    mktempdir() do root
        record = payload_fixture_20260905(root; duplicate_candidate=true)
        @test_throws ErrorException validate_payload_pair_cached_20260905(record)
    end
    mktempdir() do root
        record = merge(payload_fixture_20260905(root), (role="phi_source",))
        @test_throws ErrorException validate_payload_pair_cached_20260905(record)
    end
end
