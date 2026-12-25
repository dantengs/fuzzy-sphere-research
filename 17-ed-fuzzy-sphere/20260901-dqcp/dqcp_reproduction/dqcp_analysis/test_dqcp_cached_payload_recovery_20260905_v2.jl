#!/usr/bin/env julia

using Test
using Serialization

include(joinpath(@__DIR__, "dqcp_cached_projected_ope_20260905_v2.jl"))

function make_recovery_payload_fixture_20260905_v2(root)
    sector_index = 1
    labels = weight11_sector_labels_20260905(sector_index)
    basis_dim = 50
    levels = [begin
        state = zeros(Float64, basis_dim)
        state[index] = 1.0
        (
            state_index=index, operator_id="nm10_w11_s1_k$index",
            energy=Float64(index), ell=index <= 2 ? 0 : 1,
            l2=index <= 2 ? 0.0 : 2.0, c2=5.0,
            h_residual=index * 1e-9, state=state,
        )
    end for index in 1:50]
    candidates = [begin
        level = levels[index]
        (
            target="tensor", state_index=index, energy=level.energy,
            ell=level.ell, l2=level.l2, c2=level.c2,
            h_residual=level.h_residual, state=copy(level.state),
        )
    end for index in 1:2]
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
    record = (
        cache_kind="weight11", sector_index=sector_index, role="tensor_source",
        state_path=state_path, metadata_path=metadata_path,
    )
    return record
end

@testset "recovery payload uses hash-bound size/mtime guard" begin
    mktempdir() do root
        record = make_recovery_payload_fixture_20260905_v2(root)
        state_hash = sha256_file_streaming_20260905_v2(record.state_path)
        metadata_hash = sha256_file_streaming_20260905_v2(record.metadata_path)
        @test verify_hash_and_record_identity_20260905_v2(record.state_path, state_hash) == state_hash
        @test verify_hash_and_record_identity_20260905_v2(record.metadata_path, metadata_hash) == metadata_hash
        full, levels = validate_payload_pair_cached_20260905(record)
        @test length(full.levels) == 50
        @test [level.state_index for level in levels] == collect(1:50)
    end
    mktempdir() do root
        record = make_recovery_payload_fixture_20260905_v2(root)
        verify_hash_and_record_identity_20260905_v2(
            record.state_path, sha256_file_streaming_20260905_v2(record.state_path),
        )
        verify_hash_and_record_identity_20260905_v2(
            record.metadata_path, sha256_file_streaming_20260905_v2(record.metadata_path),
        )
        open(record.state_path, "a") do io
            write(io, UInt8(0))
        end
        @test_throws ErrorException validate_payload_pair_cached_20260905(record)
    end
end

