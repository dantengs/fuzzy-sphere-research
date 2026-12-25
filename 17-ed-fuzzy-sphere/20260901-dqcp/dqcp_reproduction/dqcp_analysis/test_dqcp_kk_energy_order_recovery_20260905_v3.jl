#!/usr/bin/env julia

using Test
using Serialization

include(joinpath(@__DIR__, "dqcp_cached_projected_ope_20260905_v3.jl"))

function make_weight_fixture_20260905_v3(root;
        storage_order=collect(1:50), duplicate_index=false,
        bad_operator=false, compact_energy_offset=0.0, nonfinite=false)
    labels = weight11_sector_labels_20260905(1)
    energies = Float64.(1:50)
    energies[2] = 5.0
    energies[3] = 2.0 # legitimate solver-order inversion: state 2 -> state 3
    nonfinite && (energies[10] = NaN)
    canonical = [begin
        index = duplicate_index && i == 2 ? 1 : i
        state = zeros(Float64, 50)
        state[i] = 1.0
        (
            state_index=index,
            operator_id=bad_operator && i == 4 ? "wrong" : "nm10_w11_s1_k$index",
            energy=energies[i], ell=i <= 2 ? 0 : 1,
            l2=i <= 2 ? 0.0 : 2.0, c2=5.0,
            h_residual=i * 1e-9, state=state,
        )
    end for i in 1:50]
    levels = canonical[storage_order]
    candidates = [begin
        level = canonical[i]
        (
            target="tensor", state_index=level.state_index,
            energy=level.energy + (i == 2 ? compact_energy_offset : 0.0),
            ell=level.ell, l2=level.l2, c2=level.c2,
            h_residual=level.h_residual, state=copy(level.state),
        )
    end for i in 1:2]
    full = (nm=10, u0=1.0, v0=-0.9437, sector_index=1,
        sector=labels, basis_dim=50, levels=levels)
    compact = (nm=10, u0=1.0, v0=-0.9437, sector_index=1,
        sector=labels, basis_dim=50, ncv=110, h_nnz=1000, candidates=candidates)
    state_path = joinpath(root, "weight11_sector_1_states.jls")
    metadata_path = joinpath(root, "weight11_sector_1.jls")
    open(io -> serialize(io, full), state_path, "w")
    open(io -> serialize(io, compact), metadata_path, "w")
    state_sha = verify_hash_and_record_identity_20260905_v2(
        state_path, sha256_file_streaming_20260905_v2(state_path))
    metadata_sha = verify_hash_and_record_identity_20260905_v2(
        metadata_path, sha256_file_streaming_20260905_v2(metadata_path))
    return (
        schema_version=1, model_id=DQCP_KK_MODEL_ID_20260905, nm=10,
        cache_kind="weight11", sector_index=1, role="tensor_source", root=root,
        state_file=basename(state_path), state_path=state_path, state_sha256=state_sha,
        metadata_file=basename(metadata_path), metadata_path=metadata_path,
        metadata_sha256=metadata_sha,
    )
end

@testset "solver-order energy inversions are diagnosed without relabeling" begin
    mktempdir() do root
        record = make_weight_fixture_20260905_v3(root)
        full, levels = validate_payload_pair_cached_20260905(record)
        @test [level.state_index for level in levels] == collect(1:50)
        @test [level.state_index for level in full.levels] == collect(1:50)
        diagnostic = CACHE_ENERGY_ORDER_DIAGNOSTICS_20260905_V3[("weight11", 1)]
        @test diagnostic.adjacent_inversion_count == 1
        @test diagnostic.max_adjacent_inversion == 3.0
        @test diagnostic.worst_left_state_index == 2
        @test diagnostic.worst_right_state_index == 3
        @test diagnostic.ordering_contract ==
            "state_index_identity_preserved_energy_sorted_only_at_use_sites"
    end
end

@testset "true identity and payload corruption remains fail-closed" begin
    for options in (
        (; storage_order=vcat(2, 1, collect(3:50))),
        (; duplicate_index=true),
        (; bad_operator=true),
        (; compact_energy_offset=1e-6),
        (; nonfinite=true),
    )
        mktempdir() do root
            record = make_weight_fixture_20260905_v3(root; options...)
            @test_throws ErrorException validate_payload_pair_cached_20260905(record)
        end
    end
end

@testset "authoritative storage and sort-at-use contracts remain present" begin
    generator = read(joinpath(@__DIR__, "so5_dqcp_ope_block.jl"), String)
    accepted = read(joinpath(@__DIR__, "clusterseu_20260904_validate.jl"), String)
    consumer = read(joinpath(@__DIR__, "dqcp_cached_projected_ope_20260905.jl"), String)
    picker = read(joinpath(@__DIR__, "..", "dqcp_k_projection", "dqcp_k_projection.jl"), String)
    @test occursin("energies, states = GetEigensystem", generator)
    @test occursin("state_index=label.index", generator)
    @test occursin("level.state_index == index", accepted)
    @test occursin("reference = states.levels[candidate.state_index]", accepted)
    @test occursin("scalars_all = sort(filter", consumer)
    @test occursin("vectors = sort(filter", consumer)
    @test occursin("sort!(candidates; by=row -> row.energy)", picker)
end
