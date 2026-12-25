#!/usr/bin/env julia

using Test
include(joinpath(@__DIR__, "dqcp_kk_validate_20260905_v3.jl"))

function write_diagnostics_fixture_20260905_v3(path; corrupt=false)
    header = (
        "model_id", "nm", "cache_kind", "sector_index", "state_count",
        "storage_index_contiguous", "adjacent_inversion_count",
        "max_adjacent_inversion", "max_rank_displacement",
        "worst_left_state_index", "worst_right_state_index",
        "worst_left_energy", "worst_right_energy", "minimum_energy",
        "maximum_energy", "ordering_contract",
    )
    keys = vcat([("weight11", i) for i in 1:8], [("zero", i) for i in (1, 2, 13)])
    open(path, "w") do io
        println(io, join(header, ','))
        for (position, (kind, sector)) in enumerate(keys)
            if position == 1
                count, drop, displacement = 1, corrupt ? 2.0 : 3.0, 1
                left, right, left_energy, right_energy = 2, 3, 5.0, 2.0
            else
                count, drop, displacement = 0, 0.0, 0
                left, right, left_energy, right_energy = 0, 0, 0.0, 0.0
            end
            println(io, join((
                DQCP_KK_MODEL_ID_20260905, 10, kind, sector, 50, true,
                count, drop, displacement, left, right, left_energy,
                right_energy, 1.0, 50.0,
                "state_index_identity_preserved_energy_sorted_only_at_use_sites",
            ), ','))
        end
    end
end

@testset "v3 ordering diagnostic validator" begin
    mktempdir() do root
        path = joinpath(root, "diagnostics.csv")
        write_diagnostics_fixture_20260905_v3(path)
        @test length(validate_energy_order_diagnostics_20260905_v3(path)) == 11
        write_diagnostics_fixture_20260905_v3(path; corrupt=true)
        @test_throws ErrorException validate_energy_order_diagnostics_20260905_v3(path)
    end
end

function write_provenance_fixture_20260905_v3(root, v2_validator_sha)
    diagnostic_sha = sha256_file_streaming_20260905_v2(
        joinpath(root, "cache_energy_order_diagnostics.csv"))
    cache_index_sha = sha256_file_streaming_20260905_v2(joinpath(root, "cache_index.tsv"))
    row = (
        batch_id=DQCP_KK_RECOVERY_BATCH_ID_20260905_V3,
        model_id=DQCP_KK_MODEL_ID_20260905, nm=10,
        run_root=DQCP_KK_RECOVERY_ROOT_20260905_V3,
        ordering_contract="state_index_identity_preserved_energy_sorted_only_at_use_sites",
        cache_energy_order_diagnostics_sha256=diagnostic_sha,
        cache_config_path="/p/config.tsv", cache_config_sha256=repeat("1", 64),
        cache_index_sha256=cache_index_sha,
        base_adapter_sha256=repeat("2", 64), v2_wrapper_sha256=repeat("3", 64),
        v2_validator_sha256=v2_validator_sha,
        recovery_wrapper_sha256=repeat("4", 64), recovery_contract_sha256=repeat("5", 64),
        energy_order_contract_sha256=repeat("6", 64), recovery_validator_sha256=repeat("7", 64),
        project_sha256=repeat("8", 64), manifest_sha256=repeat("9", 64),
        deployment_manifest_sha256=repeat("a", 64),
        zero1_manifest_sha256=repeat("b", 64), zero2_manifest_sha256=repeat("c", 64),
        zero13_manifest_sha256=repeat("d", 64),
        status="v3_ordering_contract_and_cache_hashes_bound",
    )
    path = joinpath(root, "recovery_provenance.csv")
    open(path, "w") do io
        println(io, join(string.(keys(row)), ','))
        println(io, join(string.(values(row)), ','))
    end
    return row
end

@testset "v2 validator source is bound through v3 provenance" begin
    mktempdir() do root
        write(joinpath(root, "cache_energy_order_diagnostics.csv"), "fixture\n")
        write(joinpath(root, "cache_index.tsv"), "fixture\n")
        expected_v2_validator = repeat("e", 64)
        row = write_provenance_fixture_20260905_v3(root, expected_v2_validator)
        launch = Dict{Symbol, String}(
            :base_adapter_sha256 => row.base_adapter_sha256,
            :v2_wrapper_sha256 => row.v2_wrapper_sha256,
            :v2_validator_sha256 => expected_v2_validator,
            :worker_sha256 => row.recovery_wrapper_sha256,
            :recovery_contract_sha256 => row.recovery_contract_sha256,
            :energy_order_contract_sha256 => row.energy_order_contract_sha256,
            :validator_sha256 => row.recovery_validator_sha256,
            :project_sha256 => row.project_sha256,
            :manifest_sha256 => row.manifest_sha256,
            :deployment_manifest_sha256 => row.deployment_manifest_sha256,
            :cache_config_path => row.cache_config_path,
            :cache_config_sha256 => row.cache_config_sha256,
            :zero1_manifest_sha256 => row.zero1_manifest_sha256,
            :zero2_manifest_sha256 => row.zero2_manifest_sha256,
            :zero13_manifest_sha256 => row.zero13_manifest_sha256,
        )
        @test validate_recovery_provenance_20260905_v3(root, launch)[:v2_validator_sha256] ==
            expected_v2_validator
        write_provenance_fixture_20260905_v3(root, repeat("f", 64))
        @test_throws ErrorException validate_recovery_provenance_20260905_v3(root, launch)
    end
end
