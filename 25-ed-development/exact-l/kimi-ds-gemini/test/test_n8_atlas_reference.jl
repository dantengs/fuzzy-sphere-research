module N8AtlasReferenceContractTests

using Test

module N8AtlasReferenceRunner
include(joinpath(@__DIR__, "..", "experiments", "n8_atlas_regression.jl"))
end

const N8_ATLAS_REFERENCE_PARSER = N8AtlasReferenceRunner
const ATLAS_REPRESENTATIVE_FIXTURE_KEY = "nm8_physical_0003"

function atlas_reference_fixture_directory()
    configured = strip(get(ENV, "N8_ATLAS_REFERENCE_DIR", ""))
    !isempty(configured) && isdir(configured) && return configured

    candidates = (
        joinpath(@__DIR__, "..", "..", "..", "SO5 DQCP fuzzy sphere",
            "SO5DQCP_branches", "shared_artifacts", "remote_results",
            "atlas_v6", "nm8"),
        "/nfs/work/researcher/fuzzy_sphere_cpu_refactor_20260914/baselines/atlas_v6_nm8_pre_kimi_20260920_gpt")
    for candidate in candidates
        isdir(candidate) && return candidate
    end
    error("N8 Atlas reference tables are unavailable; set N8_ATLAS_REFERENCE_DIR")
end

function atlas_test_tuple(row)
    N8_ATLAS_REFERENCE_PARSER.atlas_tuple_from_row(row)
end

function atlas_set_tuple!(row, tuple)
    row["particle_hole"] = string(tuple[1])
    row["cartan_x1"] = string(tuple[2])
    row["cartan_x2"] = string(tuple[3])
    row["exchange_x"] = string(tuple[4])
    row["rotation_y"] = string(tuple[5])
    row
end

function atlas_spectrum_index(rows)
    Dict((row["raw_key"], parse(Int, row["sector_index"]),
        parse(Int, row["state_index"])) => row for row in rows)
end

function atlas_normalized_index(rows)
    Dict(row["raw_key"] => row for row in rows)
end

@testset "N=8 Atlas frozen three-table reference and joins" begin
    atlas_dir = atlas_reference_fixture_directory()
    by_tuple, _, normalized_by_key, membership_count, inventory =
        N8_ATLAS_REFERENCE_PARSER.read_atlas_n8_reference(atlas_dir)

    @test inventory["membership_sha256"] == N8_ATLAS_REFERENCE_PARSER.N8_ATLAS_MEMBERSHIP_SHA256
    @test inventory["spectrum_sha256"] == N8_ATLAS_REFERENCE_PARSER.N8_ATLAS_SPECTRUM_SHA256
    @test inventory["normalized_spectrum_sha256"] == N8_ATLAS_REFERENCE_PARSER.N8_ATLAS_NORMALIZED_SHA256
    @test inventory["membership_row_count"] == N8_ATLAS_REFERENCE_PARSER.N8_ATLAS_REQUIRED_ROWS
    @test inventory["sector_state_row_count"] == N8_ATLAS_REFERENCE_PARSER.N8_ATLAS_REQUIRED_ROWS
    @test inventory["normalized_multiplet_row_count"] == N8_ATLAS_REFERENCE_PARSER.N8_ATLAS_NORMALIZED_MULTIPLET_COUNT
    @test inventory["membership_expansion_count_checked"]
    @test inventory["normalized_representative_membership_checked"]
    @test length(by_tuple) == 20
    @test all(length(states) == N8_ATLAS_REFERENCE_PARSER.N8_ATLAS_STATES_PER_TUPLE for states in values(by_tuple))
    @test length(normalized_by_key) == N8_ATLAS_REFERENCE_PARSER.N8_ATLAS_NORMALIZED_MULTIPLET_COUNT
    @test sum(values(membership_count)) == N8_ATLAS_REFERENCE_PARSER.N8_ATLAS_REQUIRED_ROWS
    @test all(membership_count[key] ==
        parse(Int, row["zero_weight_multiplicity"]) for (key, row) in normalized_by_key)

    membership_headers, membership_rows = N8_ATLAS_REFERENCE_PARSER.read_csv_table(
        joinpath(atlas_dir, "physical_multiplet_membership.csv"))
    spectrum_headers, spectrum_rows = N8_ATLAS_REFERENCE_PARSER.read_csv_table(
        joinpath(atlas_dir, "spectrum_sector_states.csv"))
    normalized_headers, normalized_rows = N8_ATLAS_REFERENCE_PARSER.read_csv_table(
        joinpath(atlas_dir, "spectrum_normalized.csv"))
    @test !isempty(membership_headers) && !isempty(spectrum_headers) && !isempty(normalized_headers)

    spectrum_by_key = atlas_spectrum_index(spectrum_rows)
    normalized_rows_by_key = atlas_normalized_index(normalized_rows)
    reference_key = ATLAS_REPRESENTATIVE_FIXTURE_KEY
    reference_normalized = normalized_rows_by_key[reference_key]
    reference_tuple = atlas_test_tuple(reference_normalized)
    reference_members = filter(row -> row["physical_key"] == reference_key, membership_rows)
    member_tuples = Set(atlas_test_tuple(row) for row in reference_members)
    @test length(member_tuples) > 1
    @test reference_tuple in member_tuples

    @testset "member and sector-state tuples must remain identical" begin
        corrupted_membership = deepcopy(membership_rows)
        member_index = findfirst(row -> row["physical_key"] == reference_key &&
            atlas_test_tuple(row) != reference_tuple, corrupted_membership)
        @test !isnothing(member_index)
        atlas_set_tuple!(corrupted_membership[member_index], reference_tuple)
        @test_throws ErrorException N8_ATLAS_REFERENCE_PARSER.atlas_validate_membership_expansion(
            corrupted_membership, spectrum_by_key, normalized_rows_by_key)
    end

    @testset "normalized tuple is a representative, not every member's tuple" begin
        @test N8_ATLAS_REFERENCE_PARSER.atlas_validate_membership_expansion(
            membership_rows, spectrum_by_key, normalized_rows_by_key) == membership_count

        corrupted_normalized = deepcopy(normalized_rows)
        normalized_index = findfirst(row -> row["raw_key"] == reference_key,
            corrupted_normalized)
        candidate_tuple = findfirst(tuple -> tuple[1] == reference_tuple[1] &&
            tuple[5] == reference_tuple[5] && !(tuple in member_tuples),
            N8_ATLAS_REFERENCE_PARSER.expected_legacy_tuples())
        @test !isnothing(candidate_tuple)
        atlas_set_tuple!(corrupted_normalized[normalized_index],
            N8_ATLAS_REFERENCE_PARSER.expected_legacy_tuples()[candidate_tuple])
        corrupted_normalized_by_key = atlas_normalized_index(corrupted_normalized)
        @test_throws ErrorException N8_ATLAS_REFERENCE_PARSER.atlas_validate_membership_expansion(
            membership_rows, spectrum_by_key, corrupted_normalized_by_key)
    end

    @testset "misassigned member must fail multiplicity accounting" begin
        corrupted_membership = deepcopy(membership_rows)
        member_index = findfirst(row -> row["physical_key"] == reference_key &&
            atlas_test_tuple(row) != reference_tuple, corrupted_membership)
        @test !isnothing(member_index)
        alternate_key = first(key for key in keys(normalized_rows_by_key)
            if key != reference_key)
        corrupted_membership[member_index]["physical_key"] = alternate_key
        @test_throws ErrorException N8_ATLAS_REFERENCE_PARSER.atlas_validate_membership_expansion(
            corrupted_membership, spectrum_by_key, normalized_rows_by_key)
    end
end

end # module N8AtlasReferenceContractTests
