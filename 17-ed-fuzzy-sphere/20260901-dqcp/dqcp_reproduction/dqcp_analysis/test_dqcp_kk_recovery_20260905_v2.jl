#!/usr/bin/env julia

using Test
using SHA

include(joinpath(@__DIR__, "dqcp_kk_recovery_contract_20260905_v2.jl"))

const FIXTURE_HASH_20260905_V2 = repeat("a", 64)
const FIXTURE_ZERO_NAMES_20260905_V2 = (
    "zero_sector_01_states.jls", "zero_sector_01.csv", "launch.meta",
    "exit.meta", "validation.log", "sstat_live.log", "compute_step.id",
    "validation_step.id",
)

function write_raw_manifest_20260905_v2(path, names;
    separator="  ", ending="\n", extra_prefix="",
)
    open(path, "w") do io
        for name in names
            write(io, extra_prefix, FIXTURE_HASH_20260905_V2, separator, name, ending)
        end
    end
    return path
end

@testset "canonical GNU sha256sum line parser" begin
    text = parse_gnu_sha256sum_line_20260905_v2(
        "$FIXTURE_HASH_20260905_V2  state.jls",
    )
    @test text == (sha256=FIXTURE_HASH_20260905_V2, mode="text", filename="state.jls")
    binary = parse_gnu_sha256sum_line_20260905_v2(
        "$FIXTURE_HASH_20260905_V2 *state.jls",
    )
    @test binary.mode == "binary"
    invalid = (
        "$FIXTURE_HASH_20260905_V2 state.jls",
        "$FIXTURE_HASH_20260905_V2   state.jls",
        "$FIXTURE_HASH_20260905_V2\t state.jls",
        "$(uppercase(FIXTURE_HASH_20260905_V2))  state.jls",
        "$(FIXTURE_HASH_20260905_V2[1:63])  state.jls",
        "$FIXTURE_HASH_20260905_V2  /tmp/state.jls",
        "$FIXTURE_HASH_20260905_V2  ../state.jls",
        "$FIXTURE_HASH_20260905_V2  dir/state.jls",
        "$FIXTURE_HASH_20260905_V2  dir\\state.jls",
        "$FIXTURE_HASH_20260905_V2   leading-space.jls",
        "$FIXTURE_HASH_20260905_V2  trailing-space.jls ",
        "$FIXTURE_HASH_20260905_V2  state\0.jls",
        "\\$FIXTURE_HASH_20260905_V2  state.jls",
    )
    for line in invalid
        @test_throws ErrorException parse_gnu_sha256sum_line_20260905_v2(line)
    end
end

@testset "canonical manifest exact ordered eight-file contract" begin
    mktempdir() do root
        path = write_raw_manifest_20260905_v2(
            joinpath(root, "sha256.txt"), FIXTURE_ZERO_NAMES_20260905_V2,
        )
        parsed = parse_gnu_sha256sum_manifest_20260905_v2(
            path; expected_names=FIXTURE_ZERO_NAMES_20260905_V2,
        )
        @test collect(keys(parsed)) |> Set == Set(FIXTURE_ZERO_NAMES_20260905_V2)
    end
    for mutation in (:one_space, :three_space, :crlf, :missing_lf, :reorder, :extra, :duplicate, :binary)
        mktempdir() do root
            path = joinpath(root, "sha256.txt")
            names = collect(FIXTURE_ZERO_NAMES_20260905_V2)
            separator, ending = "  ", "\n"
            mutation == :one_space && (separator = " ")
            mutation == :three_space && (separator = "   ")
            mutation == :crlf && (ending = "\r\n")
            mutation == :missing_lf && (ending = "")
            mutation == :reorder && ((names[1], names[2]) = (names[2], names[1]))
            mutation == :extra && push!(names, "extra.dat")
            mutation == :duplicate && push!(names, names[end])
            mutation == :binary && (separator = " *")
            write_raw_manifest_20260905_v2(path, names; separator=separator, ending=ending)
            @test_throws ErrorException parse_gnu_sha256sum_manifest_20260905_v2(
                path; expected_names=FIXTURE_ZERO_NAMES_20260905_V2,
            )
        end
    end
    mktempdir() do root
        path = joinpath(root, "sha256.txt")
        write(path, repeat("x", 64 * 1024 + 1))
        @test_throws ErrorException parse_gnu_sha256sum_manifest_20260905_v2(path)
    end
end

@testset "explicit fixed-buffer SHA-256 matches standard SHA" begin
    mktempdir() do root
        bytes = repeat(Vector{UInt8}(codeunits("abc0123456789")), 10_000)
        path = joinpath(root, "fixture.bin")
        write(path, bytes)
        expected = bytes2hex(SHA.sha256(bytes))
        @test sha256_file_streaming_20260905_v2(path) == expected
        @test sha256_file_streaming_20260905_v2(path; buffer_bytes=17) == expected
    end
    source = read(joinpath(@__DIR__, "dqcp_kk_recovery_contract_20260905_v2.jl"), String)
    @test occursin("SHA.SHA2_256_CTX()", source)
    @test occursin("readbytes!(io, buffer, length(buffer))", source)
    @test !occursin(r"sha256\s*\(\s*read", source)
    @test !occursin(r"read\s*\(\s*path", source)
end

@testset "cache config is path- and deployment-digest-bound" begin
    mktempdir() do project
        analysis = joinpath(project, "dqcp_analysis")
        mkdir(analysis)
        canonical = joinpath(analysis, "clusterseu_20260905_kk_cache_sources.template.tsv")
        alternate = joinpath(analysis, "alternate_eight_rows.tsv")
        content = join(("row_$index" for index in 1:8), '\n') * "\n"
        write(canonical, content)
        write(alternate, content)
        digest = sha256_file_streaming_20260905_v2(canonical)
        deployment = joinpath(project, "deployment.sha256")
        write(deployment, "$digest  $DQCP_KK_CACHE_CONFIG_RELATIVE_20260905_V2\n")
        @test validate_bound_cache_config_20260905_v2(
            canonical, project, deployment,
        ) == digest
        # An arbitrary alternative file with the same eight-row content is not
        # accepted merely because its shape and digest happen to match.
        @test_throws ErrorException validate_bound_cache_config_20260905_v2(
            alternate, project, deployment,
        )
        write(canonical, content * "tampered\n")
        @test_throws ErrorException validate_bound_cache_config_20260905_v2(
            canonical, project, deployment,
        )
    end
end

@testset "recovery source and one-job scheduler invariants" begin
    analysis = @__DIR__
    adapter = read(joinpath(analysis, "dqcp_cached_projected_ope_20260905_v2.jl"), String)
    validator = read(joinpath(analysis, "dqcp_kk_validate_20260905_v2.jl"), String)
    common = read(joinpath(analysis, "clusterseu_20260905_kk_common_v2.sh"), String)
    slurm = read(joinpath(analysis, "clusterseu_20260905_kk_wave3_n10_v2.slurm.sh"), String)
    submitter = read(joinpath(analysis, "clusterseu_20260905_submit_kk_recovery_v2.sh"), String)
    @test occursin("expected_names=expected_names", adapter)
    @test occursin("verify_hash_and_record_identity_20260905_v2", adapter)
    @test occursin("assert_hashed_identity_unchanged_20260905_v2", adapter)
    @test occursin("verify_hashes=false", validator)
    @test occursin("recovery_provenance.csv", common)
    @test occursin("clusterseu_prod_20260905_kk_n10_cached_projected_ope_v2", slurm)
    @test occursin("#SBATCH --exclude=example-node-384-4", slurm)
    @test occursin("#SBATCH --threads-per-core=1", slurm)
    @test occursin("#SBATCH --cpus-per-task=256", slurm)
    @test occursin("--num-th=48", slurm)
    @test occursin("jobs=1 maximum_simultaneous=1", submitter)
    @test occursin("--approval-ack=\$batch_id", submitter)
    @test occursin("cache config path is outside allowlist", submitter)
    @test occursin("cache config/deployment digest mismatch", submitter)
    @test occursin("cache_config_path", common)
    @test occursin("cache_config_sha256", validator)
    @test !occursin("clusterseu_20260905_kk_wave1_n9", submitter)
    @test !occursin("clusterseu_20260905_kk_zero.slurm", submitter)
end
