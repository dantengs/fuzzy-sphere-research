#!/usr/bin/env julia

using Test
using LinearAlgebra

include(joinpath(@__DIR__, "dqcp_kk_cache_contract_20260905.jl"))

@testset "sector mapping" begin
    @test zero_basis_labels_20260905(1) == [1, 1, 1, 1, 1]
    @test zero_basis_labels_20260905(2) == [1, 1, 1, 1, -1]
    @test zero_basis_labels_20260905(13) == [-1, 1, 1, -1, 1]
    @test weight11_basis_labels_20260905(1) == [1, 1, 1]
    @test weight11_basis_labels_20260905(2) == [1, 1, -1]
    @test weight11_basis_labels_20260905(7) == [-1, -1, 1]
    @test weight11_basis_labels_20260905(8) == [-1, -1, -1]
    @test_throws ErrorException zero_sector_labels_20260905(21)
end

@testset "cache index schema and hashes" begin
    mktempdir() do root
        rows = NamedTuple[]
        for (kind, indices) in (("zero", (1, 2, 13)), ("weight11", 1:8))
            for index in indices
                cache_root = joinpath(root, "$(kind)_$index")
                mkdir(cache_root)
                state_file = "state_$index.jls"
                metadata_file = "metadata_$index.dat"
                write(joinpath(cache_root, state_file), "state-$kind-$index")
                write(joinpath(cache_root, metadata_file), "metadata-$kind-$index")
                push!(rows, (
                    schema_version=1, model_id=DQCP_KK_MODEL_ID_20260905, nm=10,
                    cache_kind=kind, sector_index=index, role="fixture", root=cache_root,
                    state_file=state_file,
                    state_sha256=sha256_file_20260905(joinpath(cache_root, state_file)),
                    metadata_file=metadata_file,
                    metadata_sha256=sha256_file_20260905(joinpath(cache_root, metadata_file)),
                ))
            end
        end
        index_path = joinpath(root, "index.tsv")
        open(index_path, "w") do io
            println(io, join(DQCP_CACHE_INDEX_COLUMNS_20260905, '\t'))
            for row in rows
                println(io, join((getproperty(row, Symbol(name)) for name in DQCP_CACHE_INDEX_COLUMNS_20260905), '\t'))
            end
        end
        parsed = read_cache_index_20260905(index_path)
        @test length(parsed) == 11
        @test cache_record_20260905(parsed, "zero", 13).sector_index == 13
        write(joinpath(rows[1].root, rows[1].state_file), "tampered")
        @test_throws ErrorException read_cache_index_20260905(index_path)
    end
end

@testset "K hermiticity positivity and scalar convention" begin
    lambda = ComplexF64[1 + im 2 - im; -0.5im 3]
    audited = scalar_kk_matrix_20260905(lambda)
    @test audited.wigner_eckart_factor == 3.0
    @test audited.hermiticity_error <= 1e-12
    @test audited.minimum_eigenvalue >= -1e-12
    @test audited.matrix ≈ 3lambda' * lambda
    @test kk_wigner_eckart_factor_20260905(0) == 3.0
    @test_throws ErrorException kk_wigner_eckart_factor_20260905(1)
end

@testset "phase sign preservation and transformed contraction" begin
    states = [ComplexF64[1, 0], ComplexF64[0, 1]]
    coefficients = ComplexF64[1 / sqrt(2), -im / sqrt(2)]
    combined = signed_linear_combination_20260905(states, coefficients)
    @test combined[1] ≈ 1 / sqrt(2)
    @test combined[2] ≈ -im / sqrt(2)
    @test combined[2] != abs2(coefficients[2])

    left = ComplexF64[1 / sqrt(2), im / sqrt(2)]
    right = ComplexF64[0.6, -0.8]
    operator = ComplexF64[1 im; -im 2]
    direct = signed_linear_combination_20260905(states, left)' * operator *
        signed_linear_combination_20260905(states, right)
    transformed = transformed_bilinear_20260905(left, operator, right)
    @test relative_agreement_20260905(direct, transformed) <= 1e-14
end

@testset "unique roots" begin
    mktempdir() do parent
        accepted = joinpath(parent, "clusterseu_prod_fixture")
        @test direct_child_root_20260905(parent, accepted) == abspath(accepted)
        @test_throws ErrorException direct_child_root_20260905(parent, joinpath(parent, "nested", "clusterseu_prod_bad"))
        @test_throws ErrorException direct_child_root_20260905(parent, joinpath(parent, "bad_name"))
        mkdir(accepted)
        @test_throws ErrorException direct_child_root_20260905(parent, accepted)
    end
end

@testset "production sources are structurally cache-only" begin
    adapter = read(joinpath(@__DIR__, "dqcp_cached_projected_ope_20260905.jl"), String)
    @test !occursin("GetEigensystem(", adapter)
    @test !occursin("diagonalize_sector(", adapter)
    @test occursin("open(deserialize, record.state_path)", adapter)
    @test occursin("open(deserialize, record.metadata_path)", adapter)
    zero_worker = read(joinpath(@__DIR__, "dqcp_zero_state_cache_20260905.jl"), String)
    @test occursin("maximum(h_residuals) <= 5e-7", zero_worker)
    @test occursin("result.nm == 10", zero_worker)

    n9_wrapper = read(joinpath(@__DIR__, "dqcp_n9_projected_ope_wrapper_20260905.jl"), String)
    @test length(collect(eachmatch(r"run\(opt; return_context=true\)", n9_wrapper))) == 1
    @test length(collect(eachmatch(r"diagonalize_sector\(", n9_wrapper))) == 1
    @test !occursin("compute_projected_ope(", n9_wrapper)
    @test occursin("projection_coefficients.jls", n9_wrapper)
    @test occursin("max_direct_transform_relative_error", n9_wrapper)
end

@testset "five-job scheduler contract" begin
    analysis = @__DIR__
    n9 = read(joinpath(analysis, "clusterseu_20260905_kk_wave1_n9.slurm.sh"), String)
    zero = read(joinpath(analysis, "clusterseu_20260905_kk_zero.slurm.sh"), String)
    n10 = read(joinpath(analysis, "clusterseu_20260905_kk_wave3_n10.slurm.sh"), String)
    submitter = read(joinpath(analysis, "clusterseu_20260905_submit_kk_batch.sh"), String)
    for template in (n9, zero, n10)
        @test occursin("#SBATCH --exclude=example-node-384-4", template)
        @test occursin("#SBATCH --threads-per-core=1", template)
        @test occursin("#SBATCH --cpus-per-task=256", template)
        @test occursin("--num-th=48", template)
    end
    @test occursin("--target-states=40", n9)
    @test occursin("#SBATCH --mem=300G", n9)
    @test occursin("#SBATCH --mem=260G", zero)
    @test occursin("#SBATCH --mem=320G", n10)
    @test occursin("#SBATCH --time=24:00:00", n10)
    @test occursin("--mode=plan|--mode=test-only|--mode=submit", submitter)
    @test occursin("afterok:\$id_z1,afterany:\$id_n9", submitter)
    @test occursin("afterok:\$id_z1:\$id_z2:\$id_z13", submitter)
    @test occursin("maximum_simultaneous=2", submitter)
    @test occursin("real submission requires --approval-ack", submitter)
    @test length(collect(eachmatch(r"submit_one [123] ", submitter))) == 5
end
