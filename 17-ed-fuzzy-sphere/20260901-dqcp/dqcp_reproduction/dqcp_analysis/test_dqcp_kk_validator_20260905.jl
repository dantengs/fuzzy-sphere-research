#!/usr/bin/env julia

using Test
using Serialization

include(joinpath(@__DIR__, "dqcp_kk_validate_20260905.jl"))

function write_fixture_csv(path, rows)
    columns = propertynames(first(rows))
    open(path, "w") do io
        println(io, join(columns, ','))
        for row in rows
            println(io, join((getproperty(row, column) for column in columns), ','))
        end
    end
end

function k2_fixture_rows(; classified=false)
    data = (
        ("singlet_1", [0.05, 0.10, 0.30]),
        ("vector_5", [0.20, 0.40]),
        ("tensor_14", [0.20, 0.40]),
    )
    rows = NamedTuple[]
    for (channel, values) in data, (index, value) in enumerate(values)
        base = (
            model_id=DQCP_KK_MODEL_ID_20260905, channel=channel,
            mode_index=index, k2=value, below_threshold=value <= 0.25,
        )
        push!(rows, classified ? merge(base, (
            classification=value <= 0.25 ? "primary_supported" : "descendant_dominated",
        )) : base)
    end
    return rows
end

function sensitivity_fixture_rows(nm)
    values = Dict(
        "singlet_1" => [0.05, 0.10, 0.30],
        "vector_5" => [0.20, 0.40],
        "tensor_14" => [0.20, 0.40],
    )
    rows = NamedTuple[]
    for channel in ("singlet_1", "vector_5", "tensor_14")
        counts = [count(value -> value <= threshold, values[channel]) for threshold in KK_THRESHOLDS_20260905]
        for (threshold, count_below) in zip(KK_THRESHOLDS_20260905, counts)
            push!(rows, (
                model_id=DQCP_KK_MODEL_ID_20260905, nm=nm, channel=channel,
                threshold=threshold, count_below=count_below,
                required_primary_count=KK_CHANNEL_REQUIREMENTS_20260905[channel],
                baseline=threshold == 0.25,
                threshold_sensitive=length(unique(counts)) > 1,
                closure_margin=0.5, closure_status="retained_target_window_positive",
            ))
        end
    end
    return rows
end

function generator_fixture_rows()
    return [(
        model_id=DQCP_KK_MODEL_ID_20260905, candidate_index=index,
        candidate_name=name, fitted_coefficient=coefficient,
    ) for (index, (name, coefficient)) in enumerate((("density_squared", 0.4), ("symplectic_pair_squared", -0.3)))]
end

function summary_fixture_row(nm)
    return (
        model_id=DQCP_KK_MODEL_ID_20260905, nm=nm, delta_s=1.4,
        generator_fit_accepted=true, generator_holdout_gate=true,
        generator_nonregression_gate=true, generator_condition_gate=true,
        generator_fit_condition=12.0, generator_fit_calibration_residual=1e-12,
        generator_fit_imaginary_fraction=1e-12, max_h_residual=1e-8,
        status=nm == 9 ? "dqcp_generator_fit_passed_pending_ope" :
            "dqcp_cached_generator_and_projection_validated",
    )
end

function projected_fixture_row(nm; cache_index_sha="")
    base = (
        model_id=DQCP_KK_MODEL_ID_20260905, nm=nm,
        status=nm == 9 ? "dqcp_projected_ope_validated" : "dqcp_cached_projected_ope_validated",
        normalization="paper_unit_2pt", k2_threshold=0.25,
        f_phi_phi_s_projected=1.0, f_phi_phi_j_projected=1.0,
        f_phi_phi_t_projected=1.0, f_phi_phi_stress_projected=1.0,
        f_phi_phi_tprime_projected=1.0, f_phi_phi_tprime_projected_back=1.0,
        max_projection_norm_error=1e-12,
        max_projection_orthogonality_error=1e-12,
        max_k2_subspace_residual=1e-12,
        tprime_transform_relative_error=1e-12,
        max_ope_conjugacy_error=1e-12,
        max_direct_transform_relative_error=1e-12,
        signed_normalization_real=1.0, signed_normalization_imag=0.0,
        signed_s_amplitude_real=-0.5, signed_s_amplitude_imag=0.1,
        signed_j_amplitude_real=0.4, signed_j_amplitude_imag=-0.1,
        signed_t_amplitude_real=-0.3, signed_t_amplitude_imag=0.2,
        signed_tprime_amplitude_real=0.2, signed_tprime_amplitude_imag=-0.2,
        max_h_residual=1e-8,
    )
    return nm == 9 ? base : merge(base, (
        cache_index_sha256=cache_index_sha,
        max_k2_hermiticity_error=1e-14,
        minimum_k2_eigenvalue=0.0,
    ))
end

function projection_fixture(nm; tensor_modes=2, duplicate_singlet=false)
    mode(index) = (
        mode_index=index, energy=1.0 + index, energy_variance=0.01,
        k2=0.1, raw_state_indices=[1, 2],
        coefficients=ComplexF64[inv(sqrt(2)), index == 1 ? inv(sqrt(2)) : -inv(sqrt(2))],
    )
    singlet_modes = [
        mode(1),
        duplicate_singlet ? merge(mode(1), (mode_index=2,)) : mode(2),
    ]
    return (
        schema_version=1, model_id=DQCP_KK_MODEL_ID_20260905, nm=nm,
        scalar_wigner_eckart_factor=3.0,
        channels=(singlet=singlet_modes, vector=[mode(1)],
            tensor=[mode(index) for index in 1:tensor_modes]),
    )
end

function make_n9_fixture(root; duplicate_singlet=false)
    write_fixture_csv(joinpath(root, "summary.csv"), [summary_fixture_row(9)])
    write_fixture_csv(joinpath(root, "k2_spectrum.csv"), k2_fixture_rows())
    write_fixture_csv(joinpath(root, "k2_sensitivity.csv"), sensitivity_fixture_rows(9))
    write_fixture_csv(joinpath(root, "generator_coefficients.csv"), generator_fixture_rows())
    names = (
        "q00_P+_W+++_Ry+", "q00_P+_W+++_Ry-",
        "q11_P-_X-_Ry+", "q11_P-_X-_Ry-",
        "q11_P+_X+_Ry+", "q11_P+_X+_Ry-",
    )
    sectors = [(
        model_id=DQCP_KK_MODEL_ID_20260905, sector=name,
        basis_dimension=100, state_count=24, ncv=80, h_nnz=1000,
        l2_nnz=500, c2_nnz=500, max_h_residual=1e-8, seconds=1.0,
    ) for name in names]
    write_fixture_csv(joinpath(root, "sector_diagnostics.csv"), sectors)
    open(
        io -> serialize(io, projection_fixture(9; duplicate_singlet=duplicate_singlet)),
        joinpath(root, "projection_coefficients.jls"), "w",
    )
    write_fixture_csv(joinpath(root, "projected_ope.csv"), [projected_fixture_row(9)])
    return root
end

function cache_role(kind, index)
    kind == "zero" && return Dict(1 => "singlet_source", 2 => "singlet_target", 13 => "phi00")[index]
    return Dict(1 => "tensor_source", 2 => "tensor_target_current", 3 => "indexed_unused_initial_scope",
        4 => "indexed_unused_initial_scope", 5 => "indexed_unused_initial_scope",
        6 => "indexed_unused_initial_scope", 7 => "phi_source", 8 => "phi_target")[index]
end

function make_n10_fixture(root; tensor_modes=2)
    index_rows = NamedTuple[]
    diagnostics = NamedTuple[]
    for (kind, indices) in (("zero", (1, 2, 13)), ("weight11", 1:8)), index in indices
        cache_root = joinpath(root, "source_$(kind)_$index")
        mkdir(cache_root)
        state_file, metadata_file = "state_$index.jls", "metadata_$index.jls"
        write(joinpath(cache_root, state_file), "state-$kind-$index")
        write(joinpath(cache_root, metadata_file), "meta-$kind-$index")
        state_hash = sha256_file_20260905(joinpath(cache_root, state_file))
        metadata_hash = sha256_file_20260905(joinpath(cache_root, metadata_file))
        role = cache_role(kind, index)
        push!(index_rows, (
            schema_version=1, model_id=DQCP_KK_MODEL_ID_20260905, nm=10,
            cache_kind=kind, sector_index=index, role=role, root=cache_root,
            state_file=state_file, state_sha256=state_hash,
            metadata_file=metadata_file, metadata_sha256=metadata_hash,
        ))
        push!(diagnostics, (
            model_id=DQCP_KK_MODEL_ID_20260905, nm=10, cache_kind=kind,
            sector_index=index, role=role, root=cache_root, state_file=state_file,
            state_sha256=state_hash, metadata_file=metadata_file,
            metadata_sha256=metadata_hash, basis_dim=100, state_count=50,
            max_h_residual=1e-8, max_state_norm_error=1e-12,
            payload_status="hash_schema_state_identity_validated",
        ))
    end
    index_path = joinpath(root, "cache_index.tsv")
    open(index_path, "w") do io
        println(io, join(DQCP_CACHE_INDEX_COLUMNS_20260905, '\t'))
        for row in index_rows
            println(io, join((getproperty(row, Symbol(name)) for name in DQCP_CACHE_INDEX_COLUMNS_20260905), '\t'))
        end
    end
    write_fixture_csv(joinpath(root, "summary.csv"), [summary_fixture_row(10)])
    write_fixture_csv(joinpath(root, "k2_spectrum.csv"), k2_fixture_rows(; classified=true))
    write_fixture_csv(joinpath(root, "k2_sensitivity.csv"), sensitivity_fixture_rows(10))
    write_fixture_csv(joinpath(root, "generator_coefficients.csv"), generator_fixture_rows())
    write_fixture_csv(joinpath(root, "cache_validation.csv"), diagnostics)
    write_fixture_csv(joinpath(root, "sector_diagnostics.csv"), diagnostics)
    open(io -> serialize(io, projection_fixture(10; tensor_modes=tensor_modes)),
        joinpath(root, "projection_coefficients.jls"), "w")
    write_fixture_csv(joinpath(root, "projected_ope.csv"), [
        projected_fixture_row(10; cache_index_sha=sha256_file_20260905(index_path)),
    ])
    return root
end

function make_zero_fixture(root, sector_index; bad_norm=false, bad_metadata_nm=false)
    basis_dim = 50
    levels = [begin
        state = zeros(Float64, basis_dim)
        state[index] = bad_norm && index == 50 ? 1.01 : 1.0
        (
            state_index=index, energy=Float64(index), ell=0, l2=0.0, c2=0.0,
            h_residual=index * 1e-9, state=state,
        )
    end for index in 1:50]
    payload = (
        schema_version=1, model_id=DQCP_KK_MODEL_ID_20260905, cache_kind="zero",
        nm=10, nf=4, ne=20, u0=1.0, v0=-0.9437,
        sector_index=sector_index, sector=zero_sector_labels_20260905(sector_index),
        basis_dim=basis_dim, state_count=50, levels=levels,
        max_h_residual=5e-8, max_state_norm_error=0.0,
    )
    state_name = "zero_sector_$(lpad(sector_index, 2, '0'))_states.jls"
    open(io -> serialize(io, payload), joinpath(root, state_name), "w")
    labels = zero_sector_labels_20260905(sector_index)
    metadata = (
        schema_version=1, model_id=DQCP_KK_MODEL_ID_20260905,
        nm=bad_metadata_nm ? 9 : 10, nf=4, ne=20, u0=1.0, v0=-0.9437,
        sector_index=sector_index, particle_hole=labels.particle_hole,
        cartan_x1=labels.cartan_x1, cartan_x2=labels.cartan_x2,
        exchange_x=labels.exchange_x, rotation_y=labels.rotation_y,
        basis_dim=basis_dim, state_count=50, max_h_residual=5e-8,
        max_state_norm_error=0.0, states_file=state_name,
    )
    write_fixture_csv(
        joinpath(root, "zero_sector_$(lpad(sector_index, 2, '0')).csv"), [metadata],
    )
    return root
end

@testset "complete N9 and N10 fixtures pass" begin
    mktempdir() do root
        make_n9_fixture(root)
        @test validate_n9_20260905(root) === nothing
    end
    mktempdir() do root
        make_n10_fixture(root)
        @test validate_n10_cached_20260905(root) === nothing
    end
end

@testset "truncated single-byte and missing-channel tables fail closed" begin
    mktempdir() do root
        make_n9_fixture(root)
        write(joinpath(root, "generator_coefficients.csv"), "x")
        @test_throws ErrorException validate_n9_20260905(root)
    end
    mktempdir() do root
        make_n9_fixture(root)
        path = joinpath(root, "k2_sensitivity.csv")
        write(path, "model_id,nm,channel,threshold,count_below\nmodel,9,singlet_1,0.125\n")
        @test_throws ErrorException validate_n9_20260905(root)
    end
    mktempdir() do root
        make_n9_fixture(root)
        rows = filter(row -> row.channel != "tensor_14", k2_fixture_rows())
        write_fixture_csv(joinpath(root, "k2_spectrum.csv"), rows)
        @test_throws ErrorException validate_n9_20260905(root)
    end
end

@testset "projection and summary gates fail closed" begin
    mktempdir() do root
        make_n10_fixture(root; tensor_modes=1)
        @test_throws ErrorException validate_n10_cached_20260905(root)
    end
    mktempdir() do root
        make_n9_fixture(root)
        write_fixture_csv(joinpath(root, "summary.csv"), [merge(summary_fixture_row(9), (generator_holdout_gate=false,))])
        @test_throws ErrorException validate_n9_20260905(root)
    end
    mktempdir() do root
        make_n9_fixture(root; duplicate_singlet=true)
        @test_throws ErrorException validate_n9_20260905(root)
    end
end

@testset "zero cache recomputes norms and validates full metadata identity" begin
    mktempdir() do root
        make_zero_fixture(root, 13)
        @test validate_zero_20260905(root, 13) === nothing
    end
    mktempdir() do root
        make_zero_fixture(root, 13; bad_norm=true)
        @test_throws ErrorException validate_zero_20260905(root, 13)
    end
    mktempdir() do root
        make_zero_fixture(root, 13; bad_metadata_nm=true)
        @test_throws ErrorException validate_zero_20260905(root, 13)
    end
end

@testset "K2 and cache provenance inconsistencies fail closed" begin
    mktempdir() do root
        make_n9_fixture(root)
        rows = k2_fixture_rows()
        rows[1] = merge(rows[1], (below_threshold=false,))
        write_fixture_csv(joinpath(root, "k2_spectrum.csv"), rows)
        @test_throws ErrorException validate_n9_20260905(root)
    end
    mktempdir() do root
        make_n10_fixture(root)
        path = joinpath(root, "cache_validation.csv")
        rows = read_csv_rows_20260905(path)
        header = collect(keys(first(rows)))
        # A table may not claim a hash different from the hash-bound cache index.
        rows[1][:state_sha256] = repeat("0", 64)
        open(path, "w") do io
            println(io, join(header, ','))
            for row in rows
                println(io, join((row[field] for field in header), ','))
            end
        end
        @test_throws ErrorException validate_n10_cached_20260905(root)
    end
end
