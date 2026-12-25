using FuzzySphereCore, SO5DQCP, LinearAlgebra, Test

include(joinpath(@__DIR__, "..", "experiments", "n8_l2_witness.jl"))
isdefined(@__MODULE__, :DQCPFockOracle) ||
    include(joinpath(@__DIR__, "dqcp_fock_oracle.jl"))

const N8W = N8L2Witness
const N8DO = SO5DQCP

function independent_leaf_product_sign(N::Int, local_by_flavor::Vector{Int})
    factor_order = (0, 2, 1, 3)
    inversions = 0
    for a in 1:4, b in (a + 1):4
        fa, fb = factor_order[a], factor_order[b]
        for ka in 0:N-1, kb in 0:N-1
            occupied_a = ((local_by_flavor[fa + 1] >> ka) & 1) != 0
            occupied_b = ((local_by_flavor[fb + 1] >> kb) & 1) != 0
            occupied_a && occupied_b && 4ka + fa > 4kb + fb &&
                (inversions += 1)
        end
    end
    isodd(inversions) ? -1 : 1
end

function independent_bilinear(mask::Int, source::Int, target::Int)
    source_bit = 1 << source
    target_bit = 1 << target
    ((mask & source_bit) == 0 || (mask & target_bit) != 0) &&
        return mask, 0
    sign = 1
    isodd(count_ones(mask & (source_bit - 1))) && (sign = -sign)
    after_annihilation = mask & ~source_bit
    isodd(count_ones(after_annihilation & (target_bit - 1))) && (sign = -sign)
    after_annihilation | target_bit, sign
end

function local_flavor_masks(N::Int, global_mask::Int)
    local_masks = zeros(Int, 4)
    for flavor in 0:3, k in 0:N-1
        ((global_mask >> (4k + flavor)) & 1) != 0 &&
            (local_masks[flavor + 1] |= 1 << k)
    end
    local_masks
end

function leaf_product_global(N::Int, local_masks::Vector{Int})
    SO5DQCP.leaf_product_global(
        N, local_masks[1], local_masks[3], local_masks[2], local_masks[4])
end

@testset "DQCP exact-L to raw Fock M=0 L² witness, N≤4" begin
    # These small sectors overlap the existing exact-L/Fock oracle coverage.
    # The test builds one complex vector per sector, never a many-state lift.
    cases = ((2, 0), (2, 2), (3, 0), (3, 2),
             (4, 0), (4, 2), (4, 4), (4, 6))

    for (N, two_L) in cases
        sector = N8DO.build_sector(N; two_L, q1=0, q2=0)
        x = ComplexF64[
            sin(0.17 * i + 0.3) + im * cos(0.11 * i - 0.2)
            for i in 1:sector.dim
        ]

        raw = N8W.lift_m0(sector, x)
        oracle_masks, oracle_isometry = DQCPFockOracle.isometry(sector; M=0)
        expected_raw = oracle_isometry * x
        oracle_mask_set = Set(oracle_masks)
        physical_basis = DQCPFockOracle.fock_basis(N, 2N, 0, sector.q1, sector.q2)
        physical_mask_set = Set(physical_basis)
        expected_by_mask = Dict(mask => expected_raw[i]
                                for (i, mask) in enumerate(oracle_masks))
        actual_raw = ComplexF64[get(raw.amplitudes, mask, 0.0 + 0im)
                                for mask in physical_basis]
        expected_full = ComplexF64[get(expected_by_mask, mask, 0.0 + 0im)
                                   for mask in physical_basis]
        oracle_outside_norm = sqrt(sum(abs2,
            (amplitude for (mask, amplitude) in raw.amplitudes
             if !(mask in oracle_mask_set)); init=0.0))
        outside_oracle_count = count(mask -> !(mask in oracle_mask_set),
                                     keys(raw.amplitudes))
        @info "raw occupation oracle support comparison" N two_L oracle_outside_norm outside_oracle_count

        @test raw.N == N
        @test raw.q1 == sector.q1
        @test raw.q2 == sector.q2
        @test raw.two_M == 0
        @test all(mask -> mask in physical_mask_set, oracle_masks)
        @test all(mask -> mask in physical_mask_set, keys(raw.amplitudes))
        @test oracle_outside_norm <= 2e-10
        @test norm(actual_raw - expected_full) < 2e-10
        @test isapprox(norm(actual_raw), norm(x); atol=2e-10, rtol=1e-10)

        # The oracle's literal occupation-basis raising matrix is a separate
        # small-system reference for both the streamed L+ and L+†L+ actions.
        basis_m0 = DQCPFockOracle.fock_basis(N, 2N, 0, 0, 0)
        basis_m1 = DQCPFockOracle.fock_basis(N, 2N, 2, 0, 0)
        dense_m0 = ComplexF64[raw[mask] for mask in basis_m0]
        raising = DQCPFockOracle.raising(N, basis_m0, basis_m1)

        raised = N8W.apply_lplus(raw)
        expected_raised = raising * dense_m0
        actual_raised = ComplexF64[raised[mask] for mask in basis_m1]
        @test raised.two_M == 2
        @test norm(actual_raised - expected_raised) < 2e-10

        actual_l2 = N8W.apply_l2_m0(raw)
        expected_l2 = raising' * expected_raised
        actual_l2_dense = ComplexF64[actual_l2[mask] for mask in basis_m0]
        ell = two_L ÷ 2
        @test norm(actual_l2_dense - expected_l2) < 3e-10
        @test norm(expected_l2 - ell * (ell + 1) * dense_m0) < 3e-10
        dense_raw_residual = norm(expected_l2 - ell * (ell + 1) * dense_m0) / norm(dense_m0)

        report = N8W.measure_l2_witness(sector, x)
        @test report.status == :passed
        @test report.expected_l2 == ell * (ell + 1)
        @test isapprox(report.raw_norm, norm(x); atol=2e-10, rtol=1e-10)
        @test report.normalized_residual < 5e-10

        factor = N8W.measure_factorized_l2_witness(sector, x)
        @test factor.status == :estimate_within_tolerance
        @test factor.channel_set_complete
        @test factor.expected_l2 == ell * (ell + 1)
        @test factor.measured_l2 === missing
        @test factor.normalized_residual_bound_estimate < 5e-7
        @test dense_raw_residual <= factor.normalized_residual_bound_estimate
        @test factor.cg_magnetic_families > 0
        @test factor.leaf_mask_partition_verified
        @test factor.channel_multiplicity_checks == 4 * factor.exact_channel_count
        @test !isempty(factor.source_sha256.witness)
        @test !isempty(factor.source_sha256.leaf_product_global)

        if N == 2 && two_L in (0, 2)
            space = N8W.measure_factorized_l2_space(
                N; two_L, q1=sector.q1, q2=sector.q2)
            @test !space.explicit_vector_provided
            @test space.input_norm == 1.0
            @test space.measured_l2 === missing
            @test !space.production_mapping_verified
            @test space.construction_scope ==
                  "Tower_plus_four_channels_only_no_transition_tables"
            for field in (
                :status, :failures, :isometry_gram_defect_estimate,
                :normalized_residual_bound_estimate,
                :unnormalized_l2_residual_bound_estimate,
                :leaf_gram_defect, :leaf_lplus_defect, :leaf_lminus_defect,
                :cg13_gram_defect, :cg24_gram_defect, :cg_outer_gram_defect,
                :total_lplus_defect_bound, :total_lminus_defect_bound,
                :exact_channel_count, :expected_channel_count,
                :channel_set_complete, :coordinate_dimension,
                :channel_multiplicity_checks,
                :leaf_raw_masks, :leaf_matrix_entries, :cg_magnetic_families,
                :cg_matrix_entries, :total_action_candidate_terms,
                :source_sha256)
                @test getproperty(space, field) == getproperty(factor, field)
            end
        end

        @test_throws ArgumentError N8W.apply_l2_m0(raised)
    end
end

@testset "leaf product mode order and bilinear signs with arbitrary spectators" begin
    mode_order_ok = true
    independent_sign_ok = true
    bilinear_zero_pattern_ok = true
    bilinear_target_state_ok = true
    bilinear_intertwining_sign_ok = true
    for N in 2:4, global_mask in 0:((1 << (4N)) - 1)
        local_masks = local_flavor_masks(N, global_mask)
        mapped_mask, mapped_sign = leaf_product_global(N, local_masks)
        mode_order_ok &= mapped_mask == global_mask
        independent_sign_ok &= mapped_sign ==
            independent_leaf_product_sign(N, local_masks)
        for flavor in 0:3, k in 0:N-2
            source = 4k + flavor
            target = 4(k + 1) + flavor
            global_target, global_action_sign =
                independent_bilinear(global_mask, source, target)
            local_target, local_action_sign =
                independent_bilinear(local_masks[flavor + 1], k, k + 1)
            bilinear_zero_pattern_ok &=
                (global_action_sign == 0) == (local_action_sign == 0)
            global_action_sign == 0 && continue

            updated_local = copy(local_masks)
            updated_local[flavor + 1] = local_target
            mapped_target, target_map_sign = leaf_product_global(N, updated_local)
            bilinear_target_state_ok &= global_target == mapped_target
            bilinear_intertwining_sign_ok &=
                global_action_sign * mapped_sign == local_action_sign * target_map_sign
        end
    end
    @test mode_order_ok
    @test independent_sign_ok
    @test bilinear_zero_pattern_ok
    @test bilinear_target_state_ok
    @test bilinear_intertwining_sign_ok
end

@testset "factorized L2 rejects an incomplete or duplicated local mask partition" begin
    tower = N8DO.Tower(3)
    all_blocks = N8W._validated_occupation_blocks(tower, 3)
    @test sum(length(masks) for blocks_n in all_blocks for masks in values(blocks_n)) ==
          (1 << 3)

    block = N8DO.blocks(tower, 1)
    two_M = first(keys(block))
    original = copy(block[two_M])

    block[two_M] = vcat(original, first(original))
    @test_throws ErrorException N8W._validated_occupation_blocks(tower, 3)
    block[two_M] = original

    block[two_M] = original[1:end-1]
    @test_throws ErrorException N8W._validated_occupation_blocks(tower, 3)
    block[two_M] = original

    extra_mask = first([mask for mask in 0:((1 << 3) - 1) if !(mask in original)])
    block[two_M] = vcat(original, extra_mask)
    @test_throws ErrorException N8W._validated_occupation_blocks(tower, 3)
    block[two_M] = original

    delete!(block, two_M)
    @test_throws ErrorException N8W._validated_occupation_blocks(tower, 3)
    block[two_M] = original

    extra_M = maximum(keys(block)) + 2
    block[extra_M] = Int[]
    @test_throws ErrorException N8W._validated_occupation_blocks(tower, 3)
    delete!(block, extra_M)
end

@testset "factorized L2 rejects channel multiplicities outside complete leaf bundles" begin
    tower = N8DO.Tower(2)
    channels, _ = N8DO.four_channels(tower, 0, 0, 0)
    leaf = N8W._local_factor_metrics(tower, 2;
        max_leaf_entries=2_000_000, max_action_terms=2_000_000)
    @test N8W._validate_channel_multiplicities(channels, leaf.leaf_multiplicities) ==
          4 * length(channels)

    c = first(channels)
    bad_channels = copy(channels)
    bad_channels[1] = N8DO.FourChannel(
        c.n1, c.n3, c.n2, c.n4,
        c.two_J1, c.two_J3, c.two_J2, c.two_J4, c.two_J13, c.two_J24,
        c.m1 + 1, c.m3, c.m2, c.m4, c.offset)
    @test_throws ErrorException N8W._validate_channel_multiplicities(
        bad_channels, leaf.leaf_multiplicities)
end

@testset "factorized L2 estimate rejects a broken leaf map" begin
    sector = N8DO.build_sector(3; two_L=2, q1=0, q2=0)
    x = ComplexF64[sin(0.2 * i) + im * cos(0.3 * i) for i in 1:sector.dim]
    tower = sector.transition_sector.tower
    c = first(sector.channels)
    U = N8DO.leaf_states(tower, c.n1, c.two_J1, c.two_J1)
    original = copy(U)
    U[1, 1] += 1e-3
    broken = try
        N8W.measure_factorized_l2_witness(sector, x)
    finally
        copyto!(U, original)
    end
    @test broken.status == :estimate_exceeds_tolerance
    @test broken.isometry_gram_defect_estimate > broken.isometry_tolerance
end

@testset "factorized L2 estimate fails closed at its work budget" begin
    sector = N8DO.build_sector(2; two_L=0, q1=0, q2=0)
    x = ones(ComplexF64, sector.dim)
    @test_throws ArgumentError N8W.measure_factorized_l2_witness(
        sector, x; max_cg_entries=1)
end
