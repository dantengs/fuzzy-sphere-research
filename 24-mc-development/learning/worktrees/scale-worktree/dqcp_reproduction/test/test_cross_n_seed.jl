using Test
using LinearAlgebra
using Random
using Printf
using FuzzifiED

include(joinpath(@__DIR__, "..", "o5_run", "o5_vector_scan.jl"))
include(joinpath(@__DIR__, "..", "o5_run", "o5_cross_n_seed.jl"))
using .O5CrossNSeed

const TEST_U1 = 0.197
const TEST_H1 = -0.0985

function ground_sector(nm; num_th=min(Threads.nthreads(), 8))
    workspace = build_workspace(
        nm; sector_mode=:highest, materialize_sectors=false, num_th=num_th
    )
    block = only(filter(b -> b.key == (0, 0, 0), workspace.sector_blocks))
    sector = only(filter(s -> s.ry == 1, block.sectors))
    cfs = Confs(
        workspace.no,
        [workspace.ne, 0, block.q1, block.q2, block.parity],
        workspace.qnd;
        num_th=num_th,
        disp_std=false,
    )
    basis = make_basis(workspace, cfs, sector)
    h_terms = SimplifyTerms(
        workspace.density_terms - TEST_U1 * workspace.gradient_terms +
        TEST_H1 * workspace.field_terms
    )
    hmat = OpMat(Operator(basis, h_terms); num_th=num_th, disp_std=false)
    energies, states = safe_get_eigensystem(
        hmat, 1;
        tol=1e-11,
        ncv=min(24, basis.dim),
        num_th=num_th,
        disp_std=false,
    )
    return (
        workspace=workspace,
        block=block,
        sector=sector,
        cfs=cfs,
        basis=basis,
        hmat=hmat,
        energy=real(only(energies)),
        state=states[:, 1],
    )
end

function rayleigh(hmat, state)
    return real(dot(state, hmat * state))
end

@testset "O(5) cross-N seed" begin
    source = ground_sector(4)
    target = ground_sector(6)

    @test source.workspace.ne == 4
    @test target.workspace.ne == 6
    @test target.workspace.ne - source.workspace.ne == 2

    target_secd = [
        target.workspace.ne, 0, target.block.q1, target.block.q2,
        target.block.parity,
    ]

    seed_plus, diag_plus = embed_state_n_to_nplus2(
        source.basis,
        source.state,
        target.basis;
        nf=source.workspace.nf,
        relative_sign=1,
        output_type=Float64,
        target_secd=target_secd,
        target_qnd=target.workspace.qnd,
    )
    seed_minus, diag_minus = embed_state_n_to_nplus2(
        source.basis,
        source.state,
        target.basis;
        nf=source.workspace.nf,
        relative_sign=-1,
        output_type=Float64,
        target_secd=target_secd,
        target_qnd=target.workspace.qnd,
    )

    scalar_seed, scalar_diag = embed_state_n_to_nplus2(
        source.basis,
        source.state,
        target.basis;
        nf=source.workspace.nf,
        channels=[PairChannel(6, 6, 1)],
        output_type=Float64,
        target_secd=target_secd,
        target_qnd=target.workspace.qnd,
    )

    @test length(seed_plus) == target.basis.dim
    @test eltype(seed_plus) == Float64
    @test norm(seed_plus) ≈ 1 atol=2e-13
    @test norm(seed_minus) ≈ 1 atol=2e-13
    @test norm(scalar_seed) ≈ 1 atol=2e-13
    @test diag_plus.target_nm == diag_plus.source_nm + 2
    @test diag_plus.normalized_norm ≈ 1 atol=2e-13
    @test diag_plus.attempted > 0
    # No generated configuration was missing from the target diagonal block.
    @test diag_plus.absent_from_target_sector == 0
    @test diag_plus.occupation_info.p_vector + diag_plus.occupation_info.p_singlet ≈ 1

    overlap_plus = abs(dot(target.state, seed_plus))
    overlap_minus = abs(dot(target.state, seed_minus))
    overlap_scalar = abs(dot(target.state, scalar_seed))
    energy_plus = rayleigh(target.hmat, seed_plus)
    energy_minus = rayleigh(target.hmat, seed_minus)
    energy_scalar = rayleigh(target.hmat, scalar_seed)

    rng = MersenneTwister(20260829)
    random_seed = randn(rng, target.basis.dim)
    normalize!(random_seed)
    overlap_random = abs(dot(target.state, random_seed))
    energy_random = rayleigh(target.hmat, random_seed)

    best_overlap = max(overlap_plus, overlap_minus)
    @test best_overlap > overlap_random
    @test best_overlap > 1e-4

    # Projecting the same embedded state into the opposite Ry sector must
    # vanish.  This independently checks the off-diagonal symmetry rather
    # than merely checking membership of the diagonal configuration block.
    opposite_sector = only(filter(s -> s.ry == -1, target.block.sectors))
    opposite_basis = make_basis(target.workspace, target.cfs, opposite_sector)
    _, opposite_diag = embed_state_n_to_nplus2(
        source.basis,
        source.state,
        opposite_basis;
        nf=source.workspace.nf,
        output_type=Float64,
        target_secd=target_secd,
        target_qnd=target.workspace.qnd,
    )
    @test opposite_diag.projected_norm_before_normalization <
          1e-10 * diag_plus.projected_norm_before_normalization

    @test_throws DimensionMismatch embed_state_n_to_nplus2(
        source.basis, source.state[1:end-1], target.basis
    )
    @test_throws ArgumentError embed_state_n_to_nplus2(
        source.basis, source.state, source.basis
    )
    @test_throws ArgumentError occupation_guided_channels(
        source.basis, source.state; nf=5
    )
    @test_throws ArgumentError occupation_guided_channels(
        source.basis, source.state; pair_power=0
    )
    @test_throws ArgumentError embed_state_n_to_nplus2(
        source.basis, source.state, target.basis; output_type=Int
    )

    @printf("cross-N 4->6 dimensions: %d -> %d\n", source.basis.dim, target.basis.dim)
    @printf("target ground energy: %.12f\n", target.energy)
    @printf("occupation fractions: vector=%.8f singlet=%.8f\n",
            diag_plus.occupation_info.p_vector,
            diag_plus.occupation_info.p_singlet)
    @printf("relative +: overlap=%.8e energy=%.12f\n", overlap_plus, energy_plus)
    @printf("relative -: overlap=%.8e energy=%.12f\n", overlap_minus, energy_minus)
    @printf("scalar only: overlap=%.8e energy=%.12f\n", overlap_scalar, energy_scalar)
    @printf("random:     overlap=%.8e energy=%.12f\n", overlap_random, energy_random)
    @printf("projection counts (+): attempted=%d blocked=%d absent=%d\n",
            diag_plus.attempted, diag_plus.pauli_blocked,
            diag_plus.absent_from_target_sector)
    @printf("Ry leakage norm ratio: %.3e\n",
            opposite_diag.projected_norm_before_normalization /
            diag_plus.projected_norm_before_normalization)
end
