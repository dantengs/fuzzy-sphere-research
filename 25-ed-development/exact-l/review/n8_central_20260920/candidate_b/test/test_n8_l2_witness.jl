using FuzzySphereCore, SO5DQCP, LinearAlgebra, Test

include(joinpath(@__DIR__, "..", "experiments", "n8_l2_witness.jl"))
isdefined(@__MODULE__, :DQCPFockOracle) ||
    include(joinpath(@__DIR__, "dqcp_fock_oracle.jl"))

const N8W = N8L2Witness
const N8DO = SO5DQCP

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

        report = N8W.measure_l2_witness(sector, x)
        @test report.status == :passed
        @test report.expected_l2 == ell * (ell + 1)
        @test isapprox(report.raw_norm, norm(x); atol=2e-10, rtol=1e-10)
        @test report.normalized_residual < 5e-10

        @test_throws ArgumentError N8W.apply_l2_m0(raised)
    end
end
