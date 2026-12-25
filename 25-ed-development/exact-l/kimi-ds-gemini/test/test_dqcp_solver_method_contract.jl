using Test
using SO5DQCP

@testset "DQCP solver method contract" begin
    @test SO5DQCP._validate_dqcp_solver_method(:streaming_nullspace) ===
        :streaming_nullspace
    @test_throws ArgumentError SO5DQCP._validate_dqcp_solver_method(:dense)
    @test_throws ArgumentError SO5DQCP._validate_dqcp_solver_method(:penalty)

    recorded = SO5DQCP._dqcp_solver_method_info(
        (method=:thick_restart_block_davidson, iterations=3),
        :streaming_nullspace)
    @test recorded.requested_method === :streaming_nullspace
    @test recorded.actual_method === :streaming_nullspace
    @test recorded.kernel_method === :thick_restart_block_davidson
    @test recorded.method === :thick_restart_block_davidson

    # Exercise the public wrapper's keyword contract without entering a solve.
    sector = SO5DQCP.build_sector(2; two_L=0, q1=0, q2=0)
    @test_throws ArgumentError SO5DQCP.solve_dqcp_sector(sector;
        method=:dense, nev=1)
end
