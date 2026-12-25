using Test, TOML
include(joinpath(@__DIR__, "performance.jl"))
using .ScanPerformance

out = joinpath(dirname(@__DIR__), "results", "perf_unit_$(time_ns())")
withenv("TUNING_EXCLUSIVE_PHYSICAL_CORES" => "4") do
    ScanPerformance.initialize(out)
end
@testset "Performance telemetry contracts" begin
    @test ScanPerformance.stage(() -> 42, "returns_value") == 42
    @test_throws ErrorException ScanPerformance.stage(() -> error("expected probe failure"), "records_failure")
    stages = TOML.parsefile(joinpath(out, "perf_stages.toml"))["stages"]
    @test length(stages) == 2
    @test stages[1]["status"] == "completed"
    @test stages[2]["status"] == "failed"
    @test length(readlines(joinpath(out, "perf_stages.tsv"))) == 3
    @test stages[1]["exclusive_physical_cores"] == 4
    @test stages[1]["exclusive_utilization_fraction"] == stages[1]["busy_cores"] / 4
    @test ScanPerformance.choose(Dict(1 => 1.04, 4 => 1.0, 8 => 1.01)) == 1
    @test ScanPerformance.choose(Dict(1 => 1.06, 4 => 1.0, 8 => 1.01)) == 4
    @test ScanPerformance.array_hash(ones(3)) == ScanPerformance.array_hash(copy(ones(3)))
    @test ScanPerformance.array_hash(ones(3)) != ScanPerformance.array_hash(zeros(3))
    @test ScanPerformance.check_output(ones(3), ones(3))["scaled_error"] == 0
    @test_throws ErrorException ScanPerformance.check_output([1.0, NaN], [1.0, 0.0])
    @test_throws ErrorException ScanPerformance.check_output([1.0, 1e-7], [1.0, 0.0])
    withenv("TUNING_BENCHMARK" => "0", "TUNING_BUILD_NATIVE" => "1", "TUNING_BUILD_BLAS" => "1") do
        @test ScanPerformance.benchmark_build(4, [], out) == (native_threads = 1, blas_threads = 1)
    end
end
println("PERF_UNIT_RECEIPTS=", out)
