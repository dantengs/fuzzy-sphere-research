using Test

@testset "charged F/G worker source is parseable" begin
    worker = joinpath(@__DIR__, "charged_fg_minimal_worker.jl")
    text = read(worker, String)
    @test Meta.parse("begin\n" * text * "\nend") isa Expr
    @test !occursin("\\\"", text)
    @test !occursin("\"source_summary_sha256\"", text)
    @test count("\"source_summary_csv_sha256\"", text) == 4
    @test !occursin("open(path,\"x\")", text)
    @test occursin("executing worker differs from operator contract", text)
    @test occursin("Julia thread count differs from frozen solver threads", text)
    @test occursin("provenance.csv", text)
    @test occursin("eig_tol==1e-10 || error(\"noncanonical eig_tol\")", text)
    @test occursin("eig_tol=1e-10;ncv=\$ncv;threads=\$threads;endpoint_pair=\$pair", text)
    @test occursin("function labels(nm,role,states)", text)
    @test occursin("operator_id=\"nm\$(nm)_\$(role)_\$(i)\"", text)
    @test occursin("operator_matrix_element(f1[1].state, holdout, f0[1].state)", text)
end

@testset "charged F/G manifest preflight source is parseable" begin
    preflight = read(joinpath(@__DIR__, "charged_fg_manifest_preflight.jl"), String)
    @test Meta.parse("begin\n" * preflight * "\nend") isa Expr
    @test occursin("frozen_inputs(m)", preflight)
end

@testset "cluster-example jobs disable incompatible precompile" begin
    scripts = Dict(
        "clusterseu_charged_fg_pilot.slurm.sh" => 2,
        "clusterseu_external_ope_pilot.slurm.sh" => 1,
        "clusterseu_external_ope_array.slurm.sh" => 1,
    )
    for (name, expected) in scripts
        text = read(joinpath(@__DIR__, name), String)
        @test count("--compiled-modules=no", text) == expected
        @test occursin("julia --compiled-modules=no --project=", text)
    end
end
