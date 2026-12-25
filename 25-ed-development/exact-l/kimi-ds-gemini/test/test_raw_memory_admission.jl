module RawPipelineMemoryAdmissionTests

using Test
include(joinpath(@__DIR__, "..", "experiments", "raw_pipeline.jl"))

@testset "raw stages require an admitted Slurm memory budget" begin
    gib = 1024^3
    request = raw_memory_request_bytes("32G")
    admitted = raw_memory_admission("32G", request, 32gib; slurm_job_id="job-1")
    @test admitted.memory_budget_known
    @test admitted.memory_budget_bytes == 32gib
    @test admitted.memory_source == "configured_request_and_SLURM_MEM_PER_NODE"

    full_node = raw_memory_admission("0", nothing, 384gib; slurm_job_id="job-2")
    @test full_node.memory_budget_known
    @test full_node.memory_budget_bytes == 384gib
    @test full_node.memory_source == "SLURM_MEM_PER_NODE_full_node_limit"

    @test_throws ArgumentError raw_memory_admission("unknown", nothing, 32gib; slurm_job_id="job-3")
    @test_throws ArgumentError raw_memory_admission("32G", request, nothing; slurm_job_id="job-4")
    @test_throws ArgumentError raw_memory_admission("64G", 64gib, 32gib; slurm_job_id="job-5")
    @test_throws ArgumentError raw_memory_admission("32G", request, 32gib; slurm_job_id="")
end

end
