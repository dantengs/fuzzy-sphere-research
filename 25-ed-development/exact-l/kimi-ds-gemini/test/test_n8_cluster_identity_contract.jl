module N8ClusterIdentityContractTests

using Test

include(joinpath(@__DIR__, "..", "experiments", "n8_cluster_identity.jl"))
using .N8ClusterIdentity

function cluster_environment(actual; captured=actual, canonical="cluster-example", job_id="2565")
    Dict{String,String}(
        "SLURM_JOB_ID" => job_id,
        "SLURM_CLUSTER_NAME" => actual,
        "N8_CLUSTER_NAME" => canonical,
        "N8_SLURM_CONFIG_CLUSTER" => captured,
    )
end

@testset "N=8 cluster-example runtime identity is fail-closed" begin
    actual_internal_name_case = N8ClusterIdentity.clusterseu_runtime_identity(
        cluster_environment("BootstrapCluster"; captured="bootstrapcluster"),
    )
    @test actual_internal_name_case.cluster_name == "cluster-example"
    @test actual_internal_name_case.slurm_cluster_name == "BootstrapCluster"
    @test actual_internal_name_case.slurm_config_cluster_name == "bootstrapcluster"
    @test actual_internal_name_case.job_id == "2565"

    lower_case_internal_name_case = N8ClusterIdentity.clusterseu_runtime_identity(
        cluster_environment("bootstrapcluster"),
    )
    @test lower_case_internal_name_case.cluster_name == "cluster-example"
    @test lower_case_internal_name_case.slurm_cluster_name == "bootstrapcluster"
    @test lower_case_internal_name_case.slurm_config_cluster_name == "bootstrapcluster"

    @test_throws ArgumentError N8ClusterIdentity.clusterseu_runtime_identity(
        cluster_environment("unknown-cluster"),
    )
    @test_throws ArgumentError N8ClusterIdentity.clusterseu_runtime_identity(
        cluster_environment("cluster-example"; captured="unknown-cluster"),
    )
    @test_throws ArgumentError N8ClusterIdentity.clusterseu_runtime_identity(
        cluster_environment("bootstrapcluster"; captured="cluster-example"),
    )
    @test_throws ArgumentError N8ClusterIdentity.clusterseu_runtime_identity(
        cluster_environment("cluster-example"; captured="cluster-example"),
    )
    @test_throws ArgumentError N8ClusterIdentity.clusterseu_runtime_identity(
        cluster_environment("cluster-example"; captured="bootstrapcluster"),
    )
    @test_throws ArgumentError N8ClusterIdentity.clusterseu_runtime_identity(
        cluster_environment("cluster-example"; canonical="bootstrapcluster"),
    )

    for missing_key in ("SLURM_JOB_ID", "SLURM_CLUSTER_NAME", "N8_CLUSTER_NAME",
                        "N8_SLURM_CONFIG_CLUSTER")
        environment = cluster_environment("bootstrapcluster")
        delete!(environment, missing_key)
        @test_throws ArgumentError N8ClusterIdentity.clusterseu_runtime_identity(environment)
    end
    @test_throws ArgumentError N8ClusterIdentity.clusterseu_runtime_identity(
        cluster_environment("cluster-example"; job_id=""),
    )
    @test_throws ArgumentError N8ClusterIdentity.clusterseu_runtime_identity(
        cluster_environment("cluster-example"; job_id="not-a-slurm-id"),
    )
end

@testset "N=8 runner entry points share the audited identity gate" begin
    root = normpath(joinpath(@__DIR__, ".."))
    legacy = read(joinpath(root, "experiments", "n8_legacy_regression.jl"), String)
    exporter = read(joinpath(root, "experiments", "legacy_n8_q11_export.jl"), String)
    q11 = read(joinpath(root, "experiments", "n8_q11_global_regression.jl"), String)
    atlas = read(joinpath(root, "experiments", "n8_atlas_regression.jl"), String)

    helper_include = "include(joinpath(@__DIR__, \"n8_cluster_identity.jl\"))"
    @test occursin(helper_include, legacy)
    @test occursin(helper_include, exporter)
    @test occursin("clusterseu_runtime_identity(ENV)", legacy)
    @test occursin("clusterseu_runtime_identity(ENV)", exporter)
    @test occursin("require_clusterseu_job()", atlas)
    @test occursin("require_clusterseu_job()", q11)
    for source in (legacy, exporter, atlas, q11)
        @test occursin("slurm_cluster_name", source)
        @test occursin("slurm_config_cluster_name", source)
    end
end

end # module N8ClusterIdentityContractTests
