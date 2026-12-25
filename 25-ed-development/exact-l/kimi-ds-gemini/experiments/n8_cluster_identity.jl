module N8ClusterIdentity

export clusterseu_runtime_identity, validate_slurm_cluster_names

const CANONICAL_CLUSTER_NAME = "cluster-example"
const APPROVED_SLURM_CLUSTER_NAMES = ("bootstrapcluster",)

function required_environment_value(environment::AbstractDict, key::AbstractString)
    haskey(environment, key) || throw(ArgumentError("required environment variable $key is missing"))
    value = strip(string(environment[key]))
    isempty(value) && throw(ArgumentError("required environment variable $key is empty"))
    value
end

"""Validate the Slurm-reported cluster against the wrapper's captured `scontrol` name."""
function validate_slurm_cluster_names(actual_value, wrapper_value)
    actual_name = strip(string(actual_value))
    wrapper_name = strip(string(wrapper_value))
    isempty(actual_name) && throw(ArgumentError("SLURM_CLUSTER_NAME is missing or empty"))
    isempty(wrapper_name) && throw(ArgumentError("N8_SLURM_CONFIG_CLUSTER is missing or empty"))

    actual_normalized = lowercase(actual_name)
    wrapper_normalized = lowercase(wrapper_name)
    actual_normalized in APPROVED_SLURM_CLUSTER_NAMES || throw(ArgumentError(
        "unapproved Slurm cluster name '$actual_name'; expected the audited internal name bootstrapcluster",
    ))
    wrapper_normalized in APPROVED_SLURM_CLUSTER_NAMES || throw(ArgumentError(
        "unapproved wrapper-captured Slurm cluster name '$wrapper_name'; expected the audited internal name bootstrapcluster",
    ))
    actual_normalized == wrapper_normalized || throw(ArgumentError(
        "Slurm cluster name '$actual_name' conflicts with wrapper-captured scontrol name '$wrapper_name'",
    ))

    return (; slurm_cluster_name=actual_name, slurm_config_cluster_name=wrapper_name)
end

"""Return the verified canonical and actual cluster-example identity from a Slurm job environment."""
function clusterseu_runtime_identity(environment::AbstractDict=ENV)
    job_id = required_environment_value(environment, "SLURM_JOB_ID")
    occursin(r"^[0-9]+$", job_id) || throw(ArgumentError(
        "SLURM_JOB_ID must be a numeric Slurm job id; got '$job_id'",
    ))

    canonical_name = required_environment_value(environment, "N8_CLUSTER_NAME")
    canonical_name == CANONICAL_CLUSTER_NAME || throw(ArgumentError(
        "N8_CLUSTER_NAME must be the canonical name '$CANONICAL_CLUSTER_NAME'; got '$canonical_name'",
    ))

    actual_names = validate_slurm_cluster_names(
        get(environment, "SLURM_CLUSTER_NAME", ""),
        get(environment, "N8_SLURM_CONFIG_CLUSTER", ""),
    )

    return (; cluster_name=CANONICAL_CLUSTER_NAME, job_id,
        slurm_cluster_name=actual_names.slurm_cluster_name,
        slurm_config_cluster_name=actual_names.slurm_config_cluster_name)
end

end # module N8ClusterIdentity
