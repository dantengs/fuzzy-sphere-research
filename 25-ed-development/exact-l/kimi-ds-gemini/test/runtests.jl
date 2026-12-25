include(joinpath(@__DIR__,"..","scripts","load.jl"))
using LinearAlgebra, Test
BLAS.set_num_threads(1)
@testset "Fuzzy sphere physical and numerical regressions" begin
    include("core.jl")
    include("reduced_conformal.jl")
    include("dqcp.jl")
    include("o5.jl")
    include("independent_core.jl")
    include(joinpath(@__DIR__,"..","experiments","o5_conformal.jl"))
end
include("test_compressed_sector.jl")

# Independent oracle helpers live in separate test modules.
module ExactLCoreTests
include("exact_l_core.jl")
end
module DQCPExactLTests
include("dqcp_exact_l.jl")
end
module O5ExactLTests
include("o5_exact_l.jl")
end
module FlavourHWTests
include("flavor_hw.jl")
end
module ReducedMatrixElementTests
include("reduced_matrix_elements.jl")
end
module DQCPObservableTests
include("dqcp_observables.jl")
end

# W04/W05 runner status and checkpoint contracts.
module RunnerFingerprintTests
include("test_runner_fingerprint.jl")
end

# Production nullspace solver failure and certification regressions.
module ProductionSolverRegressionTests
include("test_production_solver_regressions.jl")
end

# Workspace ownership, bounded arenas, and cache cleanup concurrency.
module MemoryConcurrencyTests
include("test_memory_concurrency.jl")
end

# W05 operator-cache identity/payload integrity and W06 cleanup ownership fixtures.
module CacheLifecycleContractTests
include("test_cache_lifecycle_contracts.jl")
end

# Scheduling paths must preserve the serial action and assembly results.
module DQCPParallelActionTests
include("dqcp_parallel_action.jl")
end
module O5ParallelAssemblyTests
include("o5_parallel_assembly.jl")
end

module CompactDQCPW09Tests
include("test_compact_solver_w09.jl")
end

# The production DQCP wrapper must accept and report its declared solve route.
module DQCPMethodContractTests
include("test_dqcp_solver_method_contract.jl")
end

# N=8 q11 historical-source exporter and eight-sector gate contract.
module N8Q11EightSectorContractTests
include("test_n8_q11_eight_sector_contract.jl")
end

# N8 physical-acceptance thresholds and dynamic raw240/Atlas/q11 matchers.
module N8AcceptanceMatchTests
include("test_n8_acceptance_match.jl")
end

# Small-system contract checks for the independent DQCP raw-basis L2 witness prototype.
module N8L2WitnessTests
include("test_n8_l2_witness.jl")
end

# The N=8 runners accept only the audited cluster-example Slurm-name mapping.
include("test_n8_cluster_identity_contract.jl")

# W13 resource-admission and bounded execution contracts.
module ExecutionResourceAdmissionTests
include("test_execution_resource_admission.jl")
end

# Exact-L q00/q11 paths cannot allocate until the full context lifetime is modelled.
module ExactLMemoryAdmissionTests
include("test_exact_l_memory_admission.jl")
end

# Raw production stages fail closed when the scheduler memory allocation is unknown.
include("test_raw_memory_admission.jl")

# W10 target-row-tiled transition/OPE contraction contracts.
module OpeTargetTileContractTests
include("test_w10_ope_target_tile_contract.jl")
end
module DQCPObservableTileContractTests
include("test_w10_dqcp_observable_tile_contract.jl")
end

# W07 direct factor-to-plan construction and execution-arena ownership.
module DensityTensorPlanW07ContractTests
include("test_w07_density_tensor_plan_contract.jl")
end

# Bind the L2 witness to actual lifted solver states.
module N8L2RunnerBindingTests
include("test_n8_l2_runner_binding.jl")
end

# Reject unsafe legacy q11 degenerate-space refinements.
include("test_legacy_q11_joint_refinement.jl")
