module FuzzySphereCore

using LinearAlgebra, Random, SparseArrays
import KrylovKit
import Libdl

export AffineFamily, AffineAction, at, action_workspace, apply, apply!,
       StateSet, lowest_states, spectral_window, solve_stress_anchor, PenaltyAction, solve_penalized_eigenspace, solve_symmetry_projected, solve_nullspace_projected, project_nullspace_subspace, SpectrumCache, cached_lowest!,
       matrix_elements, bounded_map, ExecutionResourcePlan, admit_execution_task,
       admit_slurm_memory,
       DEFAULT_EXECUTION_WORKER_CAP, DEFAULT_PREFETCH_ENABLED, RowSparseAction,
       ReducedBasis, reduced_basis, reduced_states, reduce_operator, greedy_basis,
       fit_coefficients, lowering_matrix, k2_operator, project_small_k,
       align_subspace, track_subspaces, IsometryAction, AngularMomentum,
       chebyshev_subspace,
       MemoryGovernance, MemoryMeasurement, memory_measurement, memory_measurements,
       sync_purge_memory!, get_proc_rss_gib

include("angular_momentum.jl")
include("operators.jl")
include("filter.jl")
include("projection.jl")
include("solvers.jl")
include("krylovkit_backend.jl")
include("primme_backend.jl")
include("checkpoint.jl")
using .StrictRegressionOracle
export SparseHamiltonian, strict_dense_reference, verify_representation, compute_fingerprint, verify_checkpoint_integrity
include("execution.jl")
include("reduced.jl")
include("conformal.jl")
include("tracking.jl")
include("memory.jl")

using .MemoryGovernance: MemoryMeasurement, memory_measurement, memory_measurements,
                         sync_purge_memory!, get_proc_rss_gib

end
