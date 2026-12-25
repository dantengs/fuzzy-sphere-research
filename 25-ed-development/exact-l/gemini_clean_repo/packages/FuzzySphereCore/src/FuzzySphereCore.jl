module FuzzySphereCore

using LinearAlgebra, Random, SparseArrays

export AffineFamily, AffineAction, at, action_workspace, apply, apply!,
       StateSet, lowest_states, spectral_window, solve_stress_anchor, PenaltyAction, solve_penalized_eigenspace, SpectrumCache, cached_lowest!,
       matrix_elements, bounded_map, RowSparseAction,
       ReducedBasis, reduced_basis, reduced_states, reduce_operator, greedy_basis,
       fit_coefficients, lowering_matrix, k2_operator, project_small_k,
       align_subspace, track_subspaces, IsometryAction, AngularMomentum,
       chebyshev_subspace,
       MemoryGovernance, sync_purge_memory!, get_proc_rss_gib

include("angular_momentum.jl")
include("operators.jl")
include("filter.jl")
include("projection.jl")
include("solvers.jl")
include("execution.jl")
include("reduced.jl")
include("conformal.jl")
include("tracking.jl")
include("memory.jl")

using .MemoryGovernance: sync_purge_memory!, get_proc_rss_gib

end
