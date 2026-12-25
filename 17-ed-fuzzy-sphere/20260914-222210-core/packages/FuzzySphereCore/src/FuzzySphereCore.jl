module FuzzySphereCore

using LinearAlgebra, Random, SparseArrays

export AffineFamily, AffineAction, at, action_workspace, apply,
       StateSet, lowest_states, spectral_window, SpectrumCache, cached_lowest!,
       matrix_elements, bounded_map, RowSparseAction,
       ReducedBasis, reduced_basis, reduced_states, reduce_operator, greedy_basis,
       fit_coefficients, lowering_matrix, k2_operator, project_small_k,
       align_subspace, track_subspaces

include("operators.jl")
include("solvers.jl")
include("execution.jl")
include("reduced.jl")
include("conformal.jl")
include("tracking.jl")

end
