module ExactLKKCore

using LinearAlgebra
using SparseArrays

export AbstractExactLAdapter, AbstractExactLFeature,
       HamiltonianFeature, TensorTransition, CoordinateLift,
       BlockSpec, TransitionSpec, ExactLBlock, ExactLTransition,
       UnsupportedFeatureError, supports, build_block, build_transition,
       basis_fingerprint, check_block, check_transition,
       checked_block, checked_transition, hamiltonian,
       ExactLSolverConfig, relative_residual, cluster_complete_prefix,
       solve_lowest,
       energy_lowering_mask, lowering_matrix, k2_operator,
       transition_singular_values, transition_rank, singular_rank,
       energy_window_coverage, small_k_gap_gate, publication_gate,
       small_k_subspace, projected_energies, analyze_small_k,
       small_k_projection,
       phase_fixed_real_row, scaled_real_constraint_solve,
       solve_scaled_real_constraints

include("protocol.jl")
include("numerics.jl")
include("small_k.jl")
include("generator_fit.jl")

end # module
