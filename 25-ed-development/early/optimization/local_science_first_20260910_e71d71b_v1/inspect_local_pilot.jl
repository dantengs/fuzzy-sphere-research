using Serialization

length(ARGS) == 1 || error("usage: inspect_local_pilot.jl RESULT_DIR")
root = abspath(only(ARGS))
provenance = deserialize(joinpath(root, "provenance.jls"))
source = deserialize(joinpath(root, "F_source_states.jls"))
target = deserialize(joinpath(root, "F_target_states.jls"))

println("protocol_id=$(provenance.protocol_id)")
println("nm=$(provenance.nm)")
println("endpoint_pair=$(provenance.endpoint_pair)")
println("u0=$(provenance.u0)")
println("v0=$(provenance.v0)")
println("source_basis_dim=$(source.basis_dim)")
println("target_basis_dim=$(target.basis_dim)")
println("source_state_count=$(source.state_count)")
println("target_state_count=$(target.state_count)")
println("source_max_h_residual=$(provenance.solver_diagnostics.source.max_h_residual)")
println("target_max_h_residual=$(provenance.solver_diagnostics.target.max_h_residual)")
println("source_max_l2_residual=$(maximum(level.l2_residual for level in source.levels))")
println("target_max_l2_residual=$(maximum(level.l2_residual for level in target.levels))")
println("source_max_c2_residual=$(maximum(level.c2_residual for level in source.levels))")
println("target_max_c2_residual=$(maximum(level.c2_residual for level in target.levels))")
println("holdout_real=$(real(provenance.holdout_value))")
println("holdout_imag=$(imag(provenance.holdout_value))")
println("complex_coefficients=$(provenance.complex_coefficients)")
for gate in provenance.projection_gates
    println("gate threshold=$(gate.threshold) accepted=$(gate.accepted) keep=$(gate.keep_count) " *
            "threshold_count=$(gate.threshold_count) nested_threshold_count=$(gate.nested_threshold_count) " *
            "kept_max=$(gate.kept_max) discarded_min=$(gate.discarded_min) " *
            "closure_margin=$(gate.closure_margin) nested_projector_error=$(gate.nested_projector_error)")
end
println("source_levels")
for level in source.levels
    println("  index=$(level.state_index) energy=$(level.energy) ell=$(level.ell) c2=$(level.c2) " *
            "h=$(level.h_residual) l2=$(level.l2_residual) c2r=$(level.c2_residual)")
end
println("target_levels")
for level in target.levels
    println("  index=$(level.state_index) energy=$(level.energy) ell=$(level.ell) c2=$(level.c2) " *
            "h=$(level.h_residual) l2=$(level.l2_residual) c2r=$(level.c2_residual)")
end
