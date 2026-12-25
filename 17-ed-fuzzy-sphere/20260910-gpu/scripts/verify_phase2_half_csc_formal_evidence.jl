include(joinpath(@__DIR__, "Phase2FormalEvidence.jl"))
using .Phase2FormalEvidence
length(ARGS) == 1 || error("usage: verify_phase2_half_csc_formal_evidence.jl RUN_ROOT")
root=ARGS[1]
Phase2FormalEvidence.verify_phase2_formal_evidence!(joinpath(root,"phase2_formal_evidence.json"); run_root=root)
println("PHASE2_FORMAL_EVIDENCE_PASS")
