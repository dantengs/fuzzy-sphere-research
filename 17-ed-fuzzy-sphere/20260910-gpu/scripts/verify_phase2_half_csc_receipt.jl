include(joinpath(@__DIR__, "Phase2FormalEvidence.jl"))
using .Phase2FormalEvidence
length(ARGS) == 1 || error("usage: verify_phase2_half_csc_receipt.jl RECEIPT_PATH")
Phase2FormalEvidence.verify_receipt_semantics!(ARGS[1])
println("PHASE2_RECEIPT_SEMANTICS_PASS")
