include(joinpath(@__DIR__, "O5Phase1bFullN6.jl"))
using .O5Phase1bFullN6

receipt_path = get(ENV, "FULLN6_FINAL_RECEIPT_VALIDATE", "")
if isempty(receipt_path)
    output_path = get(ENV, "FULLN6_SOURCE_MANIFEST_OUTPUT", "")
    isempty(output_path) && error("FULLN6_SOURCE_MANIFEST_OUTPUT is required")
    sources = O5Phase1bFullN6.full_n6_source_hashes()
    O5Phase1bFullN6.B.O5Phase1Common.Phase0Common.write_json(output_path, sources)
else
    run_root = get(ENV, "FULLN6_RUN_ROOT", "")
    isempty(run_root) && error("FULLN6_RUN_ROOT is required for final receipt validation")
    receipt = O5Phase1bFullN6.B.parse_phase1b_json(read(receipt_path, String))
    receipt isa AbstractDict || error("full-N6 final receipt root must be an object")
    O5Phase1bFullN6.validate_full_n6_receipt!(receipt; run_root)
end
