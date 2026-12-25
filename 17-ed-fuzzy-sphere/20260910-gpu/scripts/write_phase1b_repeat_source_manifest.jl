include(joinpath(@__DIR__, "O5Phase1bBlockLanczos.jl"))
using .O5Phase1bBlockLanczos

output_path = get(ENV, "PHASE1B_SOURCE_MANIFEST_OUTPUT", "")
isempty(output_path) && error("PHASE1B_SOURCE_MANIFEST_OUTPUT is required")
sources = O5Phase1bBlockLanczos._source_hashes()
O5Phase1bBlockLanczos.O5Phase1Common.Phase0Common.write_json(output_path, sources)
