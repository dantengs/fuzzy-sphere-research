include(joinpath(@__DIR__, "O5Phase1bBlockLanczos.jl"))
using .O5Phase1bBlockLanczos

receipts = String.(split(get(ENV,"PHASE1B_REPEAT_CHILD_RECEIPTS",""), ';'; keepempty=false))
output_dir = get(ENV,"PHASE1B_REPEAT_OUTPUT",O5Phase1bBlockLanczos.phase1b_output_dir())
O5Phase1bBlockLanczos.aggregate_p8_repeats(receipts,output_dir=output_dir)
