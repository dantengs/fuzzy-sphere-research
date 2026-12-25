include(joinpath(@__DIR__, "O5Phase1bBlockLanczos.jl"))
using .O5Phase1bBlockLanczos

mode = Symbol(get(ENV,"PHASE1B_REPEAT_MODE","")); repeat_index = try parse(Int,get(ENV,"PHASE1B_REPEAT_INDEX","0")) catch; 0 end
output_dir = get(ENV,"PHASE1B_REPEAT_OUTPUT",O5Phase1bBlockLanczos.phase1b_output_dir())
O5Phase1bBlockLanczos.run_p8_repeat_child(mode=mode,repeat_index=repeat_index,output_dir=output_dir)
