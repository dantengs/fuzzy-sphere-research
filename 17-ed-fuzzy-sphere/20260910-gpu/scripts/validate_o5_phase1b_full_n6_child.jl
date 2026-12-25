include(joinpath(@__DIR__, "O5Phase1bFullN6.jl"))
using .O5Phase1bFullN6

sector_tag = get(ENV, "FULLN6_SECTOR", "")
mode = Symbol(get(ENV, "FULLN6_MODE", ""))
repeat_index = try
    parse(Int, get(ENV, "FULLN6_REPEAT_INDEX", "0"))
catch
    0
end
invocation_uuid = get(ENV, "FULLN6_INVOCATION_UUID", "")
output_dir = get(ENV, "FULLN6_OUTPUT", "")
isempty(output_dir) && error("FULLN6_OUTPUT is required")

O5Phase1bFullN6.run_full_n6_child(;
    sector_tag,
    mode,
    repeat_index,
    invocation_uuid,
    output_dir,
)
