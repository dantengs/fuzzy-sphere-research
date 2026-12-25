include(joinpath(@__DIR__, "O5Phase1bFullN6.jl"))
using .O5Phase1bFullN6

receipts = String.(split(get(ENV, "FULLN6_CHILD_RECEIPTS", ""), ';'; keepempty=false))
sector_tag = get(ENV, "FULLN6_SECTOR", "")
output_dir = get(ENV, "FULLN6_OUTPUT", "")
isempty(output_dir) && error("FULLN6_OUTPUT is required")

O5Phase1bFullN6.aggregate_full_n6_sector(receipts; sector_tag, output_dir)
