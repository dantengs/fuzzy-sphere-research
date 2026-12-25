include(joinpath(@__DIR__, "O5Phase1bFullN6.jl"))
using .O5Phase1bFullN6

sector_aggregate_paths = String.(split(
    get(ENV, "FULLN6_SECTOR_AGGREGATES", ""),
    ';';
    keepempty=false,
))
output_dir = get(ENV, "FULLN6_OUTPUT", "")
isempty(output_dir) && error("FULLN6_OUTPUT is required")

O5Phase1bFullN6.aggregate_full_n6_top(sector_aggregate_paths; output_dir)
