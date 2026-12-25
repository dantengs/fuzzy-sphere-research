#!/usr/bin/env julia

# N=6 00p only.  This is a project-owned BlockLanczos pilot, deliberately
# separate from `validate_o5_phase1.jl` and upstream GetEigensystemCuda.
include(joinpath(@__DIR__, "O5Phase1bBlockLanczos.jl"))
using .O5Phase1bBlockLanczos

function _block_sizes()
    raw = get(ENV, "PHASE1B_BLOCK_SIZES", "3,4,8")
    sizes = try parse.(Int, split(raw, ',')) catch
        error("PHASE1B_BLOCK_SIZES must be a comma-separated integer list")
    end
    sizes == [3, 4, 8] || error("the frozen Phase 1b pilot requires exactly block sizes 3,4,8")
    sizes
end

function _modes()
    raw = get(ENV, "PHASE1B_MODES", "analytic,default_like")
    modes = Symbol.(split(raw, ','))
    modes == [:analytic, :default_like] || error("the frozen Phase 1b pilot requires analytic,default_like modes")
    modes
end

run_pilot(block_sizes=_block_sizes(), modes=_modes())
