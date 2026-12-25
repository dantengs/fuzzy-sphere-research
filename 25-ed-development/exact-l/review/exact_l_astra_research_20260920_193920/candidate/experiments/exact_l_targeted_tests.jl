using Test
const ROOT = normpath(joinpath(@__DIR__, ".."))
include(joinpath(ROOT,"test","test_krylovkit_backend.jl"))
include(joinpath(ROOT,"test","test_exact_l_memory_reuse.jl"))