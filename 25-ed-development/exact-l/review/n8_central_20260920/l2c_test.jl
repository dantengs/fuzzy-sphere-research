include(joinpath(ARGS[1], "scripts", "load.jl"))
using LinearAlgebra
BLAS.set_num_threads(1)
include(joinpath(ARGS[1], "test", "test_n8_l2_runner_binding.jl"))
