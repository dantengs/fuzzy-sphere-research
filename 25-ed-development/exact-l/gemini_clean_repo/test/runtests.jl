include(joinpath(@__DIR__,"..","scripts","load.jl"))
using LinearAlgebra, Test
BLAS.set_num_threads(1)
@testset "Fuzzy sphere physical and numerical regressions" begin
    include("core.jl")
    include("reduced_conformal.jl")
    include("dqcp.jl")
    include("o5.jl")
    include("independent_core.jl")
    include(joinpath(@__DIR__,"..","experiments","o5_conformal.jl"))
end

# Independent oracle helpers live in separate test modules.
module ExactLCoreTests
include("exact_l_core.jl")
end
module DQCPExactLTests
include("dqcp_exact_l.jl")
end
module O5ExactLTests
include("o5_exact_l.jl")
end
module FlavourHWTests
include("flavor_hw.jl")
end
module ReducedMatrixElementTests
include("reduced_matrix_elements.jl")
end
module DQCPObservableTests
include("dqcp_observables.jl")
end
