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
