using FuzzifiED
using FuzzifiED.SO3lver
using LinearAlgebra
include(joinpath(@__DIR__,"gate_n4_n6.jl"))
FuzzifiED.ElementType=Float64
FuzzifiED.SilentStd=true
for N in (4,6)
    spaces,_,_=model(N)
    space=spaces[(0,0,1)]
    c=generator_candidates(N)
    for (name,terms) in pairs(c)
        op=BuildCompOperator(space,space,terms,2)
        Icols=Matrix{Float64}(I,space.dim,space.dim)
        matrix=hcat([op*Icols[:,j] for j in 1:space.dim]...)
        println("N=$N L1→L1 $name dim=$(space.dim) frobenius=$(norm(matrix))",
                " hermitian_error=$(norm(matrix-matrix')) maxabs=$(maximum(abs,matrix))")
    end
end
