include("basis_probe.jl")
using .N10BasisProbe, Serialization, LinearAlgebra
BLAS.set_num_threads(1)
input=ARGS[1];out=ARGS[2]
payload=deserialize(joinpath(input,"coefficients.jls"))
tower=deserialize(joinpath(input,"tower.jls"))
for (L,representation) in ((0,:singlet),(1,:singlet),(2,:singlet),(0,:vector))
    println("BEGIN remaining SO5 root factors L=$L representation=$representation");flush(stdout)
    N10BasisProbe.run_coefficient_probe(out,tower,payload.Q;L,representation,Q_upto1=payload.Q_upto1)
end
println("PASS remaining root factor probes; full kernel construction remains separate")
