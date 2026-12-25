using KrylovKit, LinearAlgebra, TOML
BLAS.set_num_threads(1)
rows=Dict{String,Any}[]
for (s,b) in ((0.,1.),(1e10,1.),(1e14,1.),(0.,1e-11),(1.,1e-11),(1e6,1e-11))
    A=[s b;b s]
    D,V,info=eigsolve(A,[1.,0.],2,:SR,LockedLanczos(;krylovdim=3,tol=1e-10,verbosity=0))
    R=[norm(A*v-d*v) for (d,v) in zip(D,V)]
    Rhi=Float64[norm(BigFloat.(A)*BigFloat.(v)-BigFloat(d)*BigFloat.(v)) for (d,v) in zip(D,V)]
    row=Dict("shift"=>s,"offdiagonal"=>b,"returned"=>length(D),"converged"=>info.converged,
        "values"=>D,"reported_normres"=>info.normres,"separate_normres"=>R,"bigfloat_normres"=>Rhi)
    push!(rows,row);println(row)
end
open(joinpath(@__DIR__,"reviewer_arithmetic_results.toml"),"w") do io;TOML.print(io,Dict("cases"=>rows));end
