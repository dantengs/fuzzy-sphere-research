using O5Vector, SparseArrays, Serialization, Printf
out = ARGS[1]
mats = Dict{String,SparseMatrixCSC{ComplexF64,Int}}()
for N in (4,5), par in (true,false)
    ctx=ExactLContext(N)
    for (L,M,q1,parity) in ((0,0,0,0),(1,0,0,0),(2,0,0,0),(0,0,1,1),(1,1,0,0))
        p=prepare_exact_l(N;L,M,q1,parity,context=ctx,parallel=par)
        for (i,A) in enumerate(p.family.terms)
            mats["N$(N)_p$(par)_L$(L)M$(M)q$(q1)s$(parity)_term$i"]=A
        end
        mats["N$(N)_p$(par)_L$(L)M$(M)q$(q1)s$(parity)_C2"]=p.observables.C2
    end
end
serialize(out,mats)
println("saved ", length(mats), " matrices -> ", out)
