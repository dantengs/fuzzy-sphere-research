using FuzzifiED
using LinearAlgebra
FuzzifiED.ElementType=Float64
FuzzifiED.SilentStd=true
function canonical(terms)
    d=Dict{String,ComplexF64}()
    for tm in SimplifyTerms(terms;cutoff=1e-16)
        k=join(tm.cstr,",")
        d[k]=get(d,k,0+0im)+tm.coeff
    end
    d
end
perm=[2,4,1,3] # old (3,1),(4,2) -> Zhou (1,2),(3,4)
for N in (4,6)
    FuzzifiED.ObsNormRadSq=Float64(N)
    omega_old=[i-j==2 ? 1 : 0 for i in 1:4,j in 1:4]
    omega_zhou=zeros(Int,4,4);omega_zhou[1,2]=1;omega_zhou[3,4]=1
    old=StoreComps(GetPairingObs(N,4,omega_old;norm_r2=Float64(N),mom_incr=false))
    zhou=StoreComps(GetPairingObs(N,4,omega_zhou;norm_r2=Float64(N),mom_incr=false))
    mapping=Dict(f+4k=>perm[f]+4k for k in 0:N-1 for f in 1:4)
    for rank in (0,1)
        old_terms=GetComponent(StoreComps(old'*old),rank,0)
        zhou_terms=GetComponent(StoreComps(zhou'*zhou),rank,0)
        a=canonical(RelabelOrbs(old_terms,mapping));b=canonical(zhou_terms)
        keysall=union(keys(a),keys(b))
        scale=max(maximum(abs,values(a)),maximum(abs,values(b)))
        rel=maximum(abs(get(a,k,0)-get(b,k,0)) for k in keysall)/scale
        println("N=$N rank=$rank flavor_permutation_error=$rel terms=$(length(keysall))")
        rel<1e-12 || error("Flavor permutation does not match pair candidate")
    end
end
