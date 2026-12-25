# Existing Julia/FuzzifiED environment only; no installation or production edit.
using O5Vector,LinearAlgebra
const F=O5Vector.FuzzifiED
canonical(ts)=Dict(Tuple(t.cstr)=>t.coeff for t in F.SimplifyTerms(ts))
results=[]
for n in (4,6)
    model=O5Vector.model_terms(n)
    unit=Matrix{ComplexF64}(I,6,6)
    U=copy(unit)
    for i in (1,3)
        U[i:i+1,i:i+1]=[1 1;im -im]/sqrt(2)
    end
    vectors=[U'*(O5Vector.matrix_unit(i,6)+O5Vector.matrix_unit(6,i))*U for i in 1:5]
    a=n/(2pi*(2n-1));b0=-(n-1)/(4pi*(2n-1));b1=(n-1)/(4pi*(2n-3))
    density=F.GetDenIntTerms(n,6,[a/2],unit)+F.GetPolTerms(n,6,unit)/(4pi)
    shift=Matrix(Diagonal(ComplexF64[1,1,1,1,1,5]))
    gradient=sum(F.GetDenIntTerms(n,6,[b0/2,b1/2],v) for v in vectors)-
             (n-1)/(4pi*n)*F.GetPolTerms(n,6,shift)
    for (name,derived) in ((:density,density),(:gradient,gradient))
        old=canonical(getproperty(model,name));new=canonical(derived)
        err=maximum(abs(get(old,k,0)-get(new,k,0)) for k in union(keys(old),keys(new)))
        same=Set(keys(old))==Set(keys(new))
        @assert err<1e-14 && same
        push!(results,(n,string(name),length(old),length(new),same,err))
        println(last(results))
    end
end
open(joinpath(@__DIR__,"julia_pseudopotential_verification.json"),"w") do io
    print(io,"{\"FuzzifiED_version\":\"",pkgversion(F),"\",\"convention\":\"GetDenIntTerms pseudopotentials are half of pair eigenvalues\",\"rows\":[")
    for (i,(n,name,oldcount,newcount,same,err)) in enumerate(results)
        i>1 && print(io,",")
        print(io,"{\"Norb\":",n,",\"component\":\"",name,"\",\"original_terms\":",oldcount,
              ",\"reconstructed_terms\":",newcount,",\"canonical_strings_equal\":",same,
              ",\"max_abs_coefficient_error\":",err,"}")
    end
    print(io,"]}\n")
end
