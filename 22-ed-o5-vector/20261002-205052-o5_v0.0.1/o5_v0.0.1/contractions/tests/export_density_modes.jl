# Independent small onebody factor reference from authoritative Julia model.
using O5Vector
const F=O5Vector.FuzzifiED
for n in (4,6)
    ts=O5Vector.model_terms(n)
    open(joinpath(@__DIR__,"density_modes_n$(n).json"),"w") do io
        print(io,"{\"Norb\":",n,",\"modes\":[")
        first=true
        for l in 0:n-1,m in -l:l
            first || print(io,","); first=false
            print(io,"{\"l\":",l,",\"m\":",m,",\"entries\":[")
            ft=true
            for t in F.SimplifyTerms(F.GetComponent(ts.density_obs,l,m))
                s=t.cstr
                s[1]==1 && s[3]==0 || error("not onebody")
                mod(s[2]-1,6)==0 && mod(s[4]-1,6)==0 || continue
                ft || print(io,",");ft=false
                print(io,"[",div(s[2]-1,6),",",div(s[4]-1,6),",",real(t.coeff),",",imag(t.coeff),"]")
            end
            print(io,"]}")
        end
        print(io,"]}\n")
    end
end
