# Compare actual pinned 2.0.1 term-construction source with cached native 1.3.
# The isolated source module deliberately does not load native ABI or optional
# solvers: no claim is made that the complete 2.0.1 package is installed.
using O5Vector, SHA
const root = normpath(joinpath(@__DIR__,"..",".."))
const pinned = joinpath(root,"Zhou_v0.0.1","upstream","FuzzifiED.jl")
module PinnedTermSource
using LinearAlgebra
import Main: O5Vector, pinned
const wigner3j = O5Vector.FuzzifiED.wigner3j
include(joinpath(pinned,"src","core","term.jl"))
include(joinpath(pinned,"src","models","opterms.jl"))
include(joinpath(pinned,"src","models","sphere_obs.jl"))
end

# Evaluate the model's exact two relevant definitions against pinned source.
source=read(pathof(O5Vector),String)
for expr in Meta.parseall(source).args
    expr isa Expr && expr.head == :module || continue
    for def in expr.args[end].args
        def isa Expr || continue
        fn = def.head == :macrocall && def.args[end] isa Expr ? def.args[end] : def
        fn isa Expr && fn.head == :function || continue
        name = fn.args[1] isa Expr ? fn.args[1].args[1] : fn.args[1]
        name in (:matrix_unit,:model_terms) || continue
        Core.eval(PinnedTermSource,fn)
    end
end
canonical(ts) = Dict(Tuple(t.cstr)=>t.coeff for t in ts)
open(joinpath(@__DIR__,"pinned_comparison.json"),"w") do io
    print(io,"{\"method\":\"actual pinned 2.0.1 term source isolated from native ABI; same authoritative model function\",\"source_files\":{")
    for (i,file) in enumerate(("core/term.jl","models/opterms.jl","models/sphere_obs.jl"))
        i>1 && print(io,",")
        print(io,'"',file,"\":\"",bytes2hex(sha256(read(joinpath(pinned,"src",file)))), '"')
    end
    print(io,"},\"comparisons\":[")
    first=true
    for n in (3,4,6)
        old=O5Vector.model_terms(n)
        new=PinnedTermSource.model_terms(n)
        for label in (:density,:gradient,:field,:L2,:C2)
            a=canonical(getproperty(old,label)); b=canonical(getproperty(new,label))
            keys_equal=Set(keys(a))==Set(keys(b))
            err=maximum(abs(get(a,k,0)-get(b,k,0)) for k in union(keys(a),keys(b)))
            @assert keys_equal && err < 1e-12
            first || print(io,","); first=false
            print(io,"{\"Norb\":",n,",\"component\":\"",label,"\",\"canonical_strings_equal\":",keys_equal,
                  ",\"count\":",length(a),",\"max_abs_coefficient_error\":",err,"}")
            println(n," ",label," count=",length(a)," error=",err)
        end
    end
    print(io,"]}\n")
end
