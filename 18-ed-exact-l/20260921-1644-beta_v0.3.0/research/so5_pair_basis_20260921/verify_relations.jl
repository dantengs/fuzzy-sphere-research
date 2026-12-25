# No command-line arguments: load functions without running the numerical probe.
include(joinpath(@__DIR__,"verify_pairs.jl"))
function matchings(labels)
    isempty(labels) && return [Tuple{Int,Int}[]]
    out=Vector{Vector{Tuple{Int,Int}}}()
    for k in 2:length(labels)
        rest=[labels[j] for j in 2:length(labels) if j!=k]
        for p in matchings(rest); push!(out,vcat([(labels[1],labels[k])],p)); end
    end
    out
end
function verify_relations()
    N=6; tested=0
    for m in 0:N-1,n in 0:N-1
        @assert pairproduct([(m,n)])==pairproduct([(n,m)])
    end
    for a in 0:N-1,b in a:N-1,c in b:N-1,d in c:N-1,e in d:N-1,f in e:N-1
        v=Dict{Int,Int}()
        ps=matchings([a,b,c,d,e,f]); @assert length(ps)==15
        for path in ps,(state,coefficient) in pairproduct(path)
            v[state]=get(v,state,0)+coefficient
        end
        @assert all(iszero,values(v));tested+=1
    end
    result=Dict("status"=>"PASS_EXACT_INTEGER_RELATIONS","orbital_count"=>N,
        "pair_symmetry_checks"=>N*N,"six_index_multisets"=>tested,
        "matchings_per_relation"=>15,
        "relation"=>"sum over all 15 perfect matchings P_ab P_cd P_ef = 0; plus signs after fermionic antisymmetry",
        "limitation"=>"Checks cubic relations; no claim that a scalable standardization algorithm has been implemented")
    open(joinpath(@__DIR__,"relation_results.toml"),"w") do io; TOML.print(io,result); end
    println(result)
end
verify_relations()
