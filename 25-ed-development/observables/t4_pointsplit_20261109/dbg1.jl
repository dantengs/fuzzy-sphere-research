include(raw"X:\research\fuzzy sphere\DQCP\fuzzysphere_template_src\src\Tcc.jl")
using .Tcc, FuzzifiED, LinearAlgebra, Printf
include(joinpath(@__DIR__, "pointsplit.jl")); using .PointSplit
FuzzifiED.SilentStd = true
N = 4; WB = PointSplit.weight_basis()
for c in PointSplit.BLOCKS
  M = WB[c][1][1]; parts, ph = PointSplit.component_parts(N, M); dobs = PointSplit.direct_obs(N, M)
  for (l,m) in ((0,0),(2,1),(3,0))
    cpd = PointSplit.component_cpd(parts, l)
    d = PointSplit.tdict(GetComponent(dobs,l,m)/ph); e = PointSplit.tdict(PointSplit.expanded_terms(N,cpd,l,m))
    ks = collect(intersect(keys(d),keys(e)))
    r = [e[k]/d[k] for k in ks]
    # classify keys by flavour pattern
    rr = Dict{Any,Vector{ComplexF64}}()
    for k in ks
      fl = Tuple(sort([ (k[2i-1], (k[2i]-1)%4+1) for i in 1:length(k)÷2]))
      push!(get!(rr, fl, ComplexF64[]), e[k]/d[k])
    end
    println("c=$c l=$l m=$m  missing=$(length(setdiff(keys(d),keys(e)))) extra=$(length(setdiff(keys(e),keys(d))))")
    for (fl,v) in sort(collect(rr), by=x->string(x[1]))
      println("   ", fl, "  ratios ", unique(round.(v; digits=8)))
    end
  end
end
