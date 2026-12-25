# Reuse the existing exact integer character engine at the actual target N.
using TOML
include(joinpath(@__DIR__,"../so5_reduced_20260921/dimensions.jl"))
out=abspath(ARGS[1]);mkpath(out)
result=calculate(10,out)
prior=TOML.parsefile(joinpath(@__DIR__,"../all_so_blocks_N9_N12_20260921/fresh_characters/dimensions_N10.toml"))
key(r)=(r["L"],Tuple(r["highest_weight"]))
expected=Dict(key(r)=>r["multiplicity"] for r in prior["all_irreps"])
actual=Dict(key(r)=>r["multiplicity"] for r in result["all_irreps"])
actual==expected || error("Fresh N10 integer character differs from saved independently checked reference")
open(joinpath(out,"verification.toml"),"w") do io
    TOML.print(io,Dict("status"=>"PASS_FRESH_N10_EXACT_CHARACTERS",
        "all_irrep_rows"=>length(actual),"fock_dimension"=>result["fock_dimension"],
        "N"=>10,"Ne"=>20,"Hamiltonian_constructed"=>false,
        "explicit_projector_constructed"=>false,
        "scope"=>"All orbital L and SO5 multiplicities; finite C/X handled separately"))
end
println("PASS saved reference agrees for ",length(actual)," rows")
