using TOML
out=ARGS[1];N=parse(Int,ARGS[2])
new=TOML.parsefile(joinpath(out,"new","standalone_N$(N).toml"))
old=TOML.parsefile(joinpath(out,"baseline","baseline_N$(N).toml"))
@assert new["coupling"]==old["coupling"]
@assert new["target_dimension"]==old["singlet_dimension"]
error=maximum(abs.(sort(new["energies"])-sort(old["energies"])))
@assert error<2e-8
N==6 && @assert new["target_dimension"]==43
result=Dict("status"=>"PASS_COMPLETE_SINGLET_SPECTRUM","N"=>N,"spectrum_max_error"=>error,
    "target_dimension"=>new["target_dimension"],"compact_dimension"=>old["compact_dimension"],
    "new_phases"=>new["phases"],"baseline_phases"=>old["phases"],
    "resource_evidence"=>"new/resources.json and baseline/resources.json; separate fresh processes on same exclusive node")
open(joinpath(out,"comparison.toml"),"w") do io;TOML.print(io,result);end
write(joinpath(out,"COMPARISON_COMPLETE"),"complete singlet spectrum matched at unchanged coupling\n")
println(result)
