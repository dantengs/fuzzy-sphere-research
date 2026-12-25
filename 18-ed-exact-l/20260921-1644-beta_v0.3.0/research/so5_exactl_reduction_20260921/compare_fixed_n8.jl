using TOML
oldroot,newroot=ARGS
rows=[]
for target in ("singlet","vector","tensor")
    old=TOML.parsefile(joinpath(oldroot,target,"report.toml"))
    new=TOML.parsefile(joinpath(newroot,target,"report.toml"))
    expected="PASS_N8_IRREP_LOWEST_SIX_WITH_GUARD"
    old["status"]==new["status"]==expected || error("$target did not pass both runs")
    for key in ("N","L","C","q1","q2","X1","X2","X","rank","C2_eigenvalue","coupling")
        old[key]==new[key] || error("$target mismatch in $key")
    end
    err=maximum(abs.(old["target_energies"]-new["target_energies"]))
    err<2e-8 || error("$target spectrum mismatch $err")
    maximum(new["original_space_H_absolute_residuals"])<=2e-8 || error("$target raw H residual")
    new["C2_raw_max_column_residual"]<1e-8 || error("$target raw C2 residual")
    push!(rows,Dict("target"=>target,"rank"=>new["rank"],"max_energy_difference"=>err,
        "raw_H_residual"=>maximum(new["original_space_H_absolute_residuals"]),
        "raw_C2_residual"=>new["C2_raw_max_column_residual"]))
end
result=Dict("status"=>"PASS_FIXED_N8_THREE_IRREP_COMPARISON","results"=>rows,
    "scope"=>"Same C+/L2 low spectra and ranks; not proof of full spectral multiplicity. Performance and eigen-thread effects are reported separately.")
open(joinpath(newroot,"fixed_comparison.toml"),"w") do io;TOML.print(io,result);end
TOML.print(stdout,result)
