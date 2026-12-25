using TOML
out=ARGS[1]
a=TOML.parsefile(joinpath(out,"reduced/report.toml"))
b=TOML.parsefile(joinpath(out,"baseline/baseline.toml"))
err=maximum(abs.(a["target_energies"]-b["target_energies"]))
result=Dict("target"=>"N8 Ne16 L2 C+ SO5 singlet lowest six, g=-0.8904","max_energy_difference"=>err,
    "status"=>err<2e-8 ? "PASS_LOW_SPECTRUM_COMPARISON" : "FAIL_LOW_SPECTRUM_COMPARISON",
    "scope"=>"Low-spectrum cross-check; not full multiplicity proof or resolution of historical 991/987 full-spectrum classification")
open(joinpath(out,"comparison.toml"),"w") do io;TOML.print(io,result);end
err<2e-8 || error("N8 spectra disagree")
println(result)
