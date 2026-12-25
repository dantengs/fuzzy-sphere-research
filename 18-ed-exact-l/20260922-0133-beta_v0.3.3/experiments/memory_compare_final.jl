using LinearAlgebra, Serialization, TOML
BLAS.set_num_threads(1)
function compare(base,opt,out)
    old=TOML.parsefile(joinpath(base,"summary.toml"))
    new=TOML.parsefile(joinpath(opt,"summary.toml"))
    r=Dict{String,Any}("N"=>old["N"],"baseline_theta"=>old["theta"],"optimized_theta"=>new["theta"])
    old["N"]==new["N"] && old["theta"]==new["theta"] || error("physical parameters differ")
    r["observable_absolute_differences"]=Dict(k=>abs(old[k]-new[k]) for k in
        ("alpha","delta_s","ope_original","ope_raw_projected","ope_expanded_target","ope_expanded_source","K2_target_window_difference"))
    for name in ("scalar","descendant","stress","vector","scalar_expanded","descendant_expanded")
        a=deserialize(joinpath(base,name*".jls"));b=deserialize(joinpath(opt,name*".jls"))
        length(a.E)==length(b.E) || error("state count differs: $name")
        seen=falses(length(a.E));worst=0.;groups=0
        for i in eachindex(a.E)
            seen[i] && continue
            ia=findall(j->abs(a.E[j]-a.E[i])<2e-7 && abs(a.C2[j]-a.C2[i])<2e-5,eachindex(a.E))
            ib=findall(j->abs(b.E[j]-a.E[i])<2e-7 && abs(b.C2[j]-a.C2[i])<2e-5,eachindex(b.E))
            length(ia)==length(ib) || error("energy/C2 multiplicity differs: $name at $i")
            overlaps=svdvals(view(a.V,:,ia)'*view(b.V,:,ib))
            worst=max(worst,maximum(abs.(overlaps.-1);init=0.));seen[ia].=true;groups+=1
        end
        r[name]=Dict("states"=>length(a.E),"energy_max_difference"=>maximum(abs,a.E-b.E),
            "matched_energy_C2_clusters"=>groups,"maximum_cluster_overlap_defect"=>worst,
            "baseline_guard_states"=>a.guard_states,"optimized_guard_states"=>b.guard_states,
            "baseline_saved_H_residual"=>maximum(a.absolute_residuals;init=0.),
            "optimized_saved_H_residual"=>maximum(b.absolute_residuals;init=0.))
    end
    r["scope"]="Saved physical spectra, matched energy/C2 subspaces and KK/OPE; full-space residual files and resource telemetry are assessed separately"
    open(out,"w") do io;TOML.print(io,r;sorted=true);end
    TOML.print(stdout,r;sorted=true)
end
compare(ARGS[1],ARGS[2],ARGS[3])
