using Serialization,TOML,LinearAlgebra
function compare(base,new,out)
    a=TOML.parsefile(joinpath(base,"summary.toml"));b=TOML.parsefile(joinpath(new,"summary.toml"))
    a["N"]==b["N"] && a["theta"]==b["theta"] || error("different physical parameters")
    r=Dict{String,Any}("N"=>a["N"],"theta"=>a["theta"],"scope"=>"Saved energies, C2 multiplicities, guards and observables; compact vectors from different gauges are not compared; full-space residuals checked separately")
    diffs=Dict(k=>abs(a[k]-b[k]) for k in ("alpha","delta_s","ope_original","ope_raw_projected","ope_expanded_target","ope_expanded_source","K2_target_window_difference"))
    maximum(values(diffs))<2e-6 || error("physical observable mismatch")
    r["observables_absolute_difference"]=diffs
    for name in ("scalar","descendant","stress","vector","scalar_expanded","descendant_expanded")
        x=deserialize(joinpath(base,name*".jls"));y=deserialize(joinpath(new,name*".jls"))
        length(x.E)==length(y.E) || error("state-count mismatch $name")
        available=trues(length(y.E));energy=0.0;casimir=0.0
        for i in eachindex(x.E)
            ids=findall(j->available[j] && abs(x.C2[i]-y.C2[j])<2e-5,eachindex(y.E))
            isempty(ids) && error("C2 multiplicity mismatch $name")
            j=ids[argmin(abs.(y.E[ids].-x.E[i]))];available[j]=false
            energy=max(energy,abs(x.E[i]-y.E[j]));casimir=max(casimir,abs(x.C2[i]-y.C2[j]))
        end
        energy<2e-7 || error("spectrum mismatch $name")
        get(x,:guard_states,0)==get(y,:guard_states,0) || error("guard count mismatch $name")
        r[name]=Dict("states"=>length(x.E),"energy_max_difference"=>energy,"C2_max_difference"=>casimir,"guard_states"=>get(y,:guard_states,0))
    end
    r["complete"]=true;open(io->TOML.print(io,r;sorted=true),out,"w")
end
compare(ARGS...)
