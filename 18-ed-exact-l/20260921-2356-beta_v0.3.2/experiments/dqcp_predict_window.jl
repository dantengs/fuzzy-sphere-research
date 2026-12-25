# Provisional energy window; never publishes the final sector COMPLETE marker.
include(joinpath(@__DIR__,"dqcp_sector_pipeline.jl"))
N=parse(Int,ARGS[1]);sector=ARGS[2];output=abspath(ARGS[3]);theta=parse(Float64,ARGS[4])
history=TOML.parsefile(ARGS[5]);margin=parse(Float64,ARGS[6])
stage=sector*"_predicted";telemetry=joinpath(output,"telemetry",stage);mkpath(telemetry)
BLAS.set_num_threads(1);started=time()
seed=deserialize(joinpath(output,"basis.jls"))
println((stage="prepare_predicted",sector,event="start"));flush(stdout)
p=restore_sector(N,sector,output,seed)
cache=SpectrumCache(p.family)
prefetch=joinpath(output,sector*"_prefetch_cache.jls")
source=isfile(prefetch) ? prefetch : joinpath(output,sector*"_initial_cache.jls")
cache.states[theta]=deserialize(source)
anchor=deserialize(joinpath(output,"anchors","scalar.jls"))
lower=sort(filter(x->x["N"]<N,get(history,"runs",[]));by=x->x["N"])
if isempty(lower)
    budget=min(initial_budget(N,sector),size(first(p.family.terms),1))
    states=cached_lowest!(cache,theta;nev=budget,tol=1e-8,atol=1e-7,maxiter=1200,maxspace=max(160,8budget+32))
    details=Dict{String,Any}("mode"=>"count_fallback","budget"=>budget)
else
    nearest=last(lower);recent=lower[max(1,length(lower)-1):end]
    estimated_alpha=nearest["alpha"]
    upper_gap=maximum(3/x["alpha"] for x in recent)*(1+margin)
    delta=sector=="scalar" ? 5.0 : sector=="descendant" ? max(5.5,estimated_alpha*(anchor.E_singlet-anchor.E0)+3.5)+1 : 4.5
    cutoff=anchor.E0+delta*upper_gap/3
    println((stage="predicted_window",sector,cutoff,estimated_alpha,upper_gap,margin,event="start"));flush(stdout)
    states=cached_window(cache,theta,cutoff;borrow_vectors=true)
    details=Dict{String,Any}("mode"=>"energy_window","reference_N"=>nearest["N"],"estimated_alpha"=>estimated_alpha,
        "upper_stress_gap"=>upper_gap,"margin"=>margin,"delta_cut"=>delta,"energy_cutoff"=>cutoff,
        "guard_states"=>states.info.guard_states)
end
labels=labelled(states,p.observables.C2,at(p.family,theta))
H=SO5DQCP.hamiltonian(p.space,theta;parallel=true);C=p.observables.C2.operator
hr=Float64[];cr=Float64[]
for j in eachindex(labels.E)
    x=apply(p.U,view(labels.V,:,j))
    push!(hr,norm(apply(H,x)-labels.E[j]*x));push!(cr,norm(apply(C,x)-labels.C2[j]*x))
end
maximum(hr;init=0.)<2e-7 || error("predicted H residual failed")
maximum(cr;init=0.)<2e-5 || error("predicted C2 residual failed")
details["full_H_residuals"]=hr;details["full_C2_residuals"]=cr
details["states"]=length(labels.E);details["solved_states"]=length(cache.states[theta].E)
details["seconds"]=time()-started;details["scope"]="provisional; true stress window still required"
open(io->TOML.print(io,details;sorted=true),joinpath(telemetry,"prediction.toml"),"w")
# Keep prior fixed-count work intact; the existing window reader consumes prefetch.
if isfile(prefetch)
    cp(prefetch,joinpath(output,sector*"_budget_before_prediction_"*string(time_ns())*".jls"))
end
write_atomic_jls(joinpath(output,sector*"_predicted_cache.jls"),cache.states[theta])
write_atomic_jls(prefetch,cache.states[theta])
write_atomic_text(joinpath(telemetry,"COMPLETE"),string(Dates.now())*"\n")
println((stage="predicted_window_complete",sector,states=length(labels.E),solved_states=length(cache.states[theta].E)));flush(stdout)
