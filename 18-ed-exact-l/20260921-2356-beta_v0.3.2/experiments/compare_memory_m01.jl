using LinearAlgebra, Serialization, TOML
BLAS.set_num_threads(1)
before,after,out=ARGS
a=deserialize(joinpath(before,"physics.jls"))
b=deserialize(joinpath(after,"physics.jls"))
ma=TOML.parsefile(joinpath(before,"metrics.toml"))
mb=TOML.parsefile(joinpath(after,"metrics.toml"))
overlap_error=0.0
first=1
while first<=length(a.E)
    last=first
    while last<length(a.E) && abs(a.E[last+1]-a.E[first])<5e-7;last+=1;end
    ids=first:last
    global overlap_error=max(overlap_error,maximum(abs.(svdvals(a.V[:,ids]'*b.V[:,ids]).-1)))
    global first=last+1
end
r=Dict("sector_bytes_saved"=>ma["sector_graph_bytes"]-mb["sector_graph_bytes"],
    "action_bytes_saved"=>ma["action_graph_bytes"]-mb["action_graph_bytes"],
    "complete_compact_H_max_difference"=>maximum(abs,a.H-b.H),
    "complete_compact_spectrum_max_difference"=>maximum(abs,a.all_E-b.all_E),
    "C2_label_max_difference"=>maximum(abs,a.labels-b.labels),
    "energy_cluster_subspace_error"=>overlap_error,
    "max_H_absolute_residual"=>maximum(b.hres),
    "max_full_C2_residual"=>maximum(b.cres),
    "baseline_transition_entries"=>ma["transition_entries"],
    "fixed_transition_entries"=>mb["transition_entries"],
    "N"=>mb["N"],"tested_states"=>length(b.E))
open(out,"w") do io;TOML.print(io,r;sorted=true);end
TOML.print(stdout,r;sorted=true)
@assert r["complete_compact_H_max_difference"]<1e-12
@assert r["complete_compact_spectrum_max_difference"]<1e-10
@assert r["energy_cluster_subspace_error"]<1e-8
@assert r["C2_label_max_difference"]<1e-8
@assert r["max_H_absolute_residual"]<1e-8
@assert r["max_full_C2_residual"]<2e-5
@assert r["fixed_transition_entries"]==0 && r["sector_bytes_saved"]>0
