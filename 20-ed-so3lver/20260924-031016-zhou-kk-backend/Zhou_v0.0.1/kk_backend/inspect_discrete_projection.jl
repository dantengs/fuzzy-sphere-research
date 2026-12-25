using Serialization
using LinearAlgebra
root=ARGS[1]
p=open(deserialize,joinpath(root,"pairs","s0_s0.ckpt","payload.jls"))
old_target_energies=[19.669014621794513,22.892479357865348,23.222436465809345]
ids=[argmin(abs.(p.target_energy .- e)) for e in old_target_energies]
all(abs(p.target_energy[i]-e)<1e-8 for (i,e) in zip(ids,old_target_energies)) ||
    error("Historical target energy match failed")
v=argmin(p.source_energy)
A=hcat(p.overlap_density[ids,v],p.overlap_pair[ids,v])
G=real(A'*A)
println("old_target_ids=",ids)
println("old_target_energies=",p.target_energy[ids])
println("projected_vacuum_gram=",G)
println("projected_gram_eigenvalues=",eigvals(Hermitian(G)))
println("individual_target_amplitudes=",A)
println("full_vacuum_gram=",p.image_gram[:,:,v])
old_source_energies=[13.317396353877824,17.915367585776476,
                     21.526308702185347,22.904737642372975]
source_ids=[argmin(abs.(p.source_energy .- e)) for e in old_source_energies]
all(abs(p.source_energy[i]-e)<1e-8 for (i,e) in zip(source_ids,old_source_energies)) ||
    error("Historical source energy match failed")
println("old_source_ids=",source_ids)
println("old_source_energies=",p.source_energy[source_ids])
summary=open(deserialize,joinpath(root,"summary_s0_s0_s0_s1.ckpt","payload.jls"))
for (label,c) in (("old_coefficients",[-678.8481390009334,647.4376803695202]),
                  ("pilot_coefficients",summary.generator_coefficients))
    K=c[1]*p.overlap_density[ids,source_ids]+c[2]*p.overlap_pair[ids,source_ids]
    K .*= [p.target_energy[t]<p.source_energy[s]-1e-10 for t in ids,s in source_ids]
    println(label," strict_old_window_k2=",real.(eigvals(Hermitian(3*K'*K))))
end
