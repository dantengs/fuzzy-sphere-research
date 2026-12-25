using Serialization
using LinearAlgebra
root=ARGS[1]
summary=open(deserialize,joinpath(root,"summary_s0_s0_s0_s1.ckpt","payload.jls"))
println("generator_coefficients=",summary.generator_coefficients)
println("alpha=",summary.calibration.alpha," delta_s=",summary.calibration.delta_s)
println("vacuum_leakage=",summary.calibration.fit.leakage)
println("fit_method=",summary.calibration.fit.method)
for (pair,channels) in sort(collect(summary.channels);by=first)
    println("PAIR ",pair)
    for channel in channels
        if channel.status=="projected_saved_window_only"
            println("C2=",channel.c2," source=",channel.source_count,
                    " target=",channel.target_count,
                    " k2=",channel.result.k2_values,
                    " margin=",channel.result.closure_margin,
                    " missing_window_max=",maximum(channel.missing_window_norm2))
        else
            println("C2=",channel.c2," status=",channel.status,
                    " source=",channel.source_count," target=",channel.target_count)
        end
    end
end
p=open(deserialize,joinpath(root,"pairs","s0_s0.ckpt","payload.jls"))
v=summary.calibration.vacuum_index
s=summary.calibration.singlet_index
d=summary.calibration.descendant_index
println("fit_gram_eigenvalues=",summary.calibration.fit.gram_eigenvalues)
println("vacuum_image_gram=",p.image_gram[:,:,v])
println("calibration_amplitudes=",[p.overlap_density[d,s],p.overlap_pair[d,s]])
println("vacuum_candidate_captured=",[sum(abs2,p.overlap_density[:,v]),
                                     sum(abs2,p.overlap_pair[:,v])])
for i in eachindex(p.source_energy)
    abs(p.source_c2[i])<1e-5 || continue
    println("SINGLET_SOURCE i=",i," E=",p.source_energy[i])
end
for i in eachindex(p.target_energy)
    abs(p.target_c2[i])<1e-5 || continue
    println("SINGLET_TARGET i=",i," E=",p.target_energy[i])
end
