using Serialization
using LinearAlgebra
partial_root,scalar_root,target_root=ARGS
one=open(deserialize,joinpath(partial_root,"components","s1_s1_L2_to_L1.ckpt","payload.jls"))
two=open(deserialize,joinpath(partial_root,"components","s1_s1_L2_to_L2.ckpt","payload.jls"))
scalar=open(deserialize,joinpath(scalar_root,"summary.ckpt","payload.jls"))
target=open(deserialize,joinpath(target_root,"blocks","s1_s1_L2","result_h.ckpt","payload.jls"))
source_ids=findall(i->abs(one.source_c2[i]-14)<1e-5,eachindex(one.source_c2))
source_E=one.source_energy[source_ids]
old_ids=findall(i->abs(two.target_c2[i]-14)<1e-5,eachindex(two.target_c2))
old_E=two.target_energy[old_ids]
new_E=[r.energy for r in target.rows if abs(r.c2-14)<1e-5]
length(source_ids)==2 && length(source_E)==2 && !isempty(old_ids) ||
    error("Wrong source/old-target map")
all(minimum(abs.(new_E .- e))<1e-8 for e in old_E) ||
    error("Old L2 C2=14 target missing from extended target")
c=scalar.generator_coefficients
mask1=[one.target_energy[i]<source_E[j]-1e-10 for i in
       findall(x->abs(x-14)<1e-5,one.target_c2),j in eachindex(source_E)]
mask2=[two.target_energy[i]<source_E[j]-1e-10 for i in old_ids,j in eachindex(source_E)]
size(mask1,2)==size(mask2,2)==length(source_E) || error("Global/local column mapping differs")
K2old=(c[1]*two.overlap_density[old_ids,source_ids]+c[2]*two.overlap_pair[old_ids,source_ids]).*mask2
println("PASS C214 source_global_ids=$source_ids source_local_columns=",collect(eachindex(source_E)),
        " source_E=$source_E old_target_E=$old_E new_target_C2_14_E=$new_E")
println("PASS MASK dims_L1=$(size(mask1)) dims_L2=$(size(mask2))",
        " old_common_L2_Gram=",K2old'*K2old)
