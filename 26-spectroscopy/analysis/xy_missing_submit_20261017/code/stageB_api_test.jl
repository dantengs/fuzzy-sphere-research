include(get(ENV,"TCC_SOURCE_FILE","/nfs/work/researcher/Tcc_v0.0.1_20261011/code_v027/v027/Tcc_v0.0.1/src/Tcc.jl"))
using .Tcc, LinearAlgebra
@assert string(Tcc.TCC_VERSION)=="0.2.7"
for name in (:kk_classify,:_target_window,:_complement_check,:_ope3_edge,:segment_ph_maps,:comp_parity,:polish_c2!)
    @assert isdefined(Tcc,name)
end
S=(E=[1.0,3.0],C2=[2.0,2.0],parity=[0,0])
M=[0.0 0.0;0.0 1.0]
G=zeros(2,2,2)
for j in 1:2;G[1,1,j]=sum(abs2,M[:,j]);end
edge(lf)=(lf=lf,target_E=[0.0,2.0],target_C2=[2.0,2.0],target_frontier=10.0,
          target_parities=[0],energy_atol=1e-8,overlaps=[M,zero(M)],image_gram=G)
ch=only(Tcc.kk_classify([edge(1)],S,0,[1.0,0.0];threshold=.25))
@assert ch.source_ids==[1,2] && isempty(ch.excluded_ids) && isempty(ch.missing_L)
@assert size(ch.Q)==(2,1) && abs(ch.energies[1]-1)<1e-14
@assert abs(ch.Q[2,1])<1e-14 && norm(ch.Q'*ch.K2*ch.Q)<1e-14
bad=only(Tcc.kk_classify([edge(3),edge(4)],S,4,[1.0,0.0];threshold=.25))
@assert bad.Q===nothing && 5 in bad.missing_L
good=only(Tcc.kk_classify([edge(3),edge(4),edge(5)],S,4,[1.0,0.0];threshold=.25))
@assert size(good.Q)==(2,1)
println("STAGEB_REAL_API_TEST_PASS frozen_KK_classify_lowering_mask_and_L5_guard")
