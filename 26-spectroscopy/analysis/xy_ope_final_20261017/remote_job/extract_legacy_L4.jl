# Tiny cached-overlap postprocessing only: no spaces, eigensolves, or matvecs.
include("/nfs/work/researcher/Tcc_v0.0.1_20261011/code_v027/v027/Tcc_v0.0.1/src/Tcc.jl")
using .Tcc, TOML, LinearAlgebra
B="/nfs/work/researcher/Tcc_v0.0.1_20261011"
R="/nfs/work/researcher/Tcc_XY_Final_20261017"
run="$B/results/supp_v027_20261016/N10"
o=TOML.parsefile("$B/results/ope3_20261016/N10_L4/ope3.toml")
x=Tcc._checked_load("$run/kk/projections/s0_s0_L0.ckpt")
z=Tcc._checked_load("$run/kk/projections/s0_s0_L4.ckpt")
e=Tcc._checked_load("$R/N10/edges/s0_s0_gamma2_r4.ckpt")
@assert e.identity.source_sha==x.source_sha && e.identity.target_sha==z.source_sha
function mode(p,c,j)
    hit=only(filter(t->t[1]==0.25,p.threshold_channels))
    ch=only(filter(q->q.C2==c,last(hit)))
    @assert j<=size(ch.Q,2)
    v=zeros(length(p.source_E));v[ch.source_ids]=ch.Q[:,j]
    (v=v,E=ch.energies[j],sigma=ch.energy_mixing_residual[j])
end
delta(E)=o["alpha"]*(E-o["E0"])
specs=[(5,1,9,2,"14_l0#1","30_l4#2",sqrt(5/7)),
       (5,1,2,1,"14_l0#1","5_l4#1",2/sqrt(5)),
       (5,1,2,2,"14_l0#1","5_l4#2",2/sqrt(5)),
       (5,2,9,2,"14_l0#2","30_l4#2",sqrt(5/7)),
       (5,2,2,1,"14_l0#2","5_l4#1",2/sqrt(5)),
       (5,2,2,2,"14_l0#2","5_l4#2",2/sqrt(5)),
       (0,2,2,1,"1_l0#2","5_l4#1",1.0),
       (0,2,2,2,"1_l0#2","5_l4#2",1.0),
       (9,1,5,1,"30_l0#1","14_l4#1",sqrt(5/7)),
       (9,1,5,2,"30_l0#1","14_l4#2",sqrt(5/7)),
       (14,1,9,2,"55_l0#1","30_l4#2",sqrt(2/3)),
       (2,1,5,1,"5_l0#1","14_l4#1",2/sqrt(5)),
       (2,1,5,2,"5_l0#1","14_l4#2",2/sqrt(5))]
lines=["N,insertion,X,Y,X_Delta,Y_Delta,X_sigmaE,Y_sigmaE,source_discarded_weight,matrix_element,normalization,CG,c_l,lambda_trace,status"]
for (cx,jx,cz,jz,lx,lz,cg) in specs
    a=mode(x,cx,jx);b=mode(z,cz,jz)
    weight=sum(abs2,a.v[setdiff(eachindex(a.v),e.scols)];init=0.0)
    @assert weight<=1e-6
    me=dot(b.v,e.overlaps[1]*a.v[e.scols]);cl=sqrt(315/8)
    value=cl*abs(me)/(o["phi_normalization"]*cg)
    push!(lines,join(Any[10,"phi_l4",lx,lz,delta(a.E),delta(b.E),a.sigma,b.sigma,weight,me,o["phi_normalization"],cg,cl,value,"cached_existing_overlap_no_new_action"],","))
end
open(io->foreach(l->println(io,l),lines),"$R/N10/legacy_L4_completion.csv","w")
println("LEGACY_L4_COMPLETION_PASS rows=13")
