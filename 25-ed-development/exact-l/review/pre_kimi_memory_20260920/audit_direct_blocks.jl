using LinearAlgebra, TOML
const REF=normpath(joinpath(@__DIR__,"..","..","docs","pre_kimi_c2c0c8c_reference"))
pushfirst!(LOAD_PATH,joinpath(REF,"packages"));pushfirst!(LOAD_PATH,joinpath(REF,"models"))
import SO5DQCP
const D=SO5DQCP
BLAS.set_num_threads(1)
N=isempty(ARGS) ? 8 : parse(Int,ARGS[1])
function direct_block(t,outlayout,inlayout,kind;lam=0,active=:a)
    R=zeros(outlayout.dim,inlayout.dim);K=2*(t.N-1)
    for input in inlayout.states, output in outlayout.states
        B=kind==:density ? D.cluster_density(t,output,input,lam,active) :
          kind==:pair_scalar ? D.cluster_pair_scalar(t,output,input,K) :
          kind==:create ? D.cluster_pair_create(t,output,input,K) :
          kind==:annih ? D.cluster_pair_annih(t,output,input,K) : error("kind")
        B===nothing && continue
        maximum(abs,B)>1e-14 || continue
        r=outlayout.offsets[D.cluster_key(output)];c=inlayout.offsets[D.cluster_key(input)]
        @views R[r+1:r+size(B,1),c+1:c+size(B,2)] .+= B
    end
    R
end
println("building N=",N);flush(stdout)
s=D.build_sector(N);lazy=s.transition_sector;t=lazy.tower
layouts=D.build_cluster_layouts(s.channels)
ordered=sort(collect(values(layouts));by=x->x.dim,rev=true)
cases=Any[]
for layout in ordered[1:min(3,length(ordered))]
    for kind in (:density,:pair_scalar)
        push!(cases,(layout,layout,kind,kind==:density ? 2 : 0,:a))
    end
end
transfers=[(o,i) for o in ordered for i in ordered if o.key[1]==i.key[1]+1 && o.key[2]==i.key[2]+1 && D.triangle(i.key[3],2*(N-1),o.key[3])]
sort!(transfers;by=x->x[1].dim*x[2].dim,rev=true)
for (o,i) in transfers[1:min(3,length(transfers))]
    push!(cases,(o,i,:create,0,:a));push!(cases,(i,o,:annih,0,:a))
end
refs=[D.assemble_transition_block(lazy,o,i,kind;lam,active) for (o,i,kind,lam,active) in cases]
table_bytes=Base.summarysize(lazy.transitions)
for name in fieldnames(typeof(lazy.transitions));empty!(getfield(lazy.transitions,name));end
println("direct reconstruction without transition tables");flush(stdout)
rows=Dict{String,Any}[]
for (case,R) in zip(cases,refs)
    o,i,kind,lam,active=case
    B=direct_block(t,o,i,kind;lam,active)
    err=norm(B-R)/max(norm(R),eps())
    err<=1e-12 || error("reconstruction mismatch $kind $err")
    times=Float64[];bytes=Int[]
    for _ in 1:3
        result=@timed direct_block(t,o,i,kind;lam,active)
        push!(times,result.time);push!(bytes,result.bytes)
    end
    push!(rows,Dict("kind"=>string(kind),"rows"=>size(R,1),"cols"=>size(R,2),
        "nonzero"=>!iszero(norm(R)),"relative_error"=>err,
        "payload_bytes"=>sizeof(R),"warm_seconds_min"=>minimum(times),
        "allocated_bytes_min"=>minimum(bytes)))
end
result=Dict("N"=>N,"tower_graph_bytes"=>Base.summarysize(t),
    "discarded_transition_table_graph_bytes"=>table_bytes,"cases"=>rows,
    "scope"=>"Sampled largest-layout blocks rebuilt from tower/RMEs after clearing cluster transition tables. Not a whole-H streaming implementation, ED benchmark, RSS measurement, or N11 performance claim.")
open(joinpath(@__DIR__,"N$(N)_direct_blocks.toml"),"w") do io;TOML.print(io,result;sorted=true);end
TOML.print(stdout,result;sorted=true)
