using LinearAlgebra, Random, TOML
const REF = normpath(joinpath(@__DIR__, "..", "..", "docs", "pre_kimi_c2c0c8c_reference"))
pushfirst!(LOAD_PATH, joinpath(REF, "packages"))
pushfirst!(LOAD_PATH, joinpath(REF, "models"))
using FuzzySphereCore
import SO5DQCP
BLAS.set_num_threads(1)
const D = SO5DQCP
N = isempty(ARGS) ? 6 : parse(Int, ARGS[1])
payload(matrices) = sum(sizeof, matrices; init=0)
function unique_matrices(matrices)
    seen=IdDict{Any,Nothing}()
    for a in matrices; seen[a]=nothing; end
    collect(keys(seen))
end
function workspace_bytes(A)
    B=A isa D.CompactAction ? A.full : A
    scratch=unique_matrices([t.scratch for ts in B.owners for t in ts])
    total=payload(B.inputs)+payload(B.outputs)+payload(scratch)
    A isa D.CompactAction && (total+=sizeof(A.input)+sizeof(A.output)+payload(A.buffers))
    total
end
println("build N=",N); flush(stdout)
t=time(); s=D.build_sector(N); U=D.compact_isometry(s)
println("sector_ready seconds=",time()-t); flush(stdout)
f=D.affine_family(s;compact=true,isometry=U)
A=at(f,-0.915)
x=randn(MersenneTwister(42),size(A,1));x/=norm(x)
y=A*x
tasks=s.transfer_forward_tasks
referenced=[m for task in tasks for m in (task.R13,task.R24)]
transfers_unique=unique_matrices(referenced)
r=Dict{String,Any}(
 "commit"=>"c2c0c8cc03129e1f00e83d6240d18a4d8fcee59c",
 "N"=>N,"full_exact_l_dim"=>s.dim,"compact_dim"=>size(A,1),
 "sector_graph_bytes"=>Base.summarysize(s),
 "family_graph_bytes"=>Base.summarysize(f),
 "family_and_active_graph_bytes"=>Base.summarysize((f,A)),
 "one_active_workspace_payload_bytes"=>workspace_bytes(A),
 "family_component_workspaces_payload_bytes"=>sum(workspace_bytes,f.terms),
 "transition_table_graph_bytes"=>Base.summarysize(s.transition_sector.transitions),
 "forward_task_count"=>length(tasks),
 "reverse_matrix_copies_per_action"=>length(referenced),
 "reverse_unique_source_matrices"=>length(transfers_unique),
 "reverse_copied_payload_bytes_per_action"=>payload(referenced),
 "reverse_unique_transpose_payload_bytes"=>payload(transfers_unique),
 "basis_channel_alias"=>(s.channels===s.transition_sector.channels))
before=Base.summarysize((f,A))
tables=s.transition_sector.transitions
for name in fieldnames(typeof(tables)); empty!(getfield(tables,name));end
after=Base.summarysize((f,A)); y2=A*x
r["transition_release_graph_reduction_bytes"]=before-after
r["action_relative_error_after_transition_release"]=norm(y2-y)/max(norm(y),eps())
println("casimir_build");flush(stdout)
C=D.so5_casimir(s)
r["casimir_terms"]=length(C.terms)
r["graph_bytes_added_by_casimir"]=Base.summarysize((f,A,C))-Base.summarysize((f,A))
r["scope"]="N-small retained object graph and array payload, NOT RSS or N11 scaling. Clears transition tables only in disposable audit objects. No production solver modified."
open(joinpath(@__DIR__,"N$(N)_retention.toml"),"w") do io; TOML.print(io,r;sorted=true);end
TOML.print(stdout,r;sorted=true)
