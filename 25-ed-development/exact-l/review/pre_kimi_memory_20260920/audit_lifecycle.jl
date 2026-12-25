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
s=D.build_sector(N); U=D.compact_isometry(s)
f=D.affine_family(s;compact=true,isometry=U); A=at(f,-0.915)
B=D.hamiltonian(s,-0.915;compact=true,isometry=U)
x=randn(MersenneTwister(42),size(A,1)); x/=norm(x)
y=zeros(length(x)); z=similar(y)
mul!(y,A,x); mul!(z,B,x)
for i in 1:3; mul!(y,A,x); end
allocations=[@allocated(mul!(y,A,x)) for i in 1:5]
r=Dict("N"=>N,"family_plus_active_graph_bytes"=>Base.summarysize((f,A)),
"active_only_graph_bytes"=>Base.summarysize(A),
"family_extra_retained_bytes"=>Base.summarysize((f,A))-Base.summarysize(A),
"direct_vs_family_action_error"=>norm(y-z)/max(norm(y),eps()),
"warm_mul_allocated_bytes_min"=>minimum(allocations),
"warm_mul_allocated_bytes_max"=>maximum(allocations),
"scope"=>"Serial warmed mul! allocations and deduplicated retained graph. Not RSS, leak-growth or ED test.")
open(joinpath(@__DIR__,"N$(N)_lifecycle.toml"),"w") do io; TOML.print(io,r;sorted=true); end
TOML.print(stdout,r;sorted=true)
C=D.so5_casimir(s); cx=randn(MersenneTwister(43),ComplexF64,s.dim); cy=zeros(ComplexF64,s.dim)
for i in 1:3; mul!(cy,C,cx); end
ca=[@allocated(mul!(cy,C,cx)) for i in 1:5]
cr=Dict("N"=>N,"dimension"=>s.dim,"terms"=>length(C.terms),"output_payload_bytes"=>sizeof(cy),"warm_C_mul_allocated_bytes_min"=>minimum(ca),"warm_C_mul_allocated_bytes_max"=>maximum(ca),"scope"=>"Serial warmed full Casimir action on complex input. Allocation traffic, not peak RSS or leak.")
open(joinpath(@__DIR__,"N$(N)_casimir_allocations.toml"),"w") do io; TOML.print(io,cr;sorted=true); end
TOML.print(stdout,cr;sorted=true)
