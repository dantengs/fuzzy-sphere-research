using LinearAlgebra, Serialization, TOML, Random
const ROOT=normpath(joinpath(@__DIR__,".."))
pushfirst!(LOAD_PATH,joinpath(ROOT,"packages"));pushfirst!(LOAD_PATH,joinpath(ROOT,"models"))
using FuzzySphereCore
import SO5DQCP
BLAS.set_num_threads(1)
function old_mul!(y,A,x)
    source=zeros(ComplexF64,size(A.source,1));target=zeros(ComplexF64,size(A.target,1))
    mul!(source,A.source,x);target .= apply(A.operator,source)
    mul!(y,adjoint(A.target),target)
end
function check(reference,out,N)
    mkpath(out);ref=deserialize(reference)
    s=SO5DQCP.build_sector(N);U=SO5DQCP.compact_isometry(s)
    A=IsometryAction(SO5DQCP.hamiltonian(s,-0.8904;parallel=true),U)
    x=randn(MersenneTwister(9),ComplexF64,size(A,2));x/=norm(x);y=similar(x)
    old_mul!(y,A,x);truth=copy(y);mul!(y,A,x)
    oldbytes=minimum(@allocated(old_mul!(y,A,x)) for _ in 1:3)
    newbytes=minimum(@allocated(mul!(y,A,x)) for _ in 1:3)
    r=Dict("N"=>N,"threads"=>Threads.nthreads(),
        "old_allocated_bytes"=>oldbytes,"new_allocated_bytes"=>newbytes,
        "action_error"=>norm(y-truth),"reference_action_error"=>norm(y-ref.H*x))
    open(joinpath(out,"comparison.toml"),"w") do io;TOML.print(io,r;sorted=true);end
    TOML.print(stdout,r;sorted=true)
    @assert r["action_error"]<1e-10 && r["reference_action_error"]<1e-10
    @assert newbytes<oldbytes
end
check(ARGS[1],ARGS[2],length(ARGS)>2 ? parse(Int,ARGS[3]) : 8)
