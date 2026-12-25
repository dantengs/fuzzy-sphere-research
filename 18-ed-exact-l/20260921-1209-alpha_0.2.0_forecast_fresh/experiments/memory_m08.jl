using LinearAlgebra, Serialization, TOML
const ROOT=normpath(joinpath(@__DIR__,".."))
pushfirst!(LOAD_PATH,joinpath(ROOT,"packages"));pushfirst!(LOAD_PATH,joinpath(ROOT,"models"))
using FuzzySphereCore
import SO5DQCP
BLAS.set_num_threads(1)
old_apply!(Y,H,X)=(Y .= complex.(apply(H,real.(X)),apply(H,imag.(X))))
function check(reference,out,N)
    mkpath(out);ref=deserialize(reference)
    s=SO5DQCP.build_sector(N);H=SO5DQCP.hamiltonian(s,-0.8904;compact=true,parallel=true)
    X=complex.(ref.V,reverse(ref.V;dims=2));Y=similar(X)
    old_apply!(Y,H,X);truth=copy(Y);apply!(Y,H,X)
    oldbytes=minimum(@allocated(old_apply!(Y,H,X)) for _ in 1:3)
    newbytes=minimum(@allocated(apply!(Y,H,X)) for _ in 1:3)
    r=Dict("N"=>N,"threads"=>Threads.nthreads(),"columns"=>size(X,2),
        "old_allocated_bytes"=>oldbytes,"new_allocated_bytes"=>newbytes,
        "action_max_difference"=>maximum(abs,Y-truth),
        "reference_action_max_difference"=>maximum(abs,Y-ref.H*X),
        "allocating_apply_max_difference"=>maximum(abs,apply(H,X)-truth))
    open(joinpath(out,"comparison.toml"),"w") do io;TOML.print(io,r;sorted=true);end
    TOML.print(stdout,r;sorted=true)
    @assert r["action_max_difference"]<1e-10
    @assert r["reference_action_max_difference"]<1e-10
    @assert r["allocating_apply_max_difference"]<1e-10
    @assert newbytes<oldbytes
end
check(ARGS[1],ARGS[2],length(ARGS)>2 ? parse(Int,ARGS[3]) : 8)
