using LinearAlgebra, Serialization, TOML, Random, Statistics
const ROOT=normpath(joinpath(@__DIR__,".."))
pushfirst!(LOAD_PATH,joinpath(ROOT,"packages"));pushfirst!(LOAD_PATH,joinpath(ROOT,"models"))
using FuzzySphereCore
import SO5DQCP
const D=SO5DQCP
BLAS.set_num_threads(1)
function old_observable(A,x)
    y=zeros(ComplexF64,size(A,1));xr=real.(x);xi=imag.(x)
    for (c,B) in A.terms
        y .+= c.*(B*xr)
        any(!iszero,xi) && (y .+= (im*c).*(B*xi))
    end
    y
end
function old_casimir(C,x)
    y=zeros(ComplexF64,size(C,1))
    for (f,b) in C.terms;y .+= old_observable(b,old_observable(f,x));end
    y
end
function check(reference,out,N)
    mkpath(out);ref=deserialize(reference)
    s=D.build_sector(N);U=D.compact_isometry(s);C=D.so5_casimir(s;parallel=true)
    x=randn(MersenneTwister(7),ComplexF64,s.dim);x/=norm(x);y=similar(x)
    truth=old_casimir(C,x);mul!(y,C,x)
    oldbytes=minimum(@allocated(old_casimir(C,x)) for _ in 1:3)
    newbytes=minimum(@allocated(mul!(y,C,x)) for _ in 1:3)
    V=apply(U,ref.V);CV=apply(C,V)
    r=Dict("N"=>N,"threads"=>Threads.nthreads(),"full_dimension"=>s.dim,
        "old_allocated_bytes"=>oldbytes,"new_allocated_bytes"=>newbytes,
        "complex_C2_action_error"=>norm(y-truth),
        "real_C2_action_error"=>norm(C*real.(x)-old_casimir(C,real.(x))),
        "max_full_C2_residual"=>maximum(norm(CV[:,j]-ref.labels[j]*V[:,j]) for j in eachindex(ref.E)))
    open(joinpath(out,"comparison.toml"),"w") do io;TOML.print(io,r;sorted=true);end
    TOML.print(stdout,r;sorted=true)
    @assert r["complex_C2_action_error"]<1e-10
    @assert r["real_C2_action_error"]<1e-10
    @assert r["max_full_C2_residual"]<2e-5
    @assert newbytes<oldbytes
end
check(ARGS[1],ARGS[2],length(ARGS)>2 ? parse(Int,ARGS[3]) : 8)
