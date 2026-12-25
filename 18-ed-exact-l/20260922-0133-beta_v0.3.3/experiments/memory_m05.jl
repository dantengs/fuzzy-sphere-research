using LinearAlgebra, Serialization, TOML, Random
const ROOT=normpath(joinpath(@__DIR__,".."))
pushfirst!(LOAD_PATH,joinpath(ROOT,"packages"));pushfirst!(LOAD_PATH,joinpath(ROOT,"models"))
using FuzzySphereCore
import SO5DQCP
const D=SO5DQCP
BLAS.set_num_threads(1)
function check(reference,out,N)
    mkpath(out);ref=deserialize(reference)
    s=D.build_sector(N);U=D.compact_isometry(s)
    target=D.observable_sector(s;two_L=2)
    O=D.density_tensor(s,target;two_rank=2,two_M_source=0,two_M_target=0,
        flavour_weights=(1.,-1.,1.,-1.),parallel=true)
    x=randn(MersenneTwister(5),s.dim);x/=norm(x)
    y=O*x;z=randn(MersenneTwister(6),target.dim);z/=norm(z)
    # Independent contraction uses the original sector layouts and retained factors.
    input=[zeros(g.dim24,g.dim13) for g in s.groups]
    output=[zeros(g.dim24,g.dim13) for g in target.groups]
    D.gather_layout!(input,s,x)
    for (oi,ts) in enumerate(O.owners),t in ts
        output[oi] .+= t.coefficient.*(t.left*input[t.input]*transpose(t.right))
    end
    truth=zeros(target.dim);D.scatter_layout!(truth,target,output)
    C=D.so5_casimir(s;parallel=true);V=apply(U,ref.V);CV=apply(C,V)
    r=Dict("N"=>N,"threads"=>Threads.nthreads(),
        "tensor_graph_bytes"=>Base.summarysize(O),
        "tensor_plus_original_sectors_bytes"=>Base.summarysize((O,s,target)),
        "extra_graph_previously_pinned_bytes"=>Base.summarysize((O,s,target))-Base.summarysize(O),
        "rectangular_action_error"=>norm(y-truth),
        "adjoint_pairing_error"=>abs(dot(z,y)-dot(adjoint(O)*z,x)),
        "max_full_C2_residual"=>maximum(norm(CV[:,j]-ref.labels[j]*V[:,j]) for j in eachindex(ref.E)),
        "channels_shared"=>O.source.channels===s.channels,
        "groups_shared"=>O.source.groups===s.groups)
    open(joinpath(out,"comparison.toml"),"w") do io;TOML.print(io,r;sorted=true);end
    TOML.print(stdout,r;sorted=true)
    @assert r["rectangular_action_error"]<1e-10
    @assert r["adjoint_pairing_error"]<1e-10
    @assert r["max_full_C2_residual"]<2e-5
    @assert r["channels_shared"] && r["groups_shared"]
    @assert r["extra_graph_previously_pinned_bytes"]>0
end
check(ARGS[1],ARGS[2],length(ARGS)>2 ? parse(Int,ARGS[3]) : 8)
