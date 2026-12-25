using LinearAlgebra, Serialization, TOML, Random, Statistics
const ROOT=normpath(joinpath(@__DIR__,".."))
pushfirst!(LOAD_PATH,joinpath(ROOT,"packages"));pushfirst!(LOAD_PATH,joinpath(ROOT,"models"))
using FuzzySphereCore
import SO5DQCP
const D=SO5DQCP
BLAS.set_num_threads(1)
function check(reference,out,N)
    mkpath(out);ref=deserialize(reference)
    s=D.build_sector(N);U=D.compact_isometry(s)
    A=D.hamiltonian(s,-0.8904;compact=true,isometry=U,parallel=true)
    B=action_workspace(A)
    for ts in B.full.owners, i in eachindex(ts)
        t=ts[i]
        left=t.left isa Transpose ? Matrix(t.left) : t.left
        right=t.right isa Transpose ? Matrix(t.right) : t.right
        ts[i]=D.Contraction(t.input,t.coefficient,left,right,t.scratch)
    end
    x=randn(MersenneTwister(31),size(A,1));x/=norm(x);y=similar(x)
    mul!(y,A,x);mul!(y,B,x)
    ta=Float64[];tb=Float64[]
    for _ in 1:12
        push!(tb,@elapsed mul!(y,B,x));push!(ta,@elapsed mul!(y,A,x))
    end
    X=hcat(ref.V,randn(MersenneTwister(32),size(A,1),4))
    W=apply(A,X)
    r=Dict("N"=>N,"threads"=>Threads.nthreads(),
        "retained_bytes_saved"=>Base.summarysize(B)-Base.summarysize(A),
        "lazy_mul_allocated"=>minimum(@allocated(mul!(y,A,x)) for _ in 1:3),
        "materialized_mul_allocated"=>minimum(@allocated(mul!(y,B,x)) for _ in 1:3),
        "materialized_action_median_seconds"=>median(tb),"lazy_action_median_seconds"=>median(ta),
        "action_max_difference"=>maximum(abs,W-apply(B,X)),
        "reference_action_max_difference"=>maximum(abs,W-ref.H*X),
        "reference_low_energy_max_difference"=>maximum(abs,eigvals(Hermitian(ref.V'*W[:,1:length(ref.E)]))-ref.E))
    open(joinpath(out,"comparison.toml"),"w") do io;TOML.print(io,r;sorted=true);end
    TOML.print(stdout,r;sorted=true)
    @assert r["action_max_difference"]<1e-10
    @assert r["reference_action_max_difference"]<1e-9
    @assert r["reference_low_energy_max_difference"]<1e-9
end
check(ARGS[1],ARGS[2],length(ARGS)>2 ? parse(Int,ARGS[3]) : 8)
