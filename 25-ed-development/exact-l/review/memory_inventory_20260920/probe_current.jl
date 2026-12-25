using LinearAlgebra, Random, TOML
const SRC=joinpath(@__DIR__,"current")
pushfirst!(LOAD_PATH,joinpath(SRC,"packages"));pushfirst!(LOAD_PATH,joinpath(SRC,"models"))
using FuzzySphereCore
import SO5DQCP
const D=SO5DQCP
BLAS.set_num_threads(1)
function measured(f)
    f();f();f()
    minimum([@allocated(f()) for _ in 1:5])
end
function main()
    s=D.build_sector(6);t=s.transition_sector.tower
    A=D.hamiltonian(s,-0.915)
    rng=MersenneTwister(22);x=randn(rng,s.dim); y=A*x
    z=complex.(x,randn(rng,s.dim));w=similar(z)
    r=Dict{String,Any}("scope"=>"Current frozen local dirty tree; disposable N6 objects only, not ED or RSS.","dimension"=>s.dim)
    r["transition_table_entries"]=sum(length(getfield(s.transition_sector.transitions,k)) for k in fieldnames(typeof(s.transition_sector.transitions)))
    r["pair_shards_bytes_before"]=Base.summarysize(D._PAIR_CREATE_SHARDS)
    r["pair_scalar_entries_before_cleanup"]=length(t.pair_scalar_cache)
    D.clear_atomic_caches!(t)
    r["pair_shards_bytes_after"]=Base.summarysize(D._PAIR_CREATE_SHARDS)
    r["pair_scalar_entries_after_cleanup"]=length(t.pair_scalar_cache)
    before=Base.summarysize(A)
    empty!(t.pair_scalar_cache)
    r["pair_scalar_release_graph_reduction_bytes"]=before-Base.summarysize(A)
    r["H_error_after_pair_scalar_release"]=norm(A*x-y)/max(norm(y),eps())
    r["complex_BlockAction_mul_allocated_min"]=measured(()->mul!(w,A,z))
    r["real_BlockAction_mul_allocated_min"]=measured(()->mul!(y,A,x))
    # Exact runtime semantics: Matrix(Q) from a thin QR is not assumed n*n.
    F=qr(randn(rng,100,4));r["materialized_qr_Q_shape"]=collect(size(Matrix(F.Q)))
    r["materialized_qr_Q_copy_slice_shape"]=collect(size(Matrix(F.Q)[:,1:4]))
    open(joinpath(@__DIR__,"current_probe.toml"),"w") do io;TOML.print(io,r;sorted=true);end
    TOML.print(stdout,r;sorted=true)
end
main()
