include(joinpath(ARGS[1],"src","Tcc.jl"))
using .Tcc, LinearAlgebra, TOML
BLAS.set_num_threads(16)
out=ARGS[2]; records=Dict{String,Any}()
src=Dict{Tuple{Int,Int,Int},Vector{Float64}}()
for a in 0:2,b in a:2,l in 0:2
    src[(a,b,l)]=[x.energy for x in Tcc._checked_load(joinpath(out,"blocks","s$(a)_s$(b)_L$l","result.ckpt")).rows]
end
for a in 0:2,b in a:2,l in 0:3
    key="s$(a)_s$(b)_L$l"; t=Tcc._checked_load(joinpath(out,"targets",key*".ckpt"))
    need=maximum(maximum(src[(a,b,s)]) for s in 0:2 if l in (s==0 ? [1] : [s-1,s,s+1]))
    t.N==11 && t.g==0.9753477137817606 && t.basis_sha=="1c502da9c71827746a4a3783976461554b0010bfabdd373b5dc812e5cecd8cb5" || error("target identity $key")
    t.status in ("guarded_lowest_window","reused_run_window") || error("target status $key")
    size(t.vectors)==(t.dim,length(t.energy)) && length(t.c2)==length(t.rh)==length(t.rc)==length(t.energy) || error("target shape $key")
    all(isfinite,t.vectors) && all(isfinite,t.energy) && issorted(t.energy) && all(==(0),t.parity) || error("target contents $key")
    all(x->isfinite(x)&&x>=0,t.rh) && all(x->isfinite(x)&&x>=0,t.rc) || error("target diagnostics $key")
    frontier=Tcc.sector_frontier(sort(t.energy),t.dim;guard=1e-5)
    (frontier==t.frontier || abs(frontier-t.frontier)<=1e-8) || error("target saved frontier $key")
    frontier>need+1e-5 || error("target incomplete after polishing $key")
    rh=maximum(t.rh;init=0.); rc=maximum(t.rc;init=0.); orth=norm(t.vectors'*t.vectors-I)
    cn=maximum(abs(norm(view(t.vectors,:,j))-1) for j in axes(t.vectors,2))
    rh<=1e-6 && rc<=1e-6 && orth<=1e-6 && cn<=1e-6 || error("target residual/orthogonality $key")
    maximum(abs.(t.c2-round.(t.c2));init=0.)<=1e-5 || error("unresolved target C2 $key")
    if t.status=="guarded_lowest_window"
        hasproperty(t,:independent_min_singular_value) && t.independent_min_singular_value>=1-1e-5 || error("target independent subspace $key")
    end
    records[key]=Dict("states"=>length(t.energy),"max_H_residual"=>rh,"max_C2_residual"=>rc,"orthogonality"=>orth,"max_norm_error"=>cn,"required_energy"=>need,"frontier"=>frontier)
    println("TARGET_GATE_PASS $key"); flush(stdout);t=nothing;GC.gc(true)
end
open(io->TOML.print(io,Dict("status"=>"PASS","blocks"=>records)),joinpath(out,"target_gate.toml"),"w")
println("TARGET_GATE_ALL_PASS")
