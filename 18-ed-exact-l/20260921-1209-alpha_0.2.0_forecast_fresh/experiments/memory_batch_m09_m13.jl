using LinearAlgebra, Serialization, TOML, Random, Test
using FuzzySphereCore
import SO5DQCP
include("raw_helpers.jl")
module FrozenLabels
include("memory_reference_raw_helpers.jl")
end
BLAS.set_num_threads(1)
const OUT=ARGS[2]
const N=length(ARGS)>2 ? parse(Int,ARGS[3]) : 8
mkpath(OUT)
function report(name,r)
    open(joinpath(OUT,name*".toml"),"w") do io;TOML.print(io,r;sorted=true);end
    println(name);TOML.print(stdout,r;sorted=true);flush(stdout)
end
# Separate namespaces exercise the same standalone probes without name collisions.
module M09
include("memory_m09.jl")
end
cp(joinpath(OUT,"comparison.toml"),joinpath(OUT,"m09.toml"))
module M10
include("memory_m10.jl")
end
cp(joinpath(OUT,"comparison.toml"),joinpath(OUT,"m10.toml"))
function old_residuals(H,E,V)
    HV=apply(H,V)
    a=[norm(HV[:,i]-E[i]*V[:,i]) for i in eachindex(E)]
    r=[a[i]/max(norm(HV[:,i]),abs(E[i]),1) for i in eachindex(E)]
    r,a
end
function check()
    ref=deserialize(ARGS[1]);s=SO5DQCP.build_sector(N)
    U=SO5DQCP.compact_isometry(s)
    H=SO5DQCP.hamiltonian(s,-0.8904;parallel=true)
    C=SO5DQCP.so5_casimir(s;parallel=true)
    V=apply(U,ref.V)
    states=StateSet(ref.E,V,zeros(length(ref.E)))
    old=FrozenLabels.labelled(states,C,H);new=labelled(states,C,H)
    # Column rotations inside exact degeneracies are allowed; compare each energy cluster.
    subspace=0.0;first=1
    while first<=length(ref.E)
        last=first
        while last<length(ref.E) && abs(ref.E[last+1]-ref.E[first])<5e-7;last+=1;end
        ids=first:last
        subspace=max(subspace,maximum(abs.(svdvals(old.V[:,ids]'*new.V[:,ids]).-1)))
        first=last+1
    end
    r=Dict("N"=>N,"old_allocated_bytes"=>@allocated(FrozenLabels.labelled(states,C,H)),
        "new_allocated_bytes"=>@allocated(labelled(states,C,H)),
        "energy_error"=>maximum(abs,old.E-new.E),"C2_label_error"=>maximum(abs,old.C2-new.C2),
        "cluster_subspace_error"=>subspace,"full_H_residual"=>maximum(new.info.absolute_residuals),
        "full_C2_residual"=>maximum(new.C2_residuals))
    report("m11",r)
    @test r["energy_error"]<1e-10 && r["C2_label_error"]<1e-9
    @test subspace<1e-9 && r["full_C2_residual"]<2e-5 && r["full_H_residual"]<1e-8
    @test r["new_allocated_bytes"]<r["old_allocated_bytes"]
    isolated=StateSet(ref.E,V,states.residuals)
    owned=StateSet(ref.E,V,states.residuals;copy_vectors=false)
    @test isolated.V !== V && owned.V === V && isolated.V==owned.V
    report("m12",Dict("N"=>N,"default_copies"=>isolated.V !== V,"explicit_adoption_shares"=>owned.V === V,
        "old_allocated_bytes"=>@allocated(StateSet(ref.E,V,states.residuals)),
        "new_allocated_bytes"=>@allocated(StateSet(ref.E,V,states.residuals;copy_vectors=false))))
    rng=MersenneTwister(13)
    # Nonzero residuals detect accidental normalization/denominator changes.
    perturbed=V+1e-6*randn(rng,size(V))
    oldr,olda=old_residuals(H,ref.E,perturbed)
    newr,newa=FuzzySphereCore._residuals(H,ref.E,perturbed)
    complexV=complex.(perturbed,0.2.*perturbed)
    cr,ca=old_residuals(H,ref.E,complexV)
    nr,na=FuzzySphereCore._residuals(H,ref.E,complexV)
    r=Dict("N"=>N,"old_allocated_bytes"=>@allocated(old_residuals(H,ref.E,perturbed)),
        "new_allocated_bytes"=>@allocated(FuzzySphereCore._residuals(H,ref.E,perturbed)),
        "real_absolute_error"=>maximum(abs,olda-newa),"real_relative_error"=>maximum(abs,oldr-newr),
        "complex_absolute_error"=>maximum(abs,ca-na),"complex_relative_error"=>maximum(abs,cr-nr))
    report("m13",r)
    @test maximum(r[k] for k in ("real_absolute_error","real_relative_error","complex_absolute_error","complex_relative_error"))<1e-10
    @test r["new_allocated_bytes"]<r["old_allocated_bytes"]
end
check()
