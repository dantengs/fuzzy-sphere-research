using LinearAlgebra, Serialization, TOML
const ROOT=normpath(joinpath(@__DIR__,".."))
pushfirst!(LOAD_PATH,joinpath(ROOT,"packages"));pushfirst!(LOAD_PATH,joinpath(ROOT,"models"))
using FuzzySphereCore
import SO5DQCP
const D=SO5DQCP
BLAS.set_num_threads(1)

function check(reference,out,N)
    mkpath(out); ref=deserialize(reference)
    s=D.build_sector(N);U=D.compact_isometry(s)
    old=D.DQCPFamily(s,U,(D.CompactAction(D.BlockAction(s,1,0;parallel=true),U),
        D.CompactAction(D.BlockAction(s,0,1;parallel=true),U)),v->(1.0,Float64(v)),true)
    new=D.affine_family(s;compact=true,isometry=U,parallel=true)
    A=at(new,-0.8904)
    old_bytes=Base.summarysize((old,A));new_bytes=Base.summarysize((new,A))
    X=ref.V
    W=apply(A,X)
    rb_old=reduced_basis(old,X);rb_new=reduced_basis(new,X)
    a=reduced_states(rb_old,-0.8904;nev=size(X,2))
    b=reduced_states(rb_new,-0.8904;nev=size(X,2))
    r=Dict("N"=>N,"threads"=>Threads.nthreads(),"V0"=>-0.8904,
        "eager_family_and_action_bytes"=>old_bytes,"lazy_family_and_action_bytes"=>new_bytes,
        "retained_bytes_saved"=>old_bytes-new_bytes,
        "component_image_max_difference"=>maximum(maximum(abs,x-y) for (x,y) in zip(rb_old.images,rb_new.images)),
        "rb_energy_max_difference"=>maximum(abs,a.E-b.E),
        "reference_action_max_difference"=>maximum(abs,W-ref.H*X),
        "reference_spectrum_max_difference"=>maximum(abs,b.E-ref.E),
        "max_H_absolute_residual"=>maximum(b.info.absolute_residuals),
        "scope"=>"L0 C+W+++ complete energy clusters; components and RBM checked against eager family and saved full-H oracle")
    open(joinpath(out,"comparison.toml"),"w") do io;TOML.print(io,r;sorted=true);end
    TOML.print(stdout,r;sorted=true)
    @assert r["retained_bytes_saved"]>0
    @assert r["component_image_max_difference"]<1e-11
    @assert r["rb_energy_max_difference"]<1e-10
    @assert r["reference_action_max_difference"]<1e-10
    @assert r["reference_spectrum_max_difference"]<1e-9
    @assert r["max_H_absolute_residual"]<1e-8
end
check(ARGS[1],ARGS[2],length(ARGS)>2 ? parse(Int,ARGS[3]) : 8)
