# Independent low-N raw vacuum-phi normalization from the NEW integer eigensystem.
using FuzzifiED,FuzzifiED.SO3lver,LinearAlgebra,Serialization,SHA,TOML
sha(p)=open(io->bytes2hex(sha256(io)),p)
function ck(p)
 f=joinpath(p,"payload.jls");sha(f)==strip(read(joinpath(p,"sha256.txt"),String))||error("SHA mismatch");open(deserialize,f)
end
function main(args)
 length(args)==3||error("N INTEGER_ROOT OUTPUT_TOML")
 n=parse(Int,args[1]);n in (4,6)||error("Independent low-N test helper only")
 root=abspath(args[2]);out=abspath(args[3]);run=ck(joinpath(root,"run.ckpt")).meta
 run.nm==n&&run.runner_sha==sha(joinpath(@__DIR__,"run_tuned_spectrum.jl"))||error("Not current new producer")
 seg=ck(joinpath(root,"segment_spaces.ckpt"));seg.meta==run.basis_origin.original_segment_meta||error("Basis origin mismatch")
 e0=ck(joinpath(root,"blocks","s0_s0_L0","eig.ckpt"));r0=ck(joinpath(root,"blocks","s0_s0_L0","result_h.ckpt"))
 rj=ck(joinpath(root,"blocks","s0_s1_L1","result_h.ckpt"))
 e0.meta.run==r0.meta.run==rj.meta.run==run||error("Mixed run metadata")
 pick(rows,c)=findfirst(r->abs(r.c2-c)<1e-5,rows)
 vac=pick(r0.rows,0);phi=pick(r0.rows,2);tensor=pick(r0.rows,5);current=pick(rj.rows,3)
 any(isnothing,(vac,phi,tensor,current))&&error("Missing same-g raw anchors")
 FuzzifiED.ElementType=Float64;FuzzifiED.SilentStd=true;FuzzifiED.NumThreads=2;BLAS.set_num_threads(2)
 space=BuildCompSpace([seg.spaces[1],seg.spaces[1]],[2n,0,0],0);space.dim==e0.dim||error("Basis dimension mismatch")
 obs=AngModes(GetDensityObs(n,2,Matrix{Int}(I,2,2);norm_r2=Float64(n)));q=[0,0,0]
 terms=SingleSegCouple(2,1,FilterL2(obs,0),0,q)-SingleSegCouple(2,2,FilterL2(obs,0),0,q)
 op=BuildCompOperator(space,terms)
 den=abs(dot(e0.vectors[:,phi],op*e0.vectors[:,vac]))
 r=Dict("N"=>n,"g"=>run.g,"radius_squared"=>n,"R2"=>n,"density_normalization"=>den,
 "phi_energy"=>r0.rows[phi].energy,"tensor_energy"=>r0.rows[tensor].energy,"current_energy"=>rj.rows[current].energy,
 "source_run_sha"=>sha(joinpath(root,"run.ckpt","payload.jls")),"source_sha"=>sha(joinpath(root,"blocks","s0_s0_L0","eig.ckpt","payload.jls")),
 "provenance"=>"Independent test-only new-g raw integer vacuum-phi density action; no legacy normalization")
 ispath(out)&&error("No overwrite");mkpath(dirname(out));open(io->TOML.print(io,r;sorted=true),out,"w")
 println("FRESH_RAW_NORMALIZATION N=",n," g=",run.g," value=",den)
end
main(ARGS)
