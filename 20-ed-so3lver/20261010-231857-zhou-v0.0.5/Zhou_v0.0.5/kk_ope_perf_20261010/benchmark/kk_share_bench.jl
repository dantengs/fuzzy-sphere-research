using FuzzifiED,FuzzifiED.SO3lver,LinearAlgebra,Random,Serialization,SHA,TOML
module Generator end
const PKG="673810c166db112aa57c4ec0f28ed744c65745e77154b250f960d494371db3f1"
const COMP="93765825d833e466eddbb067b9a3548eb1f9d1fb8f85cf6891d99ccb5f3ce600"
const SEG="a02a4d51ab4e245680c3460401a5cd8fc4da04ad36e15f9a2b1484c85207e6d6"
const OUT=Ref("");const PHASES=Any[];const ARRAYS=Dict{String,Any}()
sha(p)=open(io->bytes2hex(sha256(io)),p)
function tree(root)
 fs=String[];for(d,_,ns)in walkdir(root);append!(fs,(joinpath(d,n) for n in ns if endswith(n,".jl")));end
 sort!(fs);bytes2hex(sha256(join((replace(relpath(f,root),'\\'=>'/')*":"*sha(f) for f in fs),"\n")))
end
function toml(path,data)
 ispath(path)&&error("No overwrite $path");mkpath(dirname(path));open(io->TOML.print(io,data;sorted=true),path,"w")
end
function cpu()
 if Sys.iswindows()
  a,b,c,d=(Ref{UInt64}(0) for _ in 1:4);h=ccall((:GetCurrentProcess,"kernel32"),Ptr{Cvoid},())
  ccall((:GetProcessTimes,"kernel32"),Int32,(Ptr{Cvoid},Ref{UInt64},Ref{UInt64},Ref{UInt64},Ref{UInt64}),h,a,b,c,d)!=0||error("CPU clock");return (c[]+d[])*1e-7
 end
 t=zeros(Int64,2);ccall(:clock_gettime,Cint,(Cint,Ptr{Int64}),2,t)==0||error("CPU clock");t[1]+t[2]*1e-9
end
function mem()
 Sys.islinux()||return(-1,-1)
 s=read("/proc/self/status",String);get(k)=begin m=match(Regex("(?m)^"*k*":\\s*(\\d+)"),s);m===nothing ? -1 : parse(Int,m[1]);end
 (get("VmRSS"),get("VmHWM"))
end
function timed(f,label)
 native_entry=FuzzifiED.NumThreads;blas_entry=BLAS.get_num_threads()
 c=cpu();start=time_ns();before=mem();println("BEGIN ",label);flush(stdout)
 t=@timed f();elapsed=(time_ns()-start)*1e-9;used=cpu()-c;after=mem()
 r=Dict("label"=>label,"wall_seconds"=>elapsed,"cpu_seconds"=>used,"busy_cores"=>used/elapsed,"gc_seconds"=>t.gctime,"allocated_bytes"=>t.bytes,
  "rss_before_kib"=>before[1],"rss_after_kib"=>after[1],"hwm_before_kib"=>before[2],"hwm_after_kib"=>after[2],"native_threads"=>native_entry,"blas_threads"=>blas_entry,"blas_threads_exit"=>BLAS.get_num_threads())
 push!(PHASES,r);open(joinpath(OUT[],"phases.toml"),"a") do io;TOML.print(io,Dict("phases"=>[r]);sorted=true);end
 println("END ",label," wall=",elapsed," CPU=",used);flush(stdout);t.value
end
function checked(path,label)
 f=joinpath(path,"payload.jls");timed(label*"_checksum") do;sha(f)==strip(read(joinpath(path,"sha256.txt"),String))||error("Checksum $path");end
 timed(label*"_deserialize") do;open(deserialize,f);end
end
function hasharray(a)
 h=SHA.SHA2_256_CTX();SHA.update!(h,codeunits(string(size(a),eltype(a))));SHA.update!(h,reinterpret(UInt8,vec(a)));bytes2hex(SHA.digest!(h))
end
function sgdigest(sg)
 h=SHA.SHA2_256_CTX();bytes=0;defined=0;missing=0
 for k in eachindex(sg)
  SHA.update!(h,codeunits("operator:$k"));isassigned(sg,k)||error("Undefined SG operator")
  op=sg[k]
  SHA.update!(h,reinterpret(UInt8,op.colptr));SHA.update!(h,reinterpret(UInt8,op.rowid))
  for (e,grid) in enumerate(op.elmat)
   SHA.update!(h,codeunits(string(e,size(grid))))
   for j in eachindex(grid)
    SHA.update!(h,codeunits(string(j,isassigned(grid,j))))
    if isassigned(grid,j)
     a=grid[j];SHA.update!(h,codeunits(string(size(a))));SHA.update!(h,reinterpret(UInt8,vec(a)));bytes+=sizeof(eltype(a))*length(a);defined+=1
    else;missing+=1;end
   end
  end
 end
 (sha=bytes2hex(SHA.digest!(h)),numeric_bytes_counting_aliases=bytes,defined_cells=defined,unassigned_cells=missing)
end
function raw(name,A)
 ENDIAN_BOM==0x04030201||error("Little-endian required");path=joinpath(OUT[],"raw",name*".f64");mkpath(dirname(path));ispath(path)&&error("Raw exists")
 open(io->write(io,vec(A)),path,"w");ARRAYS[name]=Dict("file"=>"raw/"*name*".f64","shape"=>collect(size(A)),"dtype"=>"<f8","order"=>"F","sha256"=>sha(path))
end
function target_vectors(root,L,space,n,source)
 path=joinpath(root,"blocks","s0_s0_L$L","eig.ckpt")
 if isdir(path)
  e=checked(path,"target_L$(L)");e.meta.run==source&&(e.meta.si,e.meta.sj,e.meta.l)==(0,0,L)||error("Projection target producer/sector mismatch");e.dim==space.dim&&size(e.vectors,1)==space.dim||error("Saved projection basis dimension")
  k=min(24,length(e.energy));V=copy(e.vectors[:,1:k]);norm(V'*V-I)<=1e-6||error("Saved target orthogonality")
  return V,Dict("kind"=>"saved_eigenvectors","count"=>k,"payload_sha"=>sha(joinpath(path,"payload.jls")))
 end
 k=min(24,space.dim);rng=MersenneTwister(20261010+100n+L);V=zeros(space.dim,k)
 for j in 1:k
  v=randn(rng,space.dim)
  for _ in 1:2
   for i in 1:j-1;v .-= dot(V[:,i],v).*V[:,i];end
  end
  V[:,j]=normalize(v)
 end
 V,Dict("kind"=>"deterministic_orthonormal_random; no saved target spectrum","count"=>k,"payload_sha"=>"none")
end
function directions(N,seg,spaces,terms,sgs,mode,tag,X,V,native,blas,actions)
 result=Dict{String,Any}();before=sgs===nothing ? nothing : [timed(tag*"_shared_SG_checksum_before_$p") do;sgdigest(sgs[p]);end for p in 1:2]
 for (label,from,to) in (("01",1,2),("10",2,1))
  FuzzifiED.NumThreads=native;BLAS.set_num_threads(blas)
  localterms=mode=="shared" ? terms : timed(tag*"_$(label)_terms_generation") do
   c=Generator.ZhouGenerator.generator_candidates(N);[c.density_squared,c.symplectic_pair_squared]
  end
  local_sg=mode=="shared" ? sgs : [timed(tag*"_$(label)_BuildSegOperators_$p") do;BuildSegOperators([seg,seg],localterms[p];num_th=native);end for p in 1:2]
  dg=mode=="shared" ? before : [timed(tag*"_$(label)_SG_checksum_before_$p") do;sgdigest(local_sg[p]);end for p in 1:2]
  ops=[timed(tag*"_$(label)_BuildCompOperator_$p") do;BuildCompOperator(spaces[from],spaces[to],localterms[p],local_sg[p],2;num_th=native,disp_std=false);end for p in 1:2]
  all(ops[p].sgop===local_sg[p] for p in 1:2)||error("Composite operator copied/replaced supplied SG")
  Y=[Matrix{Float64}(undef,spaces[to].dim,size(X[from],2)) for _ in 1:2]
  inputsha=hasharray(X[from])
  FuzzifiED.NumThreads=actions;BLAS.set_num_threads(1)
  for p in 1:2
   timed(tag*"_$(label)_action_$p") do
    for j in axes(X[from],2);Y[p][:,j]=*(ops[p],X[from][:,j];num_th=actions);end
   end
  end
  inputsha==hasharray(X[from])||error("Input vector mutated")
  timed(tag*"_$(label)_input_output_alias_validation") do
   input=copy(X[from][:,1]);input_digest=hasharray(input)
   held=*(ops[1],input;num_th=actions);held_digest=hasharray(held)
   input2=copy(X[from][:,min(2,size(X[from],2))]);input2_digest=hasharray(input2)
   again=*(ops[1],input2;num_th=actions);other=*(ops[2],input2;num_th=actions)
   held!==again&&held!==other&&hasharray(held)==held_digest||error("Actual returned output mutated/aliased")
   hasharray(input)==input_digest&&hasharray(input2)==input2_digest||error("Actual input vector mutated")
  end
  BLAS.set_num_threads(blas)
  M=timed(tag*"_$(label)_projection") do
   [V[to]'*Y[p] for p in 1:2]
  end
  BLAS.set_num_threads(1)
  G=timed(tag*"_$(label)_Gramdot") do
   [dot(view(Y[p],:,j),view(Y[q],:,j)) for p in 1:2,q in 1:2,j in axes(X[from],2)]
  end
  cross=timed(tag*"_$(label)_cross_random_projection") do;[X[to]'*Y[p] for p in 1:2];end
  [timed(tag*"_$(label)_SG_checksum_after_$p") do;sgdigest(local_sg[p]);end for p in 1:2]==dg||error("SG changed after composite assembly/action")
  timed(tag*"_$(label)_export") do
   for p in 1:2;raw(tag*"_$(label)_Y$p",Y[p]);raw(tag*"_$(label)_M$p",M[p]);raw(tag*"_$(label)_cross$p",cross[p]);end
   raw(tag*"_$(label)_Gram",G)
  end
  result[label]=Dict("SG_digest"=>[d.sha for d in dg],"SG_numeric_bytes_counting_aliases"=>sum(d.numeric_bytes_counting_aliases for d in dg),"SG_readonly_verified"=>true,"input_unchanged"=>true,"output_preserved"=>true,
   "dimension_source"=>spaces[from].dim,"dimension_target"=>spaces[to].dim,"projection_target_count"=>size(V[to],2),"source_random_count"=>size(X[from],2),"cross"=>cross)
  ops=nothing;Y=nothing;local_sg=nothing;localterms=nothing
  timed(tag*"_$(label)_cleanup_GC") do;GC.gc(true);end
 end
 err=maximum(norm(result["10"]["cross"][p]+sqrt(3)*result["01"]["cross"][p]') for p in 1:2)
 err<=1e-8||error("Reduced signed reverse CG failed")
 for r in values(result);delete!(r,"cross");end
 Dict("directions"=>result,"signed_reverse_error"=>err,"SG_build_calls"=>mode=="shared" ? 2 : 4,"composite_build_calls"=>4)
end
function ope_check(N,root,seg,space,native,blas,actions,source)
 available=all(isfile(joinpath(root,"blocks","s0_s0_L0",name,"payload.jls")) for name in ("eig.ckpt","result_h.ckpt"))
 if !available
  N<=6&&error("Low-N correctness requires saved physical OPE anchors")
  return Dict("status"=>"skipped_missing_saved_anchors","reason"=>"Representative full-action benchmark only; no physical OPE claim")
 end
 e=checked(joinpath(root,"blocks","s0_s0_L0","eig.ckpt"),"OPE_eig");d=checked(joinpath(root,"blocks","s0_s0_L0","result_h.ckpt"),"OPE_diagnostics")
 e.meta.run==d.meta.run==source&&(e.meta.si,e.meta.sj,e.meta.l)==(0,0,0)&&(d.meta.si,d.meta.sj,d.meta.l)==(0,0,0)&&e.dim==space.dim||error("OPE source metadata")
 ids(c)=findall(r->abs(r.c2-c)<1e-5&&r.rc<=1e-6,d.rows)
 sings=ids(0);phis=ids(2);tens=ids(5)
 if !(length(sings)>=2&&!isempty(phis)&&!isempty(tens))
  N<=6&&error("Missing saved OPE anchors")
  return Dict("status"=>"skipped_incomplete_saved_anchors","reason"=>"Representative full-action benchmark only; no physical OPE claim")
 end
 v,p,s,t=sings[1],phis[1],sings[2],tens[1]
 FuzzifiED.NumThreads=native;BLAS.set_num_threads(blas)
 terms=timed("Gamma0_terms") do
  obs=AngModes(GetDensityObs(N,2,Matrix{Int}(I,2,2);norm_r2=Float64(N)));q=[0,0,0];a=FilterL2(obs,0)
  SingleSegCouple(2,1,a,0,q)-SingleSegCouple(2,2,a,0,q)
 end
 sg=timed("Gamma0_BuildSegOperators") do;BuildSegOperators([seg,seg],terms;num_th=native);end
 op=timed("Gamma0_BuildCompOperator") do;BuildCompOperator(space,terms,sg;num_th=native);end
 FuzzifiED.NumThreads=actions;BLAS.set_num_threads(1)
 selected=[v,p,s,t];V=e.vectors[:,selected]
 Y=timed("Gamma0_actions") do;hcat((*(op,V[:,j];num_th=actions) for j in axes(V,2))...);end
 M=timed("Gamma0_projection") do;V'*Y;end
 norm(M-M')<=1e-8||error("Gamma0 signed Hermiticity")
 den=abs(M[2,1]);den>1e-12||error("Vanishing density normalization")
 timed("Gamma0_export") do;raw("Gamma0_V",V);raw("Gamma0_Y",Y);raw("Gamma0_M",M);end
 Dict("status"=>"passed_saved_physical_anchors","normalization"=>den,"f_phi_phi_S"=>abs(M[2,3])/den,"f_phi_phi_T14"=>sqrt(5)/2*abs(M[2,4])/den,"selected_original_indices"=>selected,
  "source_payload_sha"=>sha(joinpath(root,"blocks","s0_s0_L0","eig.ckpt","payload.jls")),"hermiticity_error"=>norm(M-M'))
end
function run(N,root,out,ref,mode,nth,native,blas,actions,nvec)
 OUT[]=out;FuzzifiED.ElementType=Float64;FuzzifiED.SilentStd=true;FuzzifiED.NumThreads=native;BLAS.set_num_threads(blas)
 pkg=dirname(pathof(FuzzifiED));tree(pkg)==PKG&&sha(joinpath(pkg,"so3lver/core/comp_operator.jl"))==COMP&&sha(joinpath(pkg,"so3lver/core/seg_operator.jl"))==SEG||error("Approved package changed")
 source=checked(joinpath(root,"run.ckpt"),"run_load").meta;source.nm==N||error("Wrong basis N")
 basis=checked(joinpath(root,"segment_spaces.ckpt"),"basis_load")
 original=hasproperty(source,:basis_origin) ? source.basis_origin.original_segment_meta : (format=source.format,stage="segments",nm=N,source_sha=source.source_sha,package_sha=source.package_sha,runner_sha=source.runner_sha,helper_sha=source.helper_sha,julia_version=source.julia_version,element_type=source.element_type)
 basis.meta==original&&basis.meta.julia_version==string(VERSION)||error("Basis provenance/runtime mismatch")
 original.package_sha in ("5f3bfdd93049aa8a07719cef9e4057662182a6053c6b71692ff0e9903bc44d7b","9d78d91a60aa3efc53cd3ce53a1827e73a8931b267d9f07e7dcc511cf4542f0f")||error("Unapproved basis producer")
 if hasproperty(source,:basis_origin)
  source.basis_origin.g_independent===true&&source.basis_origin.payload_sha==sha(joinpath(root,"segment_spaces.ckpt/payload.jls"))||error("Basis origin digest mismatch")
 end
 seg=basis.spaces[1];basis=nothing;GC.gc(true)
 spaces=timed("composite_spaces") do;[BuildCompSpace([seg,seg],[2N,0,0],2l) for l in 0:1];end
 BLAS.set_num_threads(1) # Input coordinates must not depend on the benchmark's build/projection policy.
 V=Any[];vmeta=Any[]
 for (i,l) in enumerate(0:1)
  vv,info=timed("projection_targets_L$l") do;target_vectors(root,l,spaces[i],N,source);end
  push!(V,vv);push!(vmeta,info)
 end
 X=timed("random_inputs") do
  [begin rng=MersenneTwister(102026+100N+i);hcat((normalize(randn(rng,spaces[i].dim)) for _ in 1:nvec)...);end for i in 1:2]
 end
 timed("input_export") do;for i in 1:2;raw("X$(i-1)",X[i]);raw("projection_basis$(i-1)",V[i]);end;end
 identity=Dict("N"=>N,"g"=>source.g,"mode"=>mode,"package_sha"=>PKG,"comp_sha"=>COMP,"segment_sha"=>SEG,"basis_sha"=>sha(joinpath(root,"segment_spaces.ckpt/payload.jls")),
  "source_run_sha"=>sha(joinpath(root,"run.ckpt/payload.jls")),"julia_version"=>string(VERSION),"julia_threads"=>nth,"native_threads"=>native,"blas_threads"=>blas,"action_threads"=>actions,"random_count"=>nvec,
  "script_sha"=>sha(@__FILE__),"generator_sha"=>sha(joinpath(ref,"ZhouGenerator.jl")),"projection_targets"=>vmeta,"input_generation_blas_threads"=>1,"external_parallel_actions"=>false,
  "cpu_name"=>Sys.CPU_NAME,"machine"=>Sys.MACHINE,"architecture"=>string(Sys.ARCH),"blas_config"=>string(BLAS.get_config()))
 toml(joinpath(out,"identity.toml"),identity);passes=Dict{String,Any}()
 for tag in ("cold","warm")
  FuzzifiED.NumThreads=native;BLAS.set_num_threads(blas)
  terms=nothing;sgs=nothing
  if mode=="shared"
   terms=timed(tag*"_shared_terms_generation") do;c=Generator.ZhouGenerator.generator_candidates(N);[c.density_squared,c.symplectic_pair_squared];end
   sgs=[timed(tag*"_shared_BuildSegOperators_$p") do;BuildSegOperators([seg,seg],terms[p];num_th=native);end for p in 1:2]
  end
  passes[tag]=directions(N,seg,spaces,terms,sgs,mode,tag,X,V,native,blas,actions)
  terms=nothing;sgs=nothing;timed(tag*"_between_pass_GC") do;GC.gc(true);end
 end
 ope=ope_check(N,root,seg,spaces[1],native,blas,actions,source)
 toml(joinpath(out,"arrays.toml"),Dict("arrays"=>ARRAYS));toml(joinpath(out,"result.toml"),Dict("status"=>"passed_internal_gates","passes"=>passes,"OPE"=>ope,"phases"=>PHASES,
  "scope"=>"SG sharing only; no package/source/basis/serializer/kernel change, no eigensolve. Matched phase totals exclude validation checksums and exports; loading/GC separately visible."))
 println("KK_SHARE_BENCH_PASS ",mode," N=",N)
end
function main(args=ARGS)
 length(args) in (9,10)||error("N SOURCE OUT REFERENCE_CODE baseline|shared THREADS NATIVE BLAS ACTION [NVEC=3]")
 N=parse(Int,args[1]);root=abspath(args[2]);out=abspath(args[3]);ref=abspath(args[4]);mode=args[5];nth=parse(Int,args[6]);native=parse(Int,args[7]);blas=parse(Int,args[8]);actions=parse(Int,args[9]);nvec=length(args)==10 ? parse(Int,args[10]) : 3
 N in (4,6,8,10,12)&&mode in ("baseline","shared")&&nth==Threads.nthreads()&&1<=native<=nth&&1<=actions<=nth&&blas>0&&nvec>0||error("Arguments")
 ispath(out)&&!isempty(readdir(out))&&error("Fresh output required");mkpath(out)
 Base.include(Generator,joinpath(ref,"ZhouGenerator.jl"));Base.invokelatest(run,N,root,out,ref,mode,nth,native,blas,actions,nvec)
end
abspath(PROGRAM_FILE)==abspath(@__FILE__)&&main()
