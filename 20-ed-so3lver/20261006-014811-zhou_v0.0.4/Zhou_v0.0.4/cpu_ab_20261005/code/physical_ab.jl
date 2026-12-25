using FuzzifiED,FuzzifiED.SO3lver,KrylovKit,LinearAlgebra,Random,Serialization,SHA,TOML
const BASE_SHA="5f3bfdd93049aa8a07719cef9e4057662182a6053c6b71692ff0e9903bc44d7b"
const CAND_SHA="e251ff71fe87586cf9cacf0a06e3a532c2f8b96b72998f8543debaeecc2153e1"
const SEG_CAND_SHA="e27ce6de01af5100233b699cad40905ba40b8ab9554f7c72dbb5d5147211cd36"
const COMP_SHA="192f119b53be56e71b0e2069b149779e08f2fc70e9a00cd0373e8cbebaf9e0da"
const REPAIR_SHA="7ce6141ce43453d25eb35f0ec287a89b7b5bb9fa46e9581cadcf2b73a8ddebad"
const PHYSICS_SHA="502f3144ae48f393e72f7afdf48a29a26433b03ebed0f6e83de26cb6e7f0f6eb"
const TARGETS=((name="ground",sa=0,sb=0,l=0,c2=0.),(name="current",sa=0,sb=1,l=1,c2=3.),(name="stress",sa=0,sb=0,l=2,c2=0.))
const PHASES=Dict{String,Any}[]
const EXPORTS=Dict{String,Any}()
const OUT=Ref("")
sha(p)=open(io->bytes2hex(sha256(io)),p)
function tree_sha(root;native=false)
    files=String[]
    for (d,_,ns) in walkdir(root);append!(files,(joinpath(d,n) for n in ns if endswith(n,".jl")));end
    sort!(files)
    bytes2hex(sha256(join(((native ? relpath(f,root) : replace(relpath(f,root),'\\'=>'/'))*":"*sha(f) for f in files),"\n")))
end
function ck(path)
    f=joinpath(path,"payload.jls");sha(f)==strip(read(joinpath(path,"sha256.txt"),String))||error("Checkpoint SHA mismatch: $path")
    open(deserialize,f)
end
function toml(path,data)
    ispath(path)&&error("Refuse overwrite $path");mkpath(dirname(path));open(io->TOML.print(io,data;sorted=true),path,"w")
end
function rss()
    if Sys.islinux()
        s=read("/proc/self/status",String)
        getkb(k)=begin m=match(Regex("(?m)^"*k*":\\s*(\\d+)"),s);m===nothing ? -1 : parse(Int,m[1]);end
        return (rss_kib=getkb("VmRSS"),hwm_kib=getkb("VmHWM"))
    end
    (rss_kib=-1,hwm_kib=-1)
end
function phase(f,label;native=FuzzifiED.NumThreads,blas=BLAS.get_num_threads())
    before=rss();cpu=ScanPerformance.process_cpu();wall=time_ns();row=Dict{String,Any}("label"=>label,"status"=>"failed","native_threads"=>native,"blas_threads"=>blas,"rss_before_kib"=>before.rss_kib,"hwm_before_kib"=>before.hwm_kib)
    try
        timed=@timed f();elapsed=(time_ns()-wall)*1e-9;used=ScanPerformance.process_cpu()-cpu;after=rss()
        merge!(row,Dict("status"=>"passed","wall_seconds"=>elapsed,"process_cpu_seconds"=>used,"busy_cores"=>used/elapsed,"gc_seconds"=>timed.gctime,"allocated_bytes"=>timed.bytes,"rss_after_kib"=>after.rss_kib,"hwm_after_kib"=>after.hwm_kib))
        return timed.value
    catch e
        merge!(row,Dict("error"=>sprint(showerror,e),"wall_seconds"=>(time_ns()-wall)*1e-9,"process_cpu_seconds"=>ScanPerformance.process_cpu()-cpu));rethrow()
    finally
        push!(PHASES,row)
        open(joinpath(OUT[],"phases.toml"),"a") do io;TOML.print(io,Dict("phases"=>[row]);sorted=true);end
        println("PHASE ",label," ",row["status"]," wall=",row["wall_seconds"]," CPU=",row["process_cpu_seconds"]);flush(stdout)
    end
end
function raw(name,A)
    ENDIAN_BOM==0x04030201||error("Raw exports require little-endian host")
    eltype(A)==Float64||error("Float64 exports required")
    path=joinpath(OUT[],"raw",name*".f64");ispath(path)&&error("Existing raw export")
    mkpath(dirname(path));open(io->write(io,vec(A)),path,"w")
    EXPORTS[name]=Dict("file"=>"raw/"*name*".f64","shape"=>collect(size(A)),"dtype"=>"<f8","sha256"=>sha(path),"order"=>"F")
end
function build(N,segments,label)
    P=ZhouGScan
    nn,dd,cc=phase(label*"_terms") do;P.build_terms(N);end
    ht=nn-.9437*dd;cache=P.SegmentOperatorRowCache(256*1024^2)
    pairs=Dict{Tuple{Int,Int},Any}();blocks=Dict{String,Any}()
    for t in TARGETS
        pair=(t.sa,t.sb);ss=[segments[t.sa+1],segments[t.sb+1]]
        if !haskey(pairs,pair)
            h=phase(label*"_pair$(t.sa)$(t.sb)_H") do;P.build_segment_operators_with_optional_cache!(cache,ss[1],ss[2],ht);end
            c=phase(label*"_pair$(t.sa)$(t.sb)_C2") do;P.build_segment_operators_with_optional_cache!(cache,ss[1],ss[2],cc);end
            pairs[pair]=(h,c)
        end
        space=phase(label*"_space_"*t.name) do;BuildCompSpace(ss,[2N,0,0],2t.l);end
        H=phase(label*"_composite_"*t.name*"_H") do;BuildCompOperator(space,ht,pairs[pair][1]);end
        C=phase(label*"_composite_"*t.name*"_C2") do;BuildCompOperator(space,cc,pairs[pair][2]);end
        blocks[t.name]=(space=space,H=H,C=C,dim=space.dim)
    end
    blocks
end
seed(t)=20261005+100*t.sa+10*t.sb+t.l
function actions(blocks,workers,prefix)
    for t in TARGETS
        b=blocks[t.name];n=workers[t.name];FuzzifiED.NumThreads=n
        x=normalize(randn(MersenneTwister(seed(t)),b.dim))
        y=phase(prefix*"_"*t.name*"_random_H";native=n,blas=1) do;*(b.H,x;num_th=n);end
        z=phase(prefix*"_"*t.name*"_random_C2";native=n,blas=1) do;*(b.C,x;num_th=n);end
        phase(prefix*"_"*t.name*"_export_actions";native=1,blas=1) do
            raw(prefix*"_"*t.name*"_x",x);raw(prefix*"_"*t.name*"_Hx",y);raw(prefix*"_"*t.name*"_Cx",z)
        end
    end
end
function spectrum(b,t,solver,k,n)
    FuzzifiED.NumThreads=n;dim=b.dim;m=min(dim,solver=="locked" ? max(16,k) : max(32,2k+8))
    alg=solver=="locked" ? LockedLanczos(krylovdim=m,maxiter=500,tol=1e-9,tol_lock=1e-11,verbosity=0) : Lanczos(krylovdim=m,maxiter=500,tol=1e-9,verbosity=0)
    calls=Ref(0);seconds=Ref(0.)
    function action(v)
        tm=time_ns();w=*(b.H,v;num_th=n);seconds[]+=(time_ns()-tm)*1e-9;calls[]+=1;w
    end
    x=normalize(randn(MersenneTwister(seed(t)),dim))
    E,V,info=phase("eig_$(t.name)_$(solver)_k$k") do;eigsolve(action,x,k,:SR,alg);end
    calls[]==info.numops||error("Callback accounting mismatch")
    p=sortperm(E);E=Float64.(E[p]);V=hcat((V[i] for i in p)...)
    length(E)>=k&&info.converged>=k||error("Insufficient converged eigenstates")
    HV=phase("certify_$(t.name)_$(solver)_H") do;hcat((*(b.H,V[:,j];num_th=n) for j in axes(V,2))...);end
    CV=phase("certify_$(t.name)_$(solver)_C2") do;hcat((*(b.C,V[:,j];num_th=n) for j in axes(V,2))...);end
    rh=[norm(HV[:,j]-E[j]*V[:,j]) for j in eachindex(E)]
    c=[dot(V[:,j],CV[:,j]) for j in eachindex(E)];rc=[norm(CV[:,j]-c[j]*V[:,j]) for j in eachindex(E)]
    orth=norm(V'*V-I)
    maximum(rh)<=1e-7&&orth<=1e-7||error("Absolute H/orthogonality gate failed")
    target=findfirst(i->abs(c[i]-t.c2)<=1e-5&&rc[i]<=1e-6,eachindex(E))
    target===nothing&&error("Missing $(t.name) C2 anchor at k=$k")
    all(i->rc[i]<=1e-6&&abs(c[i]-round(c[i]))<=1e-5,1:target)||error("Unresolved lower-C2 state")
    gap=E[end]-E[end-1];closed=(length(E)==dim||gap>1e-6)&&(target<length(E)||length(E)==dim)
    stats=Dict("solver"=>solver,"requested"=>k,"returned"=>length(E),"dim"=>dim,"energies"=>E,"C2"=>c,"H_residuals"=>rh,"C2_residuals"=>rc,"orthogonality"=>orth,"target_index"=>target,"target_energy"=>E[target],"target_C2"=>c[target],"boundary_gap"=>gap,"closed"=>closed,"active_dimension"=>m,"numops"=>info.numops,"callback_seconds"=>seconds[],"seed"=>seed(t),"workers"=>n)
    (stats=stats,V=V,HV=HV,CV=CV)
end
function export_spectrum(label,s)
    phase("export_"*label;native=1,blas=1) do;raw(label*"_V",s.V);raw(label*"_HV",s.HV);raw(label*"_CV",s.CV);end
end
function compare_spectra(a,b)
    k=min(length(a.stats["energies"]),length(b.stats["energies"]))
    ea=a.stats["energies"];eb=b.stats["energies"]
    maximum(abs.(ea[1:k]-eb[1:k]))<=1e-6||error("Ordinary/locked energy disagreement")
    ceiling=min(ea[end],eb[end])-1e-6
    ia=findall(<(ceiling),ea);ib=findall(<(ceiling),eb)
    length(ia)==length(ib)>0||error("No common closed comparison subspace")
    G=a.V[:,ia]'*b.V[:,ib];err=sqrt(max(0.,2length(ia)-2sum(abs2,G)))
    err<=1e-5||error("Ordinary/locked closed-subspace discrepancy")
    (energy_error=maximum(abs.(ea[1:k]-eb[1:k])),subspace_error=err,compared_states=length(ia))
end
function kk_edge(N,segments,blocks,workers)
    # This is the actual rank-one Zhou generator candidate. It is not a KK projection/calibration.
    FuzzifiED.NumThreads=parse(Int,get(ENV,"AB_BUILD_NATIVE","1"));BLAS.set_num_threads(parse(Int,get(ENV,"AB_BUILD_BLAS",N<=6 ? "2" : "32")))
    terms=phase("kk_candidate_terms") do
        c=ZhouGenerator.generator_candidates(N);c.density_squared-.9437*c.symplectic_pair_squared
    end
    ss=[segments[1],segments[1]]
    sg=phase("kk_candidate_segment_build") do;BuildSegOperators(ss,terms);end
    target=phase("kk_candidate_target_space") do;BuildCompSpace(ss,[2N,0,0],2);end
    op=phase("kk_candidate_composite") do;BuildCompOperator(blocks["ground"].space,target,terms,sg,2);end
    BLAS.set_num_threads(1);n=workers["ground"];FuzzifiED.NumThreads=n
    x=normalize(randn(MersenneTwister(seed(TARGETS[1])),blocks["ground"].dim))
    y=phase("kk_candidate_action";native=n,blas=1) do;*(op,x;num_th=n);end
    phase("kk_candidate_export";native=1,blas=1) do;raw("kk_x",x);raw("kk_Gx",y);end
    Dict("source_dimension"=>length(x),"target_dimension"=>length(y),"rank"=>1,"coefficients"=>[1.,-.9437],"interpretation"=>"full rank1 candidate action only; not calibrated K or projected KK classification")
end
function cross_original(blocks,workers,identity)
    roots=filter(!isempty,split(get(ENV,"AB_CROSSCHECK_ROOTS",""),';'))
    !isempty(roots)&&identity["variant"]!="baseline"&&error("Cross-original action requires baseline package")
    reports=Dict{String,Any}[]
    BLAS.set_num_threads(1)
    for (index,root) in enumerate(roots)
        other=TOML.parsefile(joinpath(root,"identity.toml"));manifest=TOML.parsefile(joinpath(root,"exports.toml"))["arrays"]
        result=TOML.parsefile(joinpath(root,"result.toml"))
        result["status"]=="passed_internal_gates"&&other["variant"]=="candidate"&&other["package_sha256"]==CAND_SHA||error("Wrong crosscheck candidate")
        for key in ("N","g","basis_sha256","source_run_sha256","harness_sha256","julia_version","physics_files")
            other[key]==identity[key]||error("Crosscheck identity differs: $key")
        end
        rows=Dict{String,Any}()
        for t in TARGETS, solver in ("locked","ordinary")
            name=t.name*"_"*solver;spec=result["spectra"][t.name][solver];entry=manifest[name*"_V"]
            entry["dtype"]=="<f8"&&entry["order"]=="F"||error("Crosscheck raw encoding")
            path=joinpath(root,entry["file"]);sha(path)==entry["sha256"]||error("Crosscheck Ritz SHA mismatch")
            E=Float64.(spec["energies"]);C=Float64.(spec["C2"]);b=blocks[t.name];n=workers[t.name]
            entry["shape"]==[b.dim,length(E)]||error("Crosscheck shape")
            V=Matrix{Float64}(undef,b.dim,length(E));open(io->read!(io,V),path)
            FuzzifiED.NumThreads=n
            HV=phase("cross_original_$(index)_$(name)_H") do;hcat((*(b.H,V[:,j];num_th=n) for j in axes(V,2))...);end
            CV=phase("cross_original_$(index)_$(name)_C2") do;hcat((*(b.C,V[:,j];num_th=n) for j in axes(V,2))...);end
            rh=[norm(HV[:,j]-E[j]*V[:,j]) for j in eachindex(E)];rc=[norm(CV[:,j]-C[j]*V[:,j]) for j in eachindex(E)]
            j=spec["target_index"];maximum(rh)<=1e-7&&maximum(rc[1:j])<=1e-6||error("Candidate Ritz state fails ORIGINAL baseline H/C2")
            prefix="cross$(index)_"*name
            phase("cross_original_$(index)_$(name)_export";native=1,blas=1) do;raw(prefix*"_HV",HV);raw(prefix*"_CV",CV);end
            rows[name]=Dict("prefix"=>prefix,"H_residuals"=>rh,"C2_residuals"=>rc,"candidate_V_sha256"=>entry["sha256"])
        end
        push!(reports,Dict("candidate_root"=>abspath(root),"candidate_exports_sha256"=>sha(joinpath(root,"exports.toml")),"candidate_identity_sha256"=>sha(joinpath(root,"identity.toml")),"spectra"=>rows))
    end
    reports
end
function main(args=ARGS)
    length(args)==6||error("usage: physical_ab.jl N SOURCE_ROOT OUTPUT PHYSICS_DIR baseline|candidate JULIA_THREADS")
    N=parse(Int,args[1]);source=abspath(args[2]);out=abspath(args[3]);phys=abspath(args[4]);variant=args[5];nth=parse(Int,args[6])
    N in (4,6,8,10)&&variant in ("baseline","candidate")&&nth==Threads.nthreads()||error("Invalid N/variant/Julia thread count")
    ispath(out)&&!isempty(readdir(out))&&error("Output must be fresh");mkpath(out);OUT[]=out
    sha(joinpath(phys,"so5_g_scan.jl"))==PHYSICS_SHA||error("Physical module changed")
    for f in ("so5_g_scan.jl","performance.jl","ZhouGenerator.jl");Base.include(Main,joinpath(phys,f));end
    try
        Base.invokelatest(run,N,source,out,phys,variant,nth)
    catch err
        toml(joinpath(out,"failure.toml"),Dict("status"=>"failed","error"=>sprint(showerror,err)));rethrow()
    end
end
function run(N,source,out,phys,variant,nth)
    FuzzifiED.ElementType=Float64;FuzzifiED.SilentStd=true
    package=dirname(pathof(FuzzifiED));pkgsha=tree_sha(package)
    pkgsha==(variant=="baseline" ? BASE_SHA : CAND_SHA)||error("Loaded source tree is not pinned variant")
    sha(joinpath(package,"so3lver","core","comp_operator.jl"))==COMP_SHA||error("CompOperator changed")
    variant=="candidate"&&sha(joinpath(package,"so3lver","core","seg_operator.jl"))!=SEG_CAND_SHA&&error("Candidate segment source mismatch")
    repair=sha(joinpath(dirname(pathof(KrylovKit)),"eigsolve","lockedlanczos.jl"));repair==REPAIR_SHA||error("Solver repair differs")
    sr=ck(joinpath(source,"run.ckpt"));sg=ck(joinpath(source,"segment_spaces.ckpt"))
    sr.meta.nm==sg.meta.nm==N&&sr.meta.g==.9437||error("Source physical identity mismatch")
    sg.meta.package_sha==sr.meta.package_sha&&sg.meta.runner_sha==sr.meta.runner_sha||error("Source run/basis package or runner differs")
    sr.meta.package_sha in (BASE_SHA,"9d78d91a60aa3efc53cd3ce53a1827e73a8931b267d9f07e7dcc511cf4542f0f")||error("Basis must come from frozen baseline package")
    sg.meta.julia_version==sr.meta.julia_version==string(VERSION)||error("Basis Julia runtime mismatch")
    N==10&&sha(joinpath(source,"segment_spaces.ckpt","payload.jls"))!="9b7b4b991619f800011743b60053e22bac11deea28df424e0c5bf875dba10728"&&error("N10 basis is not frozen basis")
    native=parse(Int,get(ENV,"AB_BUILD_NATIVE","1"));blas=parse(Int,get(ENV,"AB_BUILD_BLAS",N<=6 ? "2" : "32"))
    1<=native<=nth&&blas>=1||error("Bad matched build policy")
    workers=Dict(t.name=>parse(Int,get(ENV,"AB_ACTION_"*uppercase(t.name),string(min(nth,t.name=="ground" ? 16 : t.name=="current" ? 64 : 32)))) for t in TARGETS)
    all(1<=n<=nth for n in values(workers))||error("Action worker count outside thread pool")
    identity=Dict("N"=>N,"g"=>.9437,"variant"=>variant,"package_sha256"=>pkgsha,"comp_sha256"=>COMP_SHA,"repair_sha256"=>repair,"basis_sha256"=>sha(joinpath(source,"segment_spaces.ckpt","payload.jls")),"source_run_sha256"=>sha(joinpath(source,"run.ckpt","payload.jls")),"harness_sha256"=>sha(@__FILE__),"julia_version"=>string(VERSION),"julia_threads"=>nth,"build_native"=>native,"build_blas"=>blas,"action_workers"=>workers,"source_policy"=>"same fixed-g complete source basis; candidate differs only pinned seg_operator source", "physics_files"=>Dict(f=>sha(joinpath(phys,f)) for f in ("so5_g_scan.jl","so5_g_checkpoint.jl","so5_c2_density_phase.jl","segment_operator_row_cache.jl","ZhouGenerator.jl","performance.jl")))
    toml(joinpath(out,"identity.toml"),identity)
    FuzzifiED.NumThreads=native;BLAS.set_num_threads(blas)
    cold=phase("cold_prepare_all") do;build(N,sg.spaces,"cold");end
    BLAS.set_num_threads(1);actions(cold,workers,"cold")
    cold=nothing;phase("between_builds_full_GC";native=1,blas=1) do;GC.gc(true);end
    FuzzifiED.NumThreads=native;BLAS.set_num_threads(blas)
    blocks=phase("warm_prepare_all") do;build(N,sg.spaces,"warm");end
    BLAS.set_num_threads(1);actions(blocks,workers,"warm")
    spectra=Dict{String,Any}();comparisons=Dict{String,Any}();references=Dict{String,Any}()
    for t in TARGETS
        b=blocks[t.name];chosen=nothing
        for k in unique(min.([8,12,24],b.dim))
            locked=spectrum(b,t,"locked",k,workers[t.name])
            if !locked.stats["closed"];continue;end
            ordinary=spectrum(b,t,"ordinary",k,workers[t.name])
            if !ordinary.stats["closed"];continue;end
            refpath=joinpath(source,"blocks","s$(t.sa)_s$(t.sb)_L$(t.l)","result_h.ckpt")
            reference=ck(refpath);reference.meta.run==sr.meta||error("Frozen spectrum reference identity mismatch")
            refs=filter(r->abs(r.c2-t.c2)<=1e-5&&r.rc<=1e-6&&r.rh!==nothing&&r.rh<=1e-6,reference.rows)
            isempty(refs)&&error("Source window lacks validated frozen anchor")
            en=minimum(r.energy for r in refs)
            maximum(abs(s.stats["target_energy"]-en) for s in (locked,ordinary))<=1e-6||error("Frozen baseline anchor energy mismatch")
            references[t.name]=Dict("energy"=>en,"diagnostic_payload_sha256"=>sha(joinpath(refpath,"payload.jls")))
            comp=compare_spectra(locked,ordinary)
            export_spectrum(t.name*"_locked",locked);export_spectrum(t.name*"_ordinary",ordinary)
            spectra[t.name]=Dict("locked"=>locked.stats,"ordinary"=>ordinary.stats)
            comparisons[t.name]=Dict(string(k)=>v for (k,v) in pairs(comp));chosen=true;break
        end
        chosen===true||error("Closed spectrum unavailable at k24")
        GC.gc()
    end
    kk=get(ENV,"AB_KK","1")=="1" ? kk_edge(N,sg.spaces,blocks,workers) : Dict("interpretation"=>"not requested")
    # Extra A2 validation runs only AFTER every matched performance phase.
    crosschecks=cross_original(blocks,workers,identity)
    geometry=Dict(t.name=>Dict("dimension"=>blocks[t.name].dim,"worklist_count"=>length(blocks[t.name].H.wklist),
        "destination_sector_count"=>size(blocks[t.name].H.cpspf.idsec,2),"decomposition_channel_count"=>blocks[t.name].H.nd,
        "active_coefficient_count"=>count(!iszero,blocks[t.name].H.coeff),
        "maximum_output_channel_size"=>maximum((p[i+1]-p[i] for p in blocks[t.name].H.cpspf.ptr_st for i in 1:length(p)-1);init=0),
        "workers"=>workers[t.name]) for t in TARGETS)
    toml(joinpath(out,"exports.toml"),Dict("arrays"=>EXPORTS))
    toml(joinpath(out,"result.toml"),Dict("status"=>"passed_internal_gates","N"=>N,"g"=>.9437,"variant"=>variant,"spectra"=>spectra,"frozen_anchors"=>references,"ordinary_locked"=>comparisons,"cross_original"=>crosschecks,"operator_geometry"=>geometry,"kk"=>kk,"phases"=>PHASES,"final_rss"=>Dict(string(k)=>v for (k,v) in pairs(rss())),"timing_scope"=>"Only matched named phases are comparable; baseline A2 adds original-action crosschecks, so whole-process totals/final HWM are unequal-work and must not be compared as speedups", "interpretation"=>"targeted full H/C2 and rank1 candidate probe, not full N12 KK/OPE timing"))
    println("PHYSICAL_AB_INTERNAL_PASS ",variant," N=",N)
end
abspath(PROGRAM_FILE)==abspath(@__FILE__)&&main()
