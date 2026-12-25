using FuzzifiED,FuzzifiED.SO3lver,KrylovKit,LinearAlgebra,Random,Serialization,SHA,TOML
include(joinpath(@__DIR__,"performance.jl"))
using .ScanPerformance
const REPAIR_SHA="7ce6141ce43453d25eb35f0ec287a89b7b5bb9fa46e9581cadcf2b73a8ddebad"
const PACKAGE_SHA="5f3bfdd93049aa8a07719cef9e4057662182a6053c6b71692ff0e9903bc44d7b"
const COMP_SHA="192f119b53be56e71b0e2069b149779e08f2fc70e9a00cd0373e8cbebaf9e0da"
const PHYSICS_SHA="502f3144ae48f393e72f7afdf48a29a26433b03ebed0f6e83de26cb6e7f0f6eb"
const G0=.9753477137817606
const TARGETS=((name="ground",sa=0,sb=0,l=0,c2=0.),(name="current",sa=0,sb=1,l=1,c2=3.),(name="stress",sa=0,sb=0,l=2,c2=0.))
sha(p)=open(io->bytes2hex(sha256(io)),p)
function tree_sha(root;native=false)
    files=String[]
    for (d,_,ns) in walkdir(root);append!(files,(joinpath(d,n) for n in ns if endswith(n,".jl")));end
    sort!(files)
    bytes2hex(sha256(join(((native ? relpath(f,root) : replace(relpath(f,root),'\\'=>'/'))*":"*sha(f) for f in files),"\n")))
end
function loadck(path)
    file=joinpath(path,"payload.jls");sha(file)==strip(read(joinpath(path,"sha256.txt"),String))||error("Checkpoint SHA mismatch $path")
    open(deserialize,file)
end
function saveck(path,x)
    ispath(path)&&error("Immutable checkpoint exists $path");mkpath(dirname(path));tmp=mktempdir(dirname(path);prefix=".pending-")
    try
        open(io->serialize(io,x),joinpath(tmp,"payload.jls"),"w")
        write(joinpath(tmp,"sha256.txt"),sha(joinpath(tmp,"payload.jls"))*"\n");mv(tmp,path)
    finally
        isdir(tmp)&&rm(tmp;recursive=true)
    end
end
function puttoml(path,x)
    io=IOBuffer();TOML.print(io,x;sorted=true);body=String(take!(io));mkpath(dirname(path))
    if isfile(path);read(path,String)==body||error("Immutable receipt differs $path");return;end
    temp=path*".pending.$(getpid())";write(temp,body);mv(temp,path)
end
function prepare(N,seg)
    P=ZhouGScan;nn,dd,cc=P.build_terms(N);template=nn+dd
    coeffn=P.real_coeff(nn);coeffp=P.real_coeff(dd)
    cache=P.SegmentOperatorRowCache(256*1024^2);pairs=Dict{Tuple{Int,Int},Any}();blocks=Dict{String,Any}()
    for t in TARGETS
        pair=(t.sa,t.sb);ss=[seg[t.sa+1],seg[t.sb+1]]
        if !haskey(pairs,pair)
            sh=ScanPerformance.stage("pair_$(t.sa)_$(t.sb)_H") do
                P.build_segment_operators_with_optional_cache!(cache,ss[1],ss[2],template)
            end
            sc=ScanPerformance.stage("pair_$(t.sa)_$(t.sb)_C2") do
                P.build_segment_operators_with_optional_cache!(cache,ss[1],ss[2],cc)
            end
            pairs[pair]=(sh,sc)
        end
        space=ScanPerformance.stage("space_$(t.name)") do
            BuildCompSpace(ss,[2N,0,0],2t.l)
        end
        H=ScanPerformance.stage("composite_$(t.name)_H") do
            BuildCompOperator(space,template,pairs[pair][1])
        end
        C=ScanPerformance.stage("composite_$(t.name)_C2") do
            BuildCompOperator(space,cc,pairs[pair][2])
        end
        blocks[t.name]=(H=H,C=C,dim=space.dim)
        println("PREPARED ",t.name," dim=",space.dim);flush(stdout)
    end
    (blocks=blocks,nn=coeffn,dd=coeffp,n=length(nn))
end
function setg!(scan,g)
    for b in values(scan.blocks)
        b.H.coeff[1:scan.n].=scan.nn;b.H.coeff[scan.n+1:end].=-g.*scan.dd
    end
end
function solve_target(block,t,solver)
    FuzzifiED.NumThreads=block.workers # stage telemetry must reflect this block's explicit action workers
    dim=block.dim
    for requested in unique(min.([8,12,24],dim))
        m=solver=="locked" ? min(dim,requested<=8 ? 16 : 24) : min(dim,max(2requested+8,32))
        alg=solver=="locked" ? LockedLanczos(krylovdim=m,maxiter=500,tol=1e-9,tol_lock=1e-11,verbosity=0) : Lanczos(krylovdim=m,maxiter=500,tol=1e-9,verbosity=0)
        # Independent full-block random seed at EVERY point and attempt. Never a pure-C2 warm start.
        seed=5052026+100*t.sa+10*t.sb+t.l;x=normalize(randn(MersenneTwister(seed),dim))
        began=time();callback_seconds=Ref(0.0);callback_calls=Ref(0)
        function action(v)
            started=time_ns();result=*(block.H,v;num_th=block.workers)
            callback_seconds[]+=(time_ns()-started)*1e-9;callback_calls[]+=1;result
        end
        eig_began=time()
        en,vs,info=ScanPerformance.stage("eig_$(solver)_$(t.name)_k$(requested)") do
            eigsolve(action,x,requested,:SR,alg)
        end
        eig_seconds=time()-eig_began
        callback_calls[]==info.numops||error("Eigensolver callback count mismatch")
        order=sortperm(en);E=Float64.(en[order]);V=[Vector{Float64}(vs[i]) for i in order]
        length(E)>=requested||error("Solver shortfall $(t.name) $solver requested=$requested returned=$(length(E))")
        # Validate ALL returned Ritz states, regardless of solver convergence flag.
        rh=ScanPerformance.stage("validate_H_$(solver)_$(t.name)_k$(requested)") do
            [norm(*(block.H,v;num_th=block.workers)-E[i]*v) for (i,v) in enumerate(V)]
        end
        gram=[dot(a,b) for a in V,b in V];orth=norm(gram-I)
        info.converged>=requested&&maximum(rh)<=1e-7&&orth<=1e-7||error("Absolute H/orthogonality gate failed $(t.name) $solver H=$(maximum(rh)) orth=$orth")
        c2=Float64[];rc=Float64[]
        ScanPerformance.stage("validate_C2_$(solver)_$(t.name)_k$(requested)") do
            for v in V;cv=*(block.C,v;num_th=block.workers);c=dot(v,cv);push!(c2,c);push!(rc,norm(cv-c*v));end
        end
        ids=findall(i->abs(c2[i]-t.c2)<=1e-5&&rc[i]<=1e-6,eachindex(E))
        gap=length(E)>1 ? E[end]-E[end-1] : Inf
        covered=length(E)==dim||gap>1e-6
        chosen=isempty(ids) ? 0 : first(ids)
        if chosen>0
            all(i->rc[i]<=1e-6&&abs(c2[i]-round(c2[i]))<=1e-5,1:chosen)||error("Unresolved lower C2 state may hide target $(t.name); fail closed")
        end
        if covered&&chosen>0&&(chosen<length(E)||length(E)==dim)
            stats=Dict("target"=>t.name,"energy"=>E[chosen],"c2"=>c2[chosen],"absolute_c2_residual"=>rc[chosen],
                "absolute_h_residual"=>rh[chosen],"maximum_absolute_H_residual_all_returned"=>maximum(rh),
                "orthogonality_frobenius"=>orth,"selected_index"=>chosen,"requested"=>requested,"returned"=>length(E),
                "dimension"=>dim,"boundary_gap"=>gap,"active_dimension"=>m,"reported_converged"=>info.converged,
                "numops"=>info.numops,"seconds"=>time()-began,"energies"=>E,"c2_values"=>c2,"c2_residuals"=>rc,
                "H_residuals"=>rh,"seed"=>seed,"warmstart"=>false,
                "action_workers"=>block.workers,"eigsolve_wall_seconds"=>eig_seconds,
                "H_callback_seconds"=>callback_seconds[],"H_callback_calls"=>callback_calls[],
                "eigsolve_noncallback_seconds"=>max(0.0,eig_seconds-callback_seconds[]))
            return (stats=stats,vector=V[chosen])
        end
        println("EXPAND target=$(t.name) requested=$requested missing=$(chosen==0) gap=$gap");flush(stdout)
    end
    error("Target/window coverage failed at k24 $(t.name)")
end
function point(scan,meta,root,g,solver;tag=solver)
    path=joinpath(root,"points",bitstring(g),tag);setg!(scan,g);selected=Dict{String,Any}()
    for t in TARGETS
        p=joinpath(path,t.name*".ckpt")
        identity=(meta=meta,g=g,solver=solver,tag=tag,target=t)
        if isdir(p)
            value=loadck(p);value.identity==identity||error("Cached point identity mismatch");selected[t.name]=value.result
        else
            result=solve_target(scan.blocks[t.name],t,solver)
            saveck(p,(identity=identity,result=result));selected[t.name]=result
        end
        println("TARGET g=$g solver=$solver $(t.name) E=$(selected[t.name].stats["energy"])");flush(stdout)
    end
    e0=selected["ground"].stats["energy"];ej=selected["current"].stats["energy"];et=selected["stress"].stats["energy"]
    ej>e0||error("Nonpositive current gap");F=2*(et-e0)/(ej-e0)-3
    rows=Dict(k=>v.stats for (k,v) in selected)
    puttoml(joinpath(path,"point.toml"),Dict("g"=>g,"F"=>F,"solver"=>solver,"tag"=>tag,"targets"=>rows,
        "formula"=>"2*(ET-E0)/(EJ-E0)-3","global_ground_verified"=>false,"source_fingerprint"=>meta.fingerprint))
    (g=g,F=F,states=selected,path=path)
end
function compare(a,b)
    abs(a.F-b.F)<=1e-6||error("Locked/ordinary F mismatch")
    deltas=Dict{String,Any}()
    for t in TARGETS
        x=a.states[t.name];y=b.states[t.name];de=abs(x.stats["energy"]-y.stats["energy"])
        ov=abs(dot(x.vector,y.vector));de<=1e-6&&ov>=.95||error("Locked/ordinary target mismatch $(t.name)")
        deltas[t.name]=Dict("energy_difference"=>de,"same_g_overlap"=>ov)
    end
    deltas
end
function overlaps(a,b)
    Dict(t.name=>abs(dot(a.states[t.name].vector,b.states[t.name].vector)) for t in TARGETS)
end
function main(args=ARGS)
    length(args)==6||error("usage: locked_g_scan.jl N SOURCE_ROOT OUTPUT PHYSICS_DIR THREADS smoke|scan")
    N=parse(Int,args[1]);source=abspath(args[2]);out=abspath(args[3]);phys=abspath(args[4]);nth=parse(Int,args[5]);mode=args[6]
    N in (4,6,10,12)&&nth>0&&mode in ("smoke","scan")||error("Invalid N/threads/mode")
    mode=="scan"&&!(N in (10,12))&&error("Production scan requires N10 or N12")
    sha(joinpath(phys,"so5_g_scan.jl"))==PHYSICS_SHA||error("Physical scan source differs")
    Base.include(Main,joinpath(phys,"so5_g_scan.jl"))
    # Definitions loaded dynamically above are called from a fresh world below.
    try
        Base.invokelatest(run,N,source,out,phys,nth,mode)
    catch err
        message=sprint(showerror,err)
        status=occursin("not bracketed",message) ? "unbracketed" : occursin("budget",message) ? "nonconverged_budget_exhausted" : occursin("REVIEW_REQUIRED",message) ? "review_required" : "failed_numerical_or_identity_gate"
        puttoml(joinpath(out,"failures","failure_$(time_ns()).toml"),Dict("status"=>status,"error"=>message,"controller_sha"=>sha(@__FILE__),"N"=>N,"valid_point_cache_preserved"=>true))
        rethrow()
    end
end
function run(N,source,out,phys,nth,mode)
    FuzzifiED.ElementType=Float64;FuzzifiED.SilentStd=true;FuzzifiED.NumThreads=nth;BLAS.set_num_threads(1)
    kl=joinpath(dirname(pathof(KrylovKit)),"eigsolve","lockedlanczos.jl")
    sha(kl)==REPAIR_SHA||error("Unreviewed LockedLanczos repair")
    sha(joinpath(dirname(pathof(FuzzifiED)),"so3lver","core","comp_operator.jl"))==COMP_SHA||error("CompOperator differs")
    pkg=tree_sha(dirname(pathof(FuzzifiED)));pkg==PACKAGE_SHA||error("Physical package differs")
    seg=loadck(joinpath(source,"segment_spaces.ckpt"));seg.meta.nm==N||error("Basis N mismatch")
    seg.meta.package_sha in (pkg,tree_sha(dirname(pathof(FuzzifiED));native=true))||error("Basis/package mismatch")
    seg.meta.julia_version==string(VERSION)||error("Basis Julia version mismatch")
    source_run=loadck(joinpath(source,"run.ckpt"))
    source_run.meta.nm==N||error("Source run N mismatch")
    source_run.meta.package_sha==seg.meta.package_sha&&source_run.meta.julia_version==seg.meta.julia_version||error("Source run/basis package or runtime mismatch")
    source_run.meta.runner_sha==seg.meta.runner_sha||error("Source run/basis runner mismatch")
    N==12&&source_run.meta.g!=G0&&error("N12 source must be the frozen initial point")
    start=N==12 ? G0 : .9437
    source_run.meta.g==start||error("Source initial coupling mismatch")
    anchors=Dict{String,Any}()
    if N==10
        anchorpath=get(ENV,"TUNING_ANCHOR_TOML","");isfile(anchorpath)||error("N10 requires TUNING_ANCHOR_TOML")
        anchors=TOML.parsefile(anchorpath)
        anchors["N"]==10&&anchors["g"]==start||error("N10 anchor identity mismatch")
        sha(joinpath(source,"run.ckpt","payload.jls"))==anchors["run_sha256"]||error("N10 frozen source run SHA mismatch")
        anchors["basis_sha256"]=="9b7b4b991619f800011743b60053e22bac11deea28df424e0c5bf875dba10728"||error("Wrong N10 reference basis")
        sha(joinpath(source,"segment_spaces.ckpt","payload.jls"))==anchors["basis_sha256"]||error("N10 basis is not pinned reference")
        isempty(anchors["provenance"])&&error("N10 anchor provenance required")
    end
    files=("so5_g_scan.jl","so5_g_checkpoint.jl","so5_c2_density_phase.jl","segment_operator_row_cache.jl")
    fingerprints=Dict(f=>sha(joinpath(phys,f)) for f in files)
    fingerprints["controller"]=sha(@__FILE__);fingerprints["lockedlanczos"]=sha(kl)
    fingerprints["performance"]=sha(joinpath(@__DIR__,"performance.jl"))
    N==10&&(fingerprints["anchor_receipt"]=sha(ENV["TUNING_ANCHOR_TOML"]))
    fingerprints["krylov_source_tree"]=tree_sha(dirname(pathof(KrylovKit)))
    fingerprints["source_run"]=sha(joinpath(source,"run.ckpt","payload.jls"))
    fingerprints["basis"]=sha(joinpath(source,"segment_spaces.ckpt","payload.jls"));fingerprints["package"]=pkg
    fingerprint=bytes2hex(sha256(join((k*":"*fingerprints[k] for k in sort(collect(keys(fingerprints)))),"\n")))
    maxpoints=N==10 ? 16 : 12
    ScanPerformance.initialize(out)
    settingspath=joinpath(out,"performance_settings.toml")
    savedsettings=isfile(settingspath) ? TOML.parsefile(settingspath) : nothing
    if savedsettings!==nothing
        savedsettings["source_fingerprint"]==fingerprint||error("Saved performance settings belong to changed source")
        build=(native_threads=Int(savedsettings["build_native_threads"]),blas_threads=Int(savedsettings["build_blas_threads"]))
    else
        build=ScanPerformance.benchmark_build(N,seg.spaces,out)
    end
    FuzzifiED.NumThreads=build.native_threads;BLAS.set_num_threads(build.blas_threads)
    scan=ScanPerformance.stage("prepare_all") do
        prepare(N,seg.spaces)
    end
    BLAS.set_num_threads(1);setg!(scan,start)
    workers=Dict{String,Int}()
    for t in TARGETS
        b=scan.blocks[t.name]
        w=savedsettings===nothing ? ScanPerformance.benchmark_action(b.H,b.C,out,t.name) : Int(savedsettings["action_workers"][t.name])
        1<=w<=nth||error("Action workers outside available Julia thread count")
        workers[t.name]=w;scan.blocks[t.name]=merge(b,(workers=w,))
    end
    settings=Dict("source_fingerprint"=>fingerprint,"build_native_threads"=>build.native_threads,
        "build_blas_threads"=>build.blas_threads,"action_blas_threads"=>1,"action_workers"=>workers)
    puttoml(settingspath,settings)
    fingerprints["performance_settings"]=sha(settingspath)
    effective_fingerprint=bytes2hex(sha256(fingerprint*":"*fingerprints["performance_settings"]))
    meta=(N=N,fingerprint=effective_fingerprint,julia_version=string(VERSION),schema="zhou-v0.0.4-locked-affine-g-scan-v1")
    puttoml(joinpath(out,"identity.toml"),Dict("N"=>N,"fingerprint"=>effective_fingerprint,"sources"=>fingerprints,"mode"=>mode,
        "performance_settings"=>settings,"limits"=>Dict("physical_points"=>maxpoints,"kmax"=>24,"maxiter"=>500,"eig_tol"=>1e-9,"absolute_H_tol"=>1e-7,
        "absolute_C2_tol"=>1e-6,"g_width_tol"=>1e-4,"F_tol"=>1e-5),"julia_version"=>string(VERSION)))
    locked=point(scan,meta,out,start,"locked");ordinary=point(scan,meta,out,start,"ordinary";tag="ordinary_initial")
    agreement=compare(locked,ordinary)
    if N==12
        for (name,en) in (("ground",15.356198897678741),("current",18.416864416605975),("stress",19.958677688921846))
            abs(locked.states[name].stats["energy"]-en)<=1e-6||error("Initial Job3059 anchor mismatch $name")
        end
    end
    if N==10
        for t in TARGETS
            abs(locked.states[t.name].stats["energy"]-anchors[t.name*"_energy"])<=1e-6||error("N10 frozen initial anchor mismatch $(t.name)")
        end
    end
    puttoml(joinpath(out,"initial_comparison.toml"),Dict("g"=>start,"F"=>locked.F,"comparison"=>agreement))
    if mode=="smoke"
        near=point(scan,meta,out,start+.001,"locked");ov=overlaps(locked,near)
        minimum(values(ov))>=.95||error("Smoke branch continuity failed")
        puttoml(joinpath(out,"smoke.toml"),Dict("status"=>"passed","N"=>N,"F_initial"=>locked.F,"F_nearby"=>near.F,"overlaps_distinct_g"=>ov));return
    end
    # Keep only the current bracket vectors in memory; all evaluated points stay immutable on disk.
    points=Dict(start=>locked.F);warnings=String[]
    function record(g)
        N==10&&!(.85<=g<=1.08)&&error("N10 point outside authorized bracket bounds")
        !haskey(points,g)&&length(points)>=maxpoints&&error("Physical g-point budget exhausted ($maxpoints)")
        p=point(scan,meta,out,g,"locked");points[g]=p.F;p
    end
    bracketed(p,q)=p.F==0.0||q.F==0.0||signbit(p.F)!=signbit(q.F)
    if N==10
        # The historical point may already meet F tolerance; close its bracket locally first.
        trialgs=abs(locked.F)<=1e-5 ? [start-4.9e-5,start+4.9e-5,.9237,.9637,.8937,.9937,.85,1.08] : [.9237,.9637,.8937,.9937,.85,1.08]
        local a,b
        found=false
        for g in trialgs
            p=record(g)
            minimum(values(overlaps(locked,p)))<.7&&push!(warnings,"Wide bracket step overlap below0.7 at g=$g; final local continuity required")
            gs=sort(collect(keys(points)))
            candidates=[(gs[i],gs[i+1]) for i in 1:length(gs)-1 if points[gs[i]]==0.0||points[gs[i+1]]==0.0||signbit(points[gs[i]])!=signbit(points[gs[i+1]])]
            if !isempty(candidates)
                pair=candidates[argmin([v[2]-v[1] for v in candidates])]
                a=record(pair[1]);b=record(pair[2]);found=true;break
            end
        end
        found||error("Root not bracketed within [0.85,1.08]")
    else
        a=locked;b=record(1.05)
        minimum(values(overlaps(a,b)))<.7&&push!(warnings,"Wide initial step overlap below0.7; final local continuity required")
        if !bracketed(a,b);b=record(1.12);end
        bracketed(a,b)||error("Root not bracketed through 1.12")
    end
    while true
        validgs=filter(g->a.g<=g<=b.g,collect(keys(points)))
        bg=validgs[argmin(abs.([points[g] for g in validgs]))]
        best=bg==a.g ? a : bg==b.g ? b : record(bg)
        if abs(best.F)<=1e-5 && b.g-a.g<=1e-4;break;end
        length(points)>=maxpoints&&error("Point budget exhausted before F AND width tolerances")
        # Once F is small, explicitly close a narrow sign-changing bracket around it.
        if abs(best.F)<=1e-5 && b.g-a.g>1e-4 && length(points)<=maxpoints-2
            lo=max(a.g,best.g-4.9e-5);hi=min(b.g,best.g+4.9e-5)
            pa=lo==a.g ? a : record(lo);pb=hi==b.g ? b : record(hi)
            if bracketed(pa,pb);a=pa;b=pb;continue;end
        end
        g=(a.g*b.F-b.g*a.F)/(b.F-a.F)
        # Safeguard against endpoint stagnation while retaining fast local secant convergence.
        margin=1e-6*(b.g-a.g);g=clamp(g,a.g+margin,b.g-margin)
        (haskey(points,g)||!isfinite(g))&&(g=(a.g+b.g)/2)
        p=record(g)
        near=abs(g-a.g)<=abs(g-b.g) ? a : b
        minimum(values(overlaps(p,near)))<.7&&push!(warnings,"Branch overlap below0.7 at g=$g; final local continuity required")
        if bracketed(a,p);b=p;else;a=p;end
    end
    bestg=first(sort(filter(g->a.g<=g<=b.g,collect(keys(points)));by=g->abs(points[g])))
    best=record(bestg)
    abs(best.F)<=1e-5&&b.g-a.g<=1e-4||error("Final physical root tolerances failed")
    othergs=filter(!=(bestg),collect(keys(points)));nearest=othergs[argmin(abs.(othergs.-bestg))]
    neighbor=record(nearest);ov=overlaps(best,neighbor);minimum(values(ov))>=.95||error("REVIEW_REQUIRED final distinct-g overlap below0.95")
    finalordinary=point(scan,meta,out,bestg,"ordinary";tag="ordinary_final")
    finalagreement=compare(best,finalordinary)
    puttoml(joinpath(out,"selected_g.toml"),Dict("status"=>"finite_N_tuned_condition_validated","N"=>N,"g"=>bestg,"F"=>best.F,
        "bracket"=>[a.g,b.g],"bracket_width"=>b.g-a.g,"physical_points"=>length(points),
        "neighbor_g"=>nearest,"overlaps_distinct_g"=>ov,"ordinary_validation"=>finalagreement,"warnings"=>warnings,
        "source_fingerprint"=>effective_fingerprint,"performance_settings_sha256"=>sha(settingspath),"claim"=>"finite-N stress/current-gap matching only; not a true critical point",
        "ground_scope"=>"lowest C2=0 in s0_s0_L0, not certified global ground over all blocks"))
end
abspath(PROGRAM_FILE)==abspath(@__FILE__)&&main()
