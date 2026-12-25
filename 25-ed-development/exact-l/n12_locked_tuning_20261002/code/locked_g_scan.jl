using FuzzifiED,FuzzifiED.SO3lver,KrylovKit,LinearAlgebra,Random,Serialization,SHA,TOML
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
            pairs[pair]=(P.build_segment_operators_with_optional_cache!(cache,ss[1],ss[2],template),P.build_segment_operators_with_optional_cache!(cache,ss[1],ss[2],cc))
        end
        space=BuildCompSpace(ss,[2N,0,0],2t.l)
        blocks[t.name]=(H=BuildCompOperator(space,template,pairs[pair][1]),C=BuildCompOperator(space,cc,pairs[pair][2]),dim=space.dim)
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
    dim=block.dim
    for requested in unique(min.([8,12,24],dim))
        m=solver=="locked" ? min(dim,requested<=8 ? 16 : 24) : min(dim,max(2requested+8,32))
        alg=solver=="locked" ? LockedLanczos(krylovdim=m,maxiter=500,tol=1e-9,tol_lock=1e-11,verbosity=0) : Lanczos(krylovdim=m,maxiter=500,tol=1e-9,verbosity=0)
        # Independent full-block random seed at EVERY point and attempt. Never a pure-C2 warm start.
        seed=5052026+100*t.sa+10*t.sb+t.l;x=normalize(randn(MersenneTwister(seed),dim))
        began=time();en,vs,info=eigsolve(v->block.H*v,x,requested,:SR,alg)
        order=sortperm(en);E=Float64.(en[order]);V=[Vector{Float64}(vs[i]) for i in order]
        length(E)>=requested||error("Solver shortfall $(t.name) $solver requested=$requested returned=$(length(E))")
        # Validate ALL returned Ritz states, regardless of solver convergence flag.
        rh=[norm(block.H*v-E[i]*v) for (i,v) in enumerate(V)]
        gram=[dot(a,b) for a in V,b in V];orth=norm(gram-I)
        info.converged>=requested&&maximum(rh)<=1e-7&&orth<=1e-7||error("Absolute H/orthogonality gate failed $(t.name) $solver H=$(maximum(rh)) orth=$orth")
        c2=Float64[];rc=Float64[]
        for v in V;cv=block.C*v;c=dot(v,cv);push!(c2,c);push!(rc,norm(cv-c*v));end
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
                "H_residuals"=>rh,"seed"=>seed,"warmstart"=>false)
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
    N in (4,6,12)&&nth>0&&mode in ("smoke","scan")||error("Invalid N/threads/mode")
    mode=="scan"&&N!=12&&error("Production bracket is N12 only")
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
    files=("so5_g_scan.jl","so5_g_checkpoint.jl","so5_c2_density_phase.jl","segment_operator_row_cache.jl")
    fingerprints=Dict(f=>sha(joinpath(phys,f)) for f in files)
    fingerprints["controller"]=sha(@__FILE__);fingerprints["lockedlanczos"]=sha(kl)
    fingerprints["krylov_source_tree"]=tree_sha(dirname(pathof(KrylovKit)))
    fingerprints["source_run"]=sha(joinpath(source,"run.ckpt","payload.jls"))
    fingerprints["basis"]=sha(joinpath(source,"segment_spaces.ckpt","payload.jls"));fingerprints["package"]=pkg
    fingerprint=bytes2hex(sha256(join((k*":"*fingerprints[k] for k in sort(collect(keys(fingerprints)))),"\n")))
    meta=(N=N,fingerprint=fingerprint,julia_version=string(VERSION),schema="locked-affine-g-scan-v1")
    puttoml(joinpath(out,"identity.toml"),Dict("N"=>N,"fingerprint"=>fingerprint,"sources"=>fingerprints,"mode"=>mode,
        "limits"=>Dict("physical_points"=>12,"kmax"=>24,"maxiter"=>500,"eig_tol"=>1e-9,"absolute_H_tol"=>1e-7,
        "absolute_C2_tol"=>1e-6,"g_width_tol"=>1e-4,"F_tol"=>1e-5),"julia_version"=>string(VERSION)))
    build_blas=parse(Int,get(ENV,"TUNING_BUILD_BLAS",N==12 ? "64" : "2"));build_blas>=1||error("TUNING_BUILD_BLAS must be positive")
    BLAS.set_num_threads(build_blas);scan=prepare(N,seg.spaces);BLAS.set_num_threads(1)
    start=N==12 ? G0 : .9437
    locked=point(scan,meta,out,start,"locked");ordinary=point(scan,meta,out,start,"ordinary";tag="ordinary_initial")
    agreement=compare(locked,ordinary)
    if N==12
        for (name,en) in (("ground",15.356198897678741),("current",18.416864416605975),("stress",19.958677688921846))
            abs(locked.states[name].stats["energy"]-en)<=1e-6||error("Initial Job3059 anchor mismatch $name")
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
        !haskey(points,g)&&length(points)>=12&&error("Twelve physical g-point budget exhausted")
        p=point(scan,meta,out,g,"locked");points[g]=p.F;p
    end
    a=locked;b=record(1.05)
    minimum(values(overlaps(a,b)))<.7&&push!(warnings,"Wide initial step overlap below 0.7; final local continuity required")
    if signbit(a.F)==signbit(b.F);b=record(1.12);end
    signbit(a.F)!=signbit(b.F)||error("Root not bracketed through 1.12")
    while true
        validgs=filter(g->a.g<=g<=b.g,collect(keys(points)))
        bg=validgs[argmin(abs.([points[g] for g in validgs]))]
        best=bg==a.g ? a : bg==b.g ? b : record(bg)
        if abs(best.F)<=1e-5 && b.g-a.g<=1e-4;break;end
        length(points)>=12&&error("Twelve point budget exhausted before F AND width tolerances")
        # Once F is small, explicitly close a narrow sign-changing bracket around it.
        if abs(best.F)<=1e-5 && b.g-a.g>1e-4 && length(points)<=10
            lo=max(a.g,best.g-4.9e-5);hi=min(b.g,best.g+4.9e-5)
            pa=lo==a.g ? a : record(lo);pb=hi==b.g ? b : record(hi)
            if signbit(pa.F)!=signbit(pb.F);a=pa;b=pb;continue;end
        end
        g=(a.g*b.F-b.g*a.F)/(b.F-a.F)
        # Safeguard against endpoint stagnation while retaining fast local secant convergence.
        margin=1e-6*(b.g-a.g);g=clamp(g,a.g+margin,b.g-margin)
        (haskey(points,g)||!isfinite(g))&&(g=(a.g+b.g)/2)
        p=record(g)
        near=abs(g-a.g)<=abs(g-b.g) ? a : b
        minimum(values(overlaps(p,near)))<.7&&push!(warnings,"Branch overlap below0.7 at g=$g; final local continuity required")
        if signbit(p.F)==signbit(a.F);a=p;else;b=p;end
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
        "source_fingerprint"=>fingerprint,"claim"=>"finite-N stress/current-gap matching only; not a true critical point",
        "ground_scope"=>"lowest C2=0 in s0_s0_L0, not certified global ground over all blocks"))
end
abspath(PROGRAM_FILE)==abspath(@__FILE__)&&main()
