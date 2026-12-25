using FuzzifiED, FuzzifiED.SO3lver, LinearAlgebra, Serialization, SHA, TOML
const MODDIR = get(ENV,"POSTPROCESS_MODULE_DIR",@__DIR__)
include(joinpath(MODDIR,"KKProjection.jl"))
include(joinpath(MODDIR,"ZhouGenerator.jl"))
using .KKProjection, .ZhouGenerator
const COMP_SHA = "192f119b53be56e71b0e2069b149779e08f2fc70e9a00cd0373e8cbebaf9e0da"
const SCHEMA = "fixed-g-current-sector-kk-v1"
sha(path) = open(io->bytes2hex(sha256(io)),path)
function package_sha(root)
    files=String[]
    for (dir,_,names) in walkdir(root)
        append!(files,(joinpath(dir,n) for n in names if endswith(n,".jl")))
    end
    sort!(files)
    bytes2hex(sha256(join((relpath(f,root)*":"*sha(f) for f in files),"\n")))
end
key(a,b,l) = "s$(a)_s$(b)_L$(l)"
FuzzifiED.ElementType=Float64
FuzzifiED.SilentStd=true

function puttext(path,body)
    if isfile(path)
        read(path,String)==body || error("Immutable export differs: $path")
        return
    end
    mkpath(dirname(path))
    tmp,io=mktemp(dirname(path))
    try
        write(io,body);close(io);mv(tmp,path)
    finally
        isopen(io) && close(io)
        isfile(tmp) && rm(tmp)
    end
end
function csv(path,header,rows)
    encode(x)="\""*replace(string(x),'"'=>"\"\"")*"\""
    io=IOBuffer();println(io,join(header,","))
    for row in rows; println(io,join(encode.(collect(row)),","));end
    puttext(path,String(take!(io)))
end
function toml(path,d)
    io=IOBuffer();TOML.print(io,d;sorted=true);puttext(path,String(take!(io)))
end
function matrix_csv(path,M)
    csv(path,["row","column","real","imag"],
        ((i,j,real(M[i,j]),imag(M[i,j])) for j in axes(M,2) for i in axes(M,1)))
end
function compatible(a,b)
    all(k->hasproperty(a,k)&&hasproperty(b,k)&&getproperty(a,k)==getproperty(b,k),
        (:nm,:g,:package_sha,:runner_sha,:c2_phase_sha,:source_sha,:element_type,:issymmetric)) || error("Different frozen model/source identities")
end
function window(root,a,b,l,model)
    k=key(a,b,l);path=joinpath(root,"blocks",k)
    e=checked_checkpoint(joinpath(path,"eig.ckpt"))
    d=checked_checkpoint(joinpath(path,"result_h.ckpt"))
    e.meta.run==d.meta.run || error("Mixed eig/result metadata: $k")
    compatible(e.meta.run,model)
    (e.meta.si,e.meta.sj,e.meta.l)==(a,b,l) || error("Wrong eig block: $k")
    (d.meta.si,d.meta.sj,d.meta.l)==(a,b,l) || error("Wrong result block: $k")
    w=state_window(e,d)
    issorted(w.E) || error("Energy window must be sorted")
    gap=w.E[end]-w.E[end-1]
    (gap>1e-6 || length(w.E)==e.dim) || error("Unresolved terminal eigenspace boundary at $k (gap=$gap); expand target/source window")
    all(abs(r.c2-round(r.c2))<1e-5 for r in w.rows) || error("Unresolved Casimir")
    # Validate the light index as well if the source runner wrote one.
    ip=joinpath(path,"eig.ckpt","index.jls")
    if isfile(ip)
        sha(ip)==strip(read(joinpath(path,"eig.ckpt","index.sha256.txt"),String)) || error("Index hash mismatch")
        idx=open(deserialize,ip)
        idx.meta==e.meta && idx.energy==e.energy && idx.vector_shape==size(e.vectors) || error("Index mismatch")
    end
    (E=w.E,V=w.V,C2=[r.c2 for r in w.rows],dim=e.dim,
     sha=sha(joinpath(path,"eig.ckpt","payload.jls")),
     diagnostic_sha=sha(joinpath(path,"result_h.ckpt","payload.jls")),
     terminal_gap=gap,max_h=maximum(r.rh for r in w.rows),max_c2=maximum(r.rc for r in w.rows))
end
small(w)=(E=w.E,C2=w.C2,dim=w.dim,sha=w.sha,diagnostic_sha=w.diagnostic_sha,
          terminal_gap=w.terminal_gap,max_h=w.max_h,max_c2=w.max_c2)

function component(root,targetroot,output,seg,N,model,lf,nth)
    name="s0_s1_L1_to_L$(lf)";path=joinpath(output,"components",name*".ckpt")
    S=window(root,0,1,1,model);T=window(targetroot,0,1,lf,model)
    gsha=sha(joinpath(MODDIR,"ZhouGenerator.jl"));psha=sha(joinpath(MODDIR,"KKProjection.jl"))
    identity=(schema=SCHEMA,N=N,g=model.g,lf=lf,source_sha=S.sha,target_sha=T.sha,
        source_diagnostic_sha=S.diagnostic_sha,target_diagnostic_sha=T.diagnostic_sha,
        generator_sha=gsha,projection_sha=psha,script_sha=sha(@__FILE__),
        source_segment_sha=sha(joinpath(root,"segment_spaces.ckpt","payload.jls")))
    if isdir(path)
        e=checked_checkpoint(path);e.identity==identity||error("Component identity changed")
        return e
    end
    ss=BuildCompSpace([seg[1],seg[2]],[2N,0,0],2)
    ts=lf==1 ? ss : BuildCompSpace([seg[1],seg[2]],[2N,0,0],2lf)
    ss.dim==S.dim && ts.dim==T.dim || error("Current component basis dimension mismatch")
    candidates=generator_candidates(N)
    terms=(candidates.density_squared,candidates.symplectic_pair_squared)
    overlaps=[zeros(length(T.E),length(S.E)) for _ in 1:2]
    gram=zeros(2,2,length(S.E))
    ops=[BuildCompOperator(ss,ts,t,BuildSegOperators([seg[1],seg[2]],t;num_th=nth),2;disp_std=false) for t in terms]
    for j in eachindex(S.E)
        images=[op*S.V[:,j] for op in ops]
        for p in 1:2
            overlaps[p][:,j]=T.V'*images[p]
            for q in p:2;gram[p,q,j]=gram[q,p,j]=dot(images[p],images[q]);end
        end
    end
    value=(identity=identity,source=small(S),target=small(T),overlaps=overlaps,image_gram=gram,
        strict_lowering_energy_atol=max(1e-8,10*(S.max_h+T.max_h)),
        boundary_gap=T.E[end]-T.E[end-1],basis_overlap=lf==1 ? T.V'*S.V : zeros(0,0))
    save_checkpoint(path,value);value
end
function export_component(output,e)
    dir=joinpath(output,"exports","L1_to_L$(e.identity.lf)")
    for p in 1:2;matrix_csv(joinpath(dir,"candidate$(p).csv"),e.overlaps[p]);end
    csv(joinpath(dir,"image_gram.csv"),["source_index","p","q","value"],
        ((j,p,q,e.image_gram[p,q,j]) for j in axes(e.image_gram,3) for p in 1:2 for q in 1:2))
    for (side,w) in (("source",e.source),("target",e.target))
        csv(joinpath(dir,side*"_states.csv"),["index","energy","C2"],((i,w.E[i],w.C2[i]) for i in eachindex(w.E)))
    end
    e.identity.lf==1 && matrix_csv(joinpath(dir,"basis_overlap.csv"),e.basis_overlap)
    extra=Dict{String,Any}(string(k)=>v for (k,v) in pairs(e.identity))
    merge!(extra,Dict("source_dim"=>e.source.dim,"target_dim"=>e.target.dim,
        "source_max_h"=>e.source.max_h,"target_max_h"=>e.target.max_h,
        "source_max_c2"=>e.source.max_c2,"target_max_c2"=>e.target.max_c2,
        "source_terminal_gap"=>e.source.E[end]-e.source.E[end-1],
        "target_terminal_gap"=>e.target.E[end]-e.target.E[end-1],
        "strict_lowering_energy_atol"=>e.strict_lowering_energy_atol))
    toml(joinpath(dir,"identity.toml"),extra)
end
function analyze(components,coeff,threshold)
    S=components[1].source
    all(e.source==S for e in components)||error("Components use different source states")
    ceiling=minimum(maximum(e.target.E)-e.strict_lowering_energy_atol for e in components)
    badgap=[e.identity.lf for e in components if e.boundary_gap<=1e-6 && length(e.target.E)<e.target.dim]
    channels=Any[]
    for c in sort(unique(round.(Int,S.C2)))
        allids=findall(x->abs(x-c)<1e-5,S.C2)
        src=filter(i->S.E[i]<ceiling,allids)
        ti=[findall(x->abs(x-c)<1e-5,e.target.C2) for e in components]
        missing=[components[i].identity.lf for i in eachindex(ti) if isempty(ti[i])]
        status=!isempty(badgap) ? "open_target_boundary_cluster" : isempty(src) ? "no_global_guarded_source" : "ready"
        base=(c2=c,source_ids=src,excluded_ids=setdiff(allids,src),global_frontier=ceiling,
            missing_target_l=Int[],globally_guarded_empty_C2_l=missing,open_boundary_l=badgap)
        if status!="ready"
            push!(channels,merge(base,(status=status,result=nothing)));continue
        end
        K2=zeros(length(src),length(src));leaks=Float64[];fractions=Float64[]
        for (a,e) in enumerate(components)
            M=coeff[1]*e.overlaps[1][ti[a],src]+coeff[2]*e.overlaps[2][ti[a],src]
            K=M.*[e.target.E[t]<S.E[s]-e.strict_lowering_energy_atol for t in ti[a],s in src]
            K2 .+= ((2e.identity.lf+1)/3)*(K'*K)
            for (col,j) in enumerate(src)
                exact=dot(coeff,e.image_gram[:,:,j]*coeff);captured=sum(abs2,M[:,col])
                captured<=exact+1e-7*max(1,exact)||error("Capture exceeds full image norm")
                push!(leaks,max(exact-captured,0));exact>1e-14&&push!(fractions,clamp(captured/exact,0,1))
            end
        end
        F=eigen(Hermitian((K2+K2')/2));minimum(F.values)>=-1e-8||error("Negative K2")
        keep=findall(<=(threshold),F.values);Q=F.vectors[:,keep];Es=Float64[];res=Float64[]
        if !isempty(keep)
            H=Diagonal(S.E[src]);D=eigen(Hermitian(Q'*H*Q));Q=Q*D.vectors;Es=D.values
            for j in axes(Q,2);Q[:,j].*=sign(Q[argmax(abs.(Q[:,j])),j]);end
            res=[norm(H*Q[:,j]-Es[j]*Q[:,j]) for j in eachindex(Es)]
        end
        result=(K2=K2,k2_values=F.values,Q=Q,energies=Es,energy_residuals=res,
            closure_margin=ceiling-maximum(S.E[src]),missing_image_norm2_max=maximum(leaks),
            capture_fraction_min=isempty(fractions) ? -1.0 : minimum(fractions))
        push!(channels,merge(base,(status=isempty(keep) ? "no_mode_below_threshold" : "finite_N_KK_candidates",result=result)))
    end
    channels
end
function export_analysis(output,channels,components,cal,coeff)
    S=components[1].source;rows=Any[];raw=Any[]
    for ch in channels
        dir=joinpath(output,"exports","C2_$(ch.c2)")
        toml(joinpath(dir,"status.toml"),Dict("C2"=>ch.c2,"status"=>ch.status,
            "source_indices"=>ch.source_ids,"excluded_source_indices"=>ch.excluded_ids,
            "global_frontier"=>ch.global_frontier,"missing_target_L"=>ch.missing_target_l,
            "open_boundary_L"=>ch.open_boundary_l,"globally_guarded_empty_C2_L"=>ch.globally_guarded_empty_C2_l,
            "empty_C2_rule"=>"zero lowering only when source is below certified full-block target frontier; no completion for absent angular blocks"))
        ch.result===nothing&&continue
        r=ch.result;matrix_csv(joinpath(dir,"K2.csv"),r.K2);matrix_csv(joinpath(dir,"Q.csv"),r.Q)
        csv(joinpath(dir,"k2_values.csv"),["mode","K2"],enumerate(r.k2_values))
        for j in eachindex(r.energies)
            push!(rows,(ch.c2,j,r.energies[j],cal["alpha_current"]*(r.energies[j]-cal["vacuum_energy"]),r.energy_residuals[j],r.closure_margin,r.missing_image_norm2_max,r.capture_fraction_min,ch.status))
        end
        csv(joinpath(dir,"Q_coefficients.csv"),["projected_mode","original_source_index","source_energy","coefficient"],
            ((j,ch.source_ids[i],S.E[ch.source_ids[i]],r.Q[i,j]) for j in axes(r.Q,2) for i in axes(r.Q,1)))
    end
    currents=findall(x->abs(x-3)<1e-5,S.C2);isempty(currents)&&error("Missing current anchor")
    current=currents[argmin(S.E[currents])]
    for i in eachindex(S.E)
        ch=only(filter(x->x.c2==round(Int,S.C2[i]),channels));pos=findfirst(==(i),ch.source_ids)
        available=ch.result!==nothing && pos!==nothing
        k=available ? ch.result.K2[pos,pos] : "unavailable"
        push!(raw,(i,S.E[i],S.C2[i],k,ch.status,i==current ? "lowest_C2_3_current_anchor_tentative_finite_N" : "unassigned"))
    end
    csv(joinpath(output,"raw_source_states.csv"),["index","energy","C2","lowering_K2_diagonal","status","role"],raw)
    csv(joinpath(output,"current_sector_KK_states.csv"),["C2","projected_index","energy","Delta_current_scaled","energy_residual","global_guard_margin","missing_image_norm2_max","capture_fraction_min","status"],rows)
end
function source_tree_sha(root)
    files=String[]
    for (dir,_,names) in walkdir(root)
        append!(files,joinpath(dir,name) for name in names if endswith(name,".jl"))
    end
    sort!(files)
    bytes2hex(sha256(join((relpath(f,root)*":"*sha(f) for f in files),"\n")))
end
function main(args=ARGS)
    length(args)==6||error("usage: current_kk.jl N SOURCE_ROOT TARGET_ROOT SCALAR_OUTPUT OUTPUT THREADS")
    N=parse(Int,args[1]);root=abspath(args[2]);targetroot=abspath(args[3]);scalar=abspath(args[4]);output=abspath(args[5]);nth=parse(Int,args[6])
    nth>0||error("positive threads required");FuzzifiED.NumThreads=nth
    model=checked_checkpoint(joinpath(root,"run.ckpt")).meta
    expected=N==12 ? .9753477137817606 : N==4 ? .9437 : error("Only N12 production and N4 smoke supported")
    model.nm==N&&model.g==expected||error("Fixed N/g identity mismatch")
    compatible(model,checked_checkpoint(joinpath(targetroot,"run.ckpt")).meta)
    sha(joinpath(dirname(pathof(FuzzifiED)),"so3lver","core","comp_operator.jl"))==COMP_SHA||error("Wrong CompOperator")
    N!=12 || model.package_sha=="5f3bfdd93049aa8a07719cef9e4057662182a6053c6b71692ff0e9903bc44d7b"||error("Wrong frozen source package")
    source_tree_sha(dirname(pathof(FuzzifiED)))==model.package_sha||error("Loaded package differs from checkpoint package")
    seg=checked_checkpoint(joinpath(root,"segment_spaces.ckpt"));checked_checkpoint(joinpath(targetroot,"segment_spaces.ckpt"))
    sha(joinpath(root,"segment_spaces.ckpt","payload.jls"))==sha(joinpath(targetroot,"segment_spaces.ckpt","payload.jls"))||error("Different complete segment basis")
    seg.meta.nm==N&&seg.meta.package_sha==model.package_sha||error("Segment identity mismatch")
    calpath=joinpath(scalar,"calibration.toml");cal=TOML.parsefile(calpath)
    cal["N"]==N&&cal["g"]==expected&&cal["R2"]==N||error("Calibration N/g/radius mismatch")
    cal["current_sha"]==sha(joinpath(root,"blocks",key(0,1,1),"eig.ckpt","payload.jls"))||error("Calibration current eigenstates differ")
    N==12&&abs(cal["current_energy"]-18.416864416605975)>1e-6&&error("N12 current energy anchor mismatch")
    scalar_identity=TOML.parsefile(joinpath(scalar,"exports","kk_L0_L1","identity.toml"))
    scalar_identity["N"]==N&&scalar_identity["g"]==expected||error("Scalar edge identity mismatch")
    scalar_identity["generator_sha"]==sha(joinpath(MODDIR,"ZhouGenerator.jl"))||error("Scalar calibration generator differs")
    coeff=Float64.(cal["coefficients"]);length(coeff)==2&&all(isfinite,coeff)||error("Invalid calibration")
    threshold=Float64(cal["threshold"]);threshold>=0&&isfinite(threshold)||error("Invalid threshold")
    missing_l=[l for l in 0:2 if !isdir(joinpath(targetroot,"blocks",key(0,1,l),"eig.ckpt")) || !isdir(joinpath(targetroot,"blocks",key(0,1,l),"result_h.ckpt"))]
    if !isempty(missing_l)
        toml(joinpath(output,"coverage.toml"),Dict("N"=>N,"g"=>expected,
            "status"=>"missing_angular_target_block","missing_target_L"=>missing_l,
            "K2"=>"unavailable; no zero completion"))
        println("CURRENT_KK_UNAVAILABLE missing_target_L=",missing_l);return
    end
    components=Any[]
    for lf in 0:2
        push!(components,component(root,targetroot,output,seg.spaces,N,model,lf,nth));export_component(output,components[end]);GC.gc()
    end
    channels=analyze(components,coeff,threshold)
    final=(schema=SCHEMA,N=N,g=expected,source_sector=(0,1),source_l=1,target_l=(0,1,2),weights=(1/3,1.,5/3),
        coefficients=coeff,threshold=threshold,calibration_sha=sha(calpath),channels=channels,
        component_identities=[e.identity for e in components],source_run_sha=sha(joinpath(root,"run.ckpt","payload.jls")),
        target_run_sha=sha(joinpath(targetroot,"run.ckpt","payload.jls")))
    path=joinpath(output,"summary.ckpt")
    isdir(path) ? (isequal(checked_checkpoint(path),final)||error("Summary changed")) : save_checkpoint(path,final)
    export_analysis(output,channels,components,cal,coeff)
    toml(joinpath(output,"coverage.toml"),Dict("N"=>N,"g"=>expected,"source_sector"=>"s0_s1_L1",
        "source_count"=>length(components[1].source.E),"target_L"=>[0,1,2],"weights"=>[1/3,1.,5/3],
        "calibration_sha"=>sha(calpath),"script_sha"=>sha(@__FILE__),"threshold"=>threshold,
        "physical_selection"=>"SO5 singlet generator; only matching C2 targets; aliases unresolved",
        "window_assumption"=>"contiguous lowest-energy full-block windows; global target frontier and boundary gaps",
        "interpretation"=>"tentative finite-N KK candidates; current anchor alone is not primary certification",
        "parity"=>"not measured; no exchange-to-spacetime inference"))
    println("CURRENT_KK_COMPLETE ",output)
end
abspath(PROGRAM_FILE)==abspath(@__FILE__)&&main()
