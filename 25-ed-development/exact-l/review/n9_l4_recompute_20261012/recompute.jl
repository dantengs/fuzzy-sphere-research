include(joinpath(ARGS[1],"src","Tcc.jl"))
using .Tcc, FuzzifiED, FuzzifiED.SO3lver, LinearAlgebra, SHA, TOML, Printf

function pkg_sha()
    root=dirname(pathof(FuzzifiED))
    fs=sort([joinpath(d,n) for (d,_,ns) in walkdir(root) for n in ns if endswith(n,".jl")])
    bytes2hex(sha256(join((replace(relpath(f,root),'\\'=>'/')*":"*open(io->bytes2hex(sha256(io)),f) for f in fs),"\n")))
end

function fresh_window(H,cp,a,b,k,seed;workers,tol)
    sectors=if a==b
        perm,sgn=Tcc.exchange_map(cp)
        [(s,Tcc.ExchangeSector(perm,sgn,s)) for s in (1,-1)]
    else
        [(0,nothing)]
    end
    E=Float64[];P=Int[];cv=Int[];dimvec=Int[];vs=Vector{Float64}[];dims=Dict{Int,Int}()
    for (s,x) in sectors
        n=x===nothing ? cp.dim : length(x);dims[s]=n;n==0 && continue
        wanted=min(k,n)
        f=x===nothing ? (v->*(H,v;num_th=workers)) : Tcc.reduced_action(H,x;num_th=workers)
        e,v,info=Tcc.lowest(f,n,wanted,seed+7(s+1);tol)
        length(e)==length(v)==wanted && info.converged>=wanted || error("unconverged sector $s")
        for j in eachindex(e)
            push!(E,e[j]);push!(P,s);push!(cv,info.converged);push!(dimvec,n)
            push!(vs,x===nothing ? v[j] : Tcc.sector_expand!(zeros(cp.dim),x,v[j]))
        end
    end
    order=sortperm(E)
    (energy=E[order],parity=P[order],vectors=reduce(hcat,vs[order]),converged=cv[order],sector_dim=dimvec[order],sector_dims=dims)
end

function checked_attempt(H,cp,a,b,k,seed,cfg,identity,stage,out,key)
    id=bytes2hex(sha256(repr((identity,key,k,seed))))
    path=joinpath(out,"attempts",key,"k$(k)_seed$(seed).ckpt")
    if isdir(path)
        r=Tcc._checked_load(path);r.identity==id || error("attempt identity differs")
        println("REUSE_OWN_FRESH_ATTEMPT $key k=$k seed=$seed");return r.window
    end
    w=Tcc.stage!(stage,"fresh_$(key)_k$(k)_seed$(seed)";detail="D=$(cp.dim)") do
        fresh_window(H,cp,a,b,k,seed;workers=cfg["workers"],tol=cfg["tol"])
    end
    Tcc._atomic_save(path,(identity=id,origin="fresh_unfiltered_SR_no_old_vectors",window=w))
    w
end

function polish_and_check(w,H,C,cp,a,b,cfg,stage,label)
    E=copy(w.energy);V=copy(w.vectors);P=copy(w.parity);workers=cfg["workers"]
    all(isfinite,E) && all(isfinite,V) || error("nonfinite eigensystem $label")
    _,raw_rc=Tcc.post_c(C,V;workers,chunk=16)
    Tcc.stage!(stage,"C2_H_resolve_$label";detail="pre_rc=$(maximum(raw_rc;init=0.))") do
        Tcc.resolve_c2!(E,V,P,C;workers,H)
    end
    order=sortperm(E);E=E[order];V=V[:,order];P=P[order];cv=w.converged[order]
    rh=Tcc.post_h(H,V,E;workers,chunk=16);c2,rc=Tcc.post_c(C,V;workers,chunk=16)
    orth=norm(V'*V-I);nerr=maximum(abs(norm(view(V,:,j))-1) for j in axes(V,2))
    xres=0.0
    if a==b
        perm,sgn=Tcc.exchange_map(cp)
        for j in axes(V,2)
            q=0.0
            @inbounds for i in axes(V,1);q+=(sgn[i]*V[perm[i],j]-P[j]*V[i,j])^2;end
            xres=max(xres,sqrt(q))
        end
    end
    all(isfinite,c2) && all(isfinite,rh) && all(isfinite,rc) || error("nonfinite diagnostics $label")
    maximum(rh;init=0.)<=1e-6 && maximum(rc;init=0.)<=1e-6 && orth<=1e-6 && nerr<=1e-6 && xres<=1e-6 ||
        error("H/C2/norm/orthogonality/exchange gate $label: $(maximum(rh)) $(maximum(rc)) $orth $nerr $xres")
    maximum(abs.(c2-round.(c2));init=0.)<=1e-5 || error("unresolved Casimir $label")
    fr=Tcc.window_frontier(E,P,w.sector_dims;guard=cfg["guard"])
    summary=Dict{String,Any}("max_raw_C2_residual"=>maximum(raw_rc;init=0.),"max_H_residual"=>maximum(rh;init=0.),
        "max_C2_residual"=>maximum(rc;init=0.),"orthogonality"=>orth,"max_norm_error"=>nerr,"exchange_residual"=>xres)
    (energy=E,vectors=V,parity=P,c2=c2,rh=rh,rc=rc,frontier=fr,sector_dims=w.sector_dims,converged=cv,summary=summary)
end

function reference_check(w,key,ref)
    isempty(ref) && return Dict{String,Any}("status"=>"not_applicable_smoke")
    lines=readlines(ref);heads=split(lines[1],'\t');column(name)=findfirst(==(name),heads)
    m=match(r"s(\d)_s(\d)_L(\d)",key);a,b,L=parse.(Int,m.captures)
    old=[split(l,'\t') for l in lines[2:end] if (x=split(l,'\t');parse(Int,x[column("sA")])==a && parse(Int,x[column("sB")])==b && parse(Int,x[column("L")])==L)]
    isempty(old) && error("missing original reference block $key")
    maxdiff=0.0;matched=0
    for s in unique(w.parity)
        ov=sort([x for x in old if parse(Int,x[column("X")])==s];by=x->parse(Float64,x[column("energy")]))
        used=falses(length(w.energy))
        for x in ov
            E=parse(Float64,x[column("energy")]);c=round(Int,parse(Float64,x[column("C2")]))
            ids=[i for i in eachindex(w.energy) if !used[i] && w.parity[i]==s && round(Int,w.c2[i])==c && abs(w.energy[i]-E)<=1e-7]
            isempty(ids) && error("missing old L4 energy/C2/parity $key E=$E C2=$c")
            i=ids[argmin(abs.(w.energy[ids].-E))];used[i]=true;maxdiff=max(maxdiff,abs(w.energy[i]-E));matched+=1
        end
    end
    matched==length(old) || error("old reference mapping count $key")
    Dict{String,Any}("status"=>"PASS_old_energy_C2_exchange_counts_not_wavefunction_gauge", "old_rows"=>matched,"max_energy_difference"=>maxdiff)
end

function block_run(H,C,cp,a,b,k0,cfg,identity,stage,out,key,basis_sha)
    if cp.dim==0
        return Dict{String,Any}("status"=>"empty_block","states"=>0)
    end
    Ecut=cfg["E0"]+cfg["delta_cut"]/cfg["alpha"]
    k=k0
    while true
        w0=checked_attempt(H,cp,a,b,k,71231+100a+10b,cfg,identity,stage,out,key)
        p=polish_and_check(w0,H,C,cp,a,b,cfg,stage,key*"_primary")
        if p.frontier<=Ecut+cfg["guard"]
            k>=cfg["max_nev"] && error("incomplete source window at cap $key")
            println("WINDOW_GROW $key k=$k post_polish_frontier=$(p.frontier) cutoff=$Ecut")
            k=min(cfg["max_nev"],k+16);w0=nothing;p=nothing;GC.gc(true);continue
        end
        w1=checked_attempt(H,cp,a,b,k,99871+100a+10b,cfg,identity,stage,out,key)
        q=polish_and_check(w1,H,C,cp,a,b,cfg,stage,key*"_independent")
        q.frontier>Ecut+cfg["guard"] || error("independent window not closed $key")
        de=0.0;sv=1.0
        for s in keys(p.sector_dims)
            ip=findall(==(s),p.parity);iq=findall(==(s),q.parity)
            length(ip)==length(iq) || error("independent count mismatch $key")
            isempty(ip) && continue
            de=max(de,maximum(abs.(p.energy[ip]-q.energy[iq])))
            sv=min(sv,minimum(svdvals(q.vectors[:,iq]'*p.vectors[:,ip])))
            sort(round.(Int,p.c2[ip]))==sort(round.(Int,q.c2[iq])) || error("independent C2 counts $key")
        end
        de<=1e-7 && sv>=1-1e-5 || error("independent full-prefix mismatch $key $de $sv")
        reference=reference_check(p,key,get(cfg,"reference_tsv",""))
        producer=(identity=identity,N=cfg["N"],g=cfg["g"],basis_sha=basis_sha,key=key,requested_per_sector=k,
            source_solver_tolerance=cfg["tol"],independent_seed=99871+100a+10b,
            source_C2_resolution="same_exchange_C2_then_H_Ritz",independent_energy_difference=de,independent_subspace_minimum=sv)
        dest=joinpath(out,"blocks",key);mkpath(dirname(dest));mkpath(joinpath(out,"staging"))
        pending=mktempdir(joinpath(out,"staging");prefix=key*"-")
        rows=[(energy=p.energy[i],L=4,sa=a,sb=b,x=p.parity[i],c2=p.c2[i],rc=p.rc[i],rh=p.rh[i],
            norm=norm(view(p.vectors,:,i)),converged=p.converged[i],sector_dim=p.sector_dims[p.parity[i]]) for i in eachindex(p.energy)]
        eig=(key=key,N=cfg["N"],g=cfg["g"],dim=cp.dim,energy=p.energy,parity=p.parity,
            converged=p.converged,sector_dim=[p.sector_dims[x] for x in p.parity],
            rh=p.rh,vectors=p.vectors,basis_sha=basis_sha,producer=producer)
        Tcc._atomic_save(joinpath(pending,"eig.ckpt"),eig)
        Tcc._atomic_save(joinpath(pending,"result.ckpt"),(key=key,dim=cp.dim,rows=rows,producer=producer))
        rec=merge(p.summary,Dict{String,Any}("status"=>"PASS","states"=>length(p.energy),"requested_per_sector"=>k,
            "frontier"=>p.frontier,"required_energy_cut"=>Ecut,"independent_energy_difference"=>de,
            "independent_subspace_minimum"=>sv,"independent_max_H_residual"=>q.summary["max_H_residual"],
            "independent_max_C2_residual"=>q.summary["max_C2_residual"],"old_reference"=>reference,
            "payload_sha"=>strip(read(joinpath(pending,"eig.ckpt","sha256.txt"),String))))
        open(io->TOML.print(io,rec),joinpath(pending,"block_receipt.toml"),"w")
        mv(pending,dest) # publish eig, result and acceptance together; old data never overwritten
        println("L4_BLOCK_PASS $key states=$(length(p.energy)) maxH=$(p.summary["max_H_residual"]) maxC2=$(p.summary["max_C2_residual"]) sv=$sv");flush(stdout)
        return rec
    end
end

function main(code,profile)
    cfg=TOML.parsefile(profile);out=cfg["out"];mkpath(out);FuzzifiED.SilentStd=true
    Threads.nthreads()==cfg["workers"] || error("wrong Julia pool")
    FuzzifiED.NumThreads=8;BLAS.set_num_threads(16)
    core=Tcc.tree_digest(code);core==cfg["core_sha"] || error("core SHA changed")
    package=pkg_sha();package=="673810c166db112aa57c4ec0f28ed744c65745e77154b250f960d494371db3f1" || error("physical library SHA differs")
    stage=Tcc.Stage(joinpath(out,"stages.tsv"))
    segment=get(cfg,"segment_checkpoint","")
    basis=if isempty(segment)
        f=joinpath(out,"segment_spaces.ckpt")
        isdir(f) || Tcc._atomic_save(f,(spaces=Tcc.build_segment_spaces(cfg["N"]),))
        (spaces=Tcc._checked_load(f).spaces,sha=strip(read(joinpath(f,"sha256.txt"),String)))
    else
        Tcc.load_segment_spaces(segment)
    end
    isempty(get(cfg,"basis_sha","")) || basis.sha==cfg["basis_sha"] || error("wrong segment basis")
    reference=get(cfg,"reference_tsv","")
    reference_sha=isempty(reference) ? "none" : Tcc.file_digest(reference)
    if cfg["N"]==9
        Set((b["sA"],b["sB"]) for b in cfg["blocks"])==Set((a,b) for a in 0:2 for b in a:2) && length(cfg["blocks"])==6 || error("N9 requires all six pairs")
        isfile(reference) && length(readlines(reference))==1742 || error("N9 requires the complete 1741-row reference")
    end
    identity=(N=cfg["N"],g=cfg["g"],basis_sha=basis.sha,core_sha=core,driver_sha=Tcc.file_digest(@__FILE__),
        package_sha=package,julia=string(VERSION),tol=cfg["tol"],E0=cfg["E0"],alpha=cfg["alpha"],delta_cut=cfg["delta_cut"],guard=cfg["guard"],
        max_nev=cfg["max_nev"],requests=Tuple((b["sA"],b["sB"],b["nev"]) for b in cfg["blocks"]),
        reference_sha=reference_sha,profile_sha=Tcc.file_digest(profile))
    manifest=Dict{String,Any}("status"=>"RUNNING","N"=>cfg["N"],"g"=>cfg["g"],"basis_sha"=>basis.sha,
        "core_tag"=>"Tcc_v0.1.15","core_sha"=>core,"driver_sha"=>identity.driver_sha,"physical_library_sha"=>package,
        "profile_sha"=>Tcc.file_digest(profile),"reference_sha"=>reference_sha,
        "scope"=>"fresh L4 source spectrum; no KK/OPE update", "blocks"=>Dict{String,Any}())
    save()=open(io->TOML.print(io,manifest),joinpath(out,"acceptance.toml"),"w")
    save();tpl=Tcc.hamiltonian_template(cfg["N"])
    lib=Tcc.SegLibrary(builder=:tiled,tile_width=64,workers=cfg["workers"],opmat_threads=8)
    for bcfg in cfg["blocks"]
        a=bcfg["sA"];b=bcfg["sB"];key="s$(a)_s$(b)_L4";dest=joinpath(out,"blocks",key,"result.ckpt")
        if isdir(dest)
            e=Tcc._checked_load(dest);e.producer.identity==identity || error("old producer mismatch")
            rec=TOML.parsefile(joinpath(dirname(dest),"block_receipt.toml"));rec["status"]=="PASS" || error("block not accepted")
            ep=joinpath(dirname(dest),"eig.ckpt","payload.jls")
            rec["payload_sha"]==open(io->bytes2hex(sha256(io)),ep) || error("accepted eig SHA mismatch")
            manifest["blocks"][key]=rec;save();continue
        end
        ss=[basis.spaces[a+1],basis.spaces[b+1]]
        sH,fH=Tcc.segops_shared!(lib,ss,tpl.template);sC,fC=Tcc.segops_shared!(lib,ss,tpl.c2)
        cp=BuildCompSpace(ss,[2cfg["N"],0,0],8)
        H=Tcc.absorb!(Tcc.set_g!(BuildCompOperator(cp,tpl.template,sH;num_th=cfg["workers"]),tpl,cfg["g"]),fH)
        C=Tcc.absorb!(BuildCompOperator(cp,tpl.c2,sC;num_th=cfg["workers"]),fC)
        manifest["blocks"][key]=block_run(H,C,cp,a,b,bcfg["nev"],cfg,identity,stage,out,key,basis.sha)
        save();H=nothing;C=nothing;cp=nothing;sH=nothing;sC=nothing
        for s in unique((a,b));Tcc.release!(lib,basis.spaces[s+1]);end
        GC.gc(true)
    end
    all(v["status"] in ("PASS","empty_block") for v in values(manifest["blocks"])) || error("incomplete run")
    rows=Tcc.run_rows(out)
    if cfg["N"]==9
        length(manifest["blocks"])==6 && length(rows)>=1741 || error("incomplete N9 L4 census")
        sum(v["old_reference"]["old_rows"] for v in values(manifest["blocks"]))==1741 || error("incomplete old spectrum mapping")
    end
    open(joinpath(out,"summary.tsv"),"w") do io
        println(io,"sA\tsB\tL\tX\tindex\tenergy\tdelta\tC2\tH_res\tC2_res")
        for (a,b) in unique([(r.sa,r.sb) for r in rows])
            v=sort([r for r in rows if r.sa==a && r.sb==b];by=r->r.energy)
            for (i,r) in enumerate(v)
                println(io,join((a,b,4,r.x,i,r.energy,cfg["alpha"]*(r.energy-cfg["E0"]),r.c2,r.rh,r.rc),'\t'))
            end
        end
    end
    manifest["status"]="PASS_L4_source_numerical_acceptance";manifest["states"]=length(rows)
    manifest["peak_rss_gib"]=Sys.maxrss()/2^30;save()
    println("L4_ALL_PASS N=$(cfg["N"]) states=$(length(rows))");flush(stdout)
end
main(ARGS[1],ARGS[2])
