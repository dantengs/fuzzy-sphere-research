# The production eigensolver sees only assembled target-space Hd and Hp.
# N10 defaults to a bounded basis pilot; full construction needs --full.
include(joinpath(@__DIR__,"../N10_group_theory_20260921/singlet_projector_test.jl"))
include(joinpath(@__DIR__,"../so5_local_exactl_20260921/action.jl"))
using .LocalFactorActions
const P=StructuredCharacters.P
const D=P.D
const Local=P.Local
include("vector_gram.jl")
const SECTORS=Dict(
    :scalar=>(L=0,C=1,X=1,q1=0,q2=0,representation=:singlet,c2=0.,rank=8270),
    :stress=>(L=2,C=1,X=1,q1=0,q2=0,representation=:singlet,c2=0.,rank=38579),
    :descendant=>(L=1,C=-1,X=1,q1=0,q2=0,representation=:singlet,c2=0.,rank=23138),
    :vector=>(L=0,C=-1,X=-1,q1=1,q2=1,representation=:vector,c2=2.,rank=22242))

write_report(out,r)=open(io->TOML.print(io,r),joinpath(out,"report.toml"),"w")

"""Extract an orthonormal range of the exact polynomial projector in batches.
Partial ranges cannot reach H assembly. No dense Casimir or global QR is formed.
Projected Gaussian columns, two block reorthogonalizations, and thin SVD
provide rank revelation only inside the bounded candidate batch.
"""
function extract_range(K,order,target;cap=32,batch=16,seconds_cap=1200.0,out)
    n=K.basis.dim;cap=min(cap,target);W=zeros(n,cap);rank=0;attempted=0
    rng=MersenneTwister(20260922);began=time();projection_seconds=0.0;orth_seconds=0.0
    checks=Dict{String,Any}[];last_saved=0;mkpath(joinpath(out,"basis_chunks"))
    orth_blas=parse(Int,get(ENV,"TARGET_ORTH_BLAS_THREADS","8"))
    while rank<cap && time()-began<seconds_cap
        count=min(batch,cap-rank);Y=randn(rng,n,count);Z=similar(Y)
        projection_seconds+=@elapsed for j=1:count
            project!(view(Z,:,j),K,view(Y,:,j),order;record=false)
        end
        copyto!(Y,Z)
        attempted+=count;take=0
        orth_seconds+=@elapsed begin
            saved_blas=BLAS.get_num_threads();BLAS.set_num_threads(orth_blas)
            try
            if rank>0
                previous=view(W,:,1:rank)
                for _=1:2;Y .-= previous*(previous'*Y);end
            end
            f=svd!(Y;full=false)
            accepted=findall(>(1e-9),f.S)
            isempty(accepted) && error("No independent projected candidates before theoretical rank reached")
            take=min(length(accepted),cap-rank)
            W[:,rank+1:rank+take].=f.U[:,accepted[1:take]]
            finally
                BLAS.set_num_threads(saved_blas)
            end
        end
        rootmax=0.0;idemmax=0.0
        for j=rank+1:rank+take
            w=view(W,:,j);StructuredCharacters.lift!(K.source,K.basis,w)
            mul!(K.image,K.root,K.source);rootmax=max(rootmax,norm(K.image))
            # Every column has a physical uncompressed root witness. The
            # additional projector-idempotency check is sampled once per batch.
            if j==rank+1
                project!(view(Z,:,1),K,w,order;record=false)
                idemmax=max(idemmax,norm(view(Z,:,1)-w))
            end
        end
        rootmax<2e-8 && idemmax<2e-8 || error("Extracted range failed physical root/projector check")
        rank+=take
        push!(checks,Dict("rank"=>rank,"root_max"=>rootmax,"projector_idempotency_max"=>idemmax,"seconds"=>time()-began))
        if rank-last_saved>=256 || rank==cap
            path=joinpath(out,"basis_chunks","columns_$(last_saved+1)_$(rank).jls")
            ispath(path) && error("Refusing to overwrite basis checkpoint")
            serialize(path,(columns=last_saved+1:rank,W=copy(view(W,:,last_saved+1:rank)),source_dimension=n,
                target_rank=target,N=K.basis.report["N"],L=K.basis.report["L"],
                root_factor_sha256=get(K.basis.report,"factor_sha256","small_test_generated")))
            last_saved=rank
            open(joinpath(out,"basis_progress.toml"),"w") do io
                TOML.print(io,Dict("rank_checkpointed"=>rank,"target_rank"=>target,"complete"=>rank==target,"checks"=>checks))
            end
        end
        println("BASIS_BATCH rank=$rank cap=$cap target=$target elapsed=$(time()-began)");flush(stdout)
    end
    Q=rank==cap ? W : copy(view(W,:,1:rank))
    # Blockwise full Gram check avoids an additional rank-by-rank Gram matrix.
    orth2=0.0
    saved_blas=BLAS.get_num_threads();BLAS.set_num_threads(orth_blas)
    try
    for firstcol=1:batch:rank
        cols=firstcol:min(rank,firstcol+batch-1);G=Q'*view(Q,:,cols)
        for (j,c) in enumerate(cols);G[c,j]-=1;end
        orth2+=sum(abs2,G)
    end
    finally;BLAS.set_num_threads(saved_blas);end
    orth=sqrt(orth2);orth<2e-8 || error("Extracted columns are not orthonormal")
    complete=rank==target
    report=Dict{String,Any}("status"=>complete ? "PASS_COMPLETE_TARGET_BASIS" : "PASS_BOUNDED_TARGET_BASIS_PILOT",
        "N"=>K.basis.report["N"],"L"=>K.basis.report["L"],"rank"=>rank,"target_rank"=>target,
        "C"=>K.basis.report["C"],"X"=>K.basis.report["X"],"orth_BLAS_threads"=>orth_blas,
        "source_dimension"=>n,"independent_basis_constructed"=>complete,"partial_independent_columns_constructed"=>rank,
        "Hamiltonian_constructed"=>false,"cap"=>cap,"batch"=>batch,"attempted_columns"=>attempted,
        "W_bytes"=>sizeof(Q),"full_W_bytes"=>8n*target,"full_Hd_Hp_bytes"=>16target^2,
        "projection_seconds"=>projection_seconds,"orthogonalization_seconds"=>orth_seconds,
        "elapsed_seconds"=>time()-began,"orthogonality_frobenius"=>orth,"checks"=>checks,
        "maxrss_bytes"=>Sys.maxrss(),"scope"=>complete ? "Complete target rank equals independent character multiplicity; all basis columns checked against remaining root" : "Partial independent singlet columns only; H assembly and physical eigensolve prohibited",
        "projection_only_full_estimate_seconds"=>projection_seconds*target/max(attempted,1),
        "estimate_scope"=>"Projection-only linear extrapolation; excludes growing orthogonalization, H factor assembly, full Hd/Hp reduction and solve")
    serialize(joinpath(out,"basis.jls"),(W=Q,report=report))
    write_report(out,report);Q,report
end

"""Compress existing physical H factors in the saved local highest-weight Q.
Group keys determine the mapping; saved file iteration order is never assumed.
"""
function h_factors(source,Q,b)
    lookup=Dict((g.k13,g.k24)=>i for (i,g) in enumerate(b.groups))
    mapping=[get(lookup,(g.cluster13_key,g.cluster24_key),0) for g in source.groups]
    groups=[(range=g.offset+1:g.offset+g.dimension,dim13=g.dim13,dim24=g.dim24) for g in b.groups]
    cache=Dict{Tuple{NTuple{3,Int},NTuple{3,Int},UInt},Matrix{Float64}}()
    factor(R,ko,ki)=get!(()->Q[ko]'*R*Q[ki],cache,(ko,ki,objectid(R)))
    function transform(tasks)
        result=D.BlockTask[]
        for t in tasks
            oi=mapping[t.out_group];ii=mapping[t.in_group];oi*ii==0 && continue
            o=b.groups[oi];i=b.groups[ii]
            push!(result,D.BlockTask(oi,ii,t.coefficient,factor(t.R13,o.k13,i.k13),factor(t.R24,o.k24,i.k24)))
        end
        result
    end
    (groups=groups,dim=length(b.owner),hden_tasks=transform(source.hden_tasks),
        hpair_base_tasks=transform(source.hpair_base_tasks),transfer_forward_tasks=transform(source.transfer_forward_tasks))
end

function raw_lift!(raw,source,Q,b,x)
    localx=zeros(length(b.owner));StructuredCharacters.lift!(localx,b,x);fill!(raw,0)
    lookup=Dict((g.cluster13_key,g.cluster24_key)=>g for g in source.groups)
    for g in b.groups
        og=lookup[(g.k13,g.k24)]
        X=reshape(view(localx,g.offset+1:g.offset+g.dimension),g.dim24,g.dim13)
        Y=Q[g.k24]*X*Q[g.k13]'
        for (ci,r,c) in og.placements
            ch=source.channels[ci];nr=D.m24(ch);nc=D.m13(ch)
            view(raw,ch.offset+1:ch.offset+nr*nc).=vec(view(Y,r+1:r+nr,c+1:c+nc))
        end
    end
    raw
end

function assemble_component(A,b,W;batch=16)
    n,r=size(W);H=zeros(r,r);localx=zeros(length(b.owner));localy=similar(localx)
    Z=zeros(n,min(batch,r));restored=similar(localx);character_leak2=0.0;target_leak2=0.0
    for firstcol=1:batch:r
        cols=firstcol:min(r,firstcol+batch-1);Y=view(Z,:,1:length(cols))
        for (k,j) in enumerate(cols)
            StructuredCharacters.lift!(localx,b,view(W,:,j));mul!(localy,A,localx)
            StructuredCharacters.restrict!(view(Y,:,k),b,localy)
            StructuredCharacters.lift!(restored,b,view(Y,:,k));character_leak2+=sum(abs2,restored-localy)
        end
        saved_blas=BLAS.get_num_threads();BLAS.set_num_threads(parse(Int,get(ENV,"TARGET_ORTH_BLAS_THREADS","8")))
        try
            mul!(view(H,:,cols),W',Y);mul!(Y,W,view(H,:,cols),-1.,1.)
        finally;BLAS.set_num_threads(saved_blas);end
        target_leak2+=sum(abs2,Y)
    end
    checks=Dict("character_leakage_frobenius"=>sqrt(character_leak2),"target_leakage_frobenius"=>sqrt(target_leak2),
        "hermiticity_frobenius"=>norm(H-H'))
    maximum(values(checks))<2e-8 || error("Physical target component failed: $checks")
    H.=(H+H')/2;ishermitian(H) || error("Exported component is not Hermitian")
    H,checks
end

function finish_target(out,W,report,b,Q,source;coupling=-0.8904,factors=nothing)
    report["independent_basis_constructed"] || error("Refusing H assembly on incomplete target basis")
    size(W,2)==report["target_rank"] || error("Basis/theory rank mismatch")
    report["coupling"]=coupling
    report["complete_target_basis"]=true;report["component_validation_passed"]=false
    chars=(C=b.report["C"],X1=source.q1==0 ? 1 : nothing,X2=source.q2==0 ? 1 : nothing,X=b.report["X"])
    U=D.compact_isometry(source;chars...)
    serialize(joinpath(out,"source_coordinates.jls"),(model="dqcp",N=source.N,two_L=source.two_L,
        q1=source.q1,q2=source.q2,dim=source.dim,channels=source.channels,groups=source.groups,U=U))
    serialize(joinpath(out,"lift_payload.jls"),(basis=b,Q=Q,metadata=report))
    t=time();factors===nothing && (factors=h_factors(source,Q,b))
    Ad=LocalFactorAction(factors,0.;component=:density);Ap=LocalFactorAction(factors,0.;component=:pair)
    Hd,dc=assemble_component(Ad,b,W);Hp,pc=assemble_component(Ap,b,W)
    report["Hd_checks"]=dc;report["Hp_checks"]=pc;report["Hamiltonian_constructed"]=true
    report["H_assembly_seconds"]=time()-t
    println("TARGET_COMPONENTS_ASSEMBLED rank=$(size(W,2)) seconds=$(report["H_assembly_seconds"])");flush(stdout)
    # These probes check leakage discarded by the two local-Q compressions.
    # Small-N tests exhaust every target column; N10 uses two reproducible probes.
    rng=MersenneTwister(20260923);r=size(W,2)
    probes=source.N<=6 ? Matrix{Float64}(I,r,r) : randn(rng,r,2)
    for j in axes(probes,2);view(probes,:,j)./=norm(view(probes,:,j));end
    rawprobe=zeros(source.dim);rawimage=similar(rawprobe);rawexpected=similar(rawprobe)
    component_witness=Dict{String,Any}()
    for (name,h,weights) in (("Hd",Hd,(1.,0.)),("Hp",Hp,(0.,1.)))
        original=D.BlockAction(source,weights...;parallel=true);errors=Float64[]
        for j in axes(probes,2)
            v=view(probes,:,j);raw_lift!(rawprobe,source,Q,b,W*v)
            abs(norm(rawprobe)-1)<2e-8 || error("Component probe lift lost normalization")
            mul!(rawimage,original,rawprobe);raw_lift!(rawexpected,source,Q,b,W*(h*v))
            push!(errors,norm(rawimage-rawexpected))
        end
        maximum(errors)<2e-8 || error("Original-space $name agreement failed")
        component_witness[name]=errors
    end
    report["original_exactL_component_witness"]=component_witness
    report["original_component_witness_scope"]=source.N<=6 ? "all target basis columns" : "two deterministic normalized Gaussian target probes; not an exhaustive component leakage bound"
    report["component_validation_passed"]=true
    serialize(joinpath(out,"reduced.jls"),(W=W,Hd=Hd,Hp=Hp,metadata=report))
    H=Hermitian(Hd+coupling*Hp);n=size(H,1)
    if n<=10
        e=eigen(H);E=e.values;V=e.vectors;method="dense_tiny_target"
    else
        if !isdefined(@__MODULE__,:ReducedArpackSolver)
            include(joinpath(@__DIR__,"../so5_exactl_reduction_20260921/arpack_adapter.jl"))
        end
        states=Base.invokelatest(ReducedArpackSolver.lowest_arpack,H;nev=min(8,n-2),tol=1e-10,atol=2e-8,ncv=min(n,80))
        E=states.E;V=states.V;method="ARPACK_assembled_target_only"
        report["ARPACK"]=Dict(string(k)=>(v isa Symbol ? string(v) : v) for (k,v) in pairs(states.info))
    end
    # Independent original exact-L H witness, never called by ARPACK.
    raw=zeros(source.dim);rawout=similar(raw);fullH=D.BlockAction(source,1.,coupling;parallel=true);residuals=Float64[];norm_errors=Float64[]
    for j in axes(V,2)
        raw_lift!(raw,source,Q,b,W*view(V,:,j));push!(norm_errors,abs(norm(raw)-1))
        last(norm_errors)<2e-8 || error("Original exact-L lift lost normalization")
        mul!(rawout,fullH,raw)
        push!(residuals,norm(rawout-E[j]*raw))
    end
    maximum(residuals)<2e-8 || error("Original exact-L H residual failed")
    report["energies"]=E;report["solver"]=method;report["original_exactL_H_residuals"]=residuals
    report["original_exactL_lift_norm_errors"]=norm_errors
    report["status"]="PASS_COMPLETE_TARGET_ASSEMBLY_AND_SOLVE";report["maxrss_bytes"]=Sys.maxrss()
    serialize(joinpath(out,"states.jls"),(E=E,V=V,metadata=report));write_report(out,report)
    report
end

function n10(data,out;sector=:scalar,full=false,cap=32)
    mkpath(out);BLAS.set_num_threads(parse(Int,get(ENV,"TARGET_BLAS_THREADS","1")))
    config=SECTORS[sector];name="$(config.representation)_L$(config.L)"
    fp=joinpath(data,"root_factors","root_factors_$name.jls")
    bp=joinpath(data,"characters_basis","characters_$name.jls");b=deserialize(bp)
    b.report["factor_sha256"]==bytes2hex(open(sha256,fp)) || error("Root factor identity mismatch")
    b.report["N"]==10 && b.report["L"]==config.L && b.report["C"]==config.C && b.report["X"]==config.X || error("Wrong sector")
    branchpath=joinpath(@__DIR__,"../N10_group_theory_20260921/local_branching.json")
    rows=config.representation==:singlet ? singlet_spectrum(branchpath,config.L,config.C) : vector_branching(branchpath)
    sum(r["multiplicity"] for r in rows)==b.dim || error("Branching/source mismatch")
    target=only(r["multiplicity"] for r in rows if r["casimir"]==config.c2)
    target==config.rank || error("Target multiplicity contract mismatch")
    order=sort!(unique([Float64(r["casimir"]-config.c2) for r in rows if r["casimir"]!=config.c2]);rev=true)
    tp=joinpath(data,"coefficients","tower.jls");qp=joinpath(data,"coefficients","coefficients.jls")
    b.report["tower_sha256"]==bytes2hex(open(sha256,tp)) || error("Tower identity mismatch")
    b.report["Q_sha256"]==bytes2hex(open(sha256,qp)) || error("Local coefficients identity mismatch")
    tower=deserialize(tp);coeff=deserialize(qp)
    K=config.representation==:singlet ? SingletGram(b,load_root_factors(fp)) : WeightedVectorGram(deserialize(fp),b,coeff,tower)
    character_leakage(K,randn(MersenneTwister(7),b.dim))
    source=nothing;Q=nothing;factors=nothing;preflight=Dict{String,Any}()
    if full
        tp=joinpath(data,"coefficients","tower.jls");qp=joinpath(data,"coefficients","coefficients.jls")
        b.report["tower_sha256"]==bytes2hex(open(sha256,tp)) || error("Tower identity mismatch")
        b.report["Q_sha256"]==bytes2hex(open(sha256,qp)) || error("Local coefficients identity mismatch")
        Q=coeff.Q;t=time()
        println("FULL_PREFLIGHT_SOURCE_START");flush(stdout)
        source=D.build_sector(10;two_L=2config.L,q1=config.q1,q2=config.q2,tower)
        preflight["source_build_seconds"]=time()-t;t=time();factors=h_factors(source,Q,b)
        preflight["local_H_factor_build_seconds"]=time()-t
        preflight["source_dimension"]=source.dim;preflight["source_summarysize_bytes"]=Base.summarysize(source)
        preflight["local_factor_summarysize_bytes"]=Base.summarysize(factors)
        x=randn(MersenneTwister(21),length(b.owner));x/=norm(x);y=similar(x)
        for component in (:density,:pair)
            A=LocalFactorAction(factors,0.;component);mul!(y,A,x)
            preflight[string(component)*"_warm_action_seconds"]=(@elapsed for _=1:3;mul!(y,A,x);end)/3
        end
        preflight["maxrss_bytes"]=Sys.maxrss()
        open(io->TOML.print(io,preflight),joinpath(out,"preflight.toml"),"w")
        println("FULL_PREFLIGHT_DONE ",preflight);flush(stdout)
    end
    W,report=extract_range(K,order,target;cap=full ? target : cap,
        seconds_cap=full ? parse(Float64,get(ENV,"TARGET_BASIS_SECONDS","5400")) : 1200.,out)
    merge!(report,Dict("sector"=>string(sector),"q1"=>config.q1,"q2"=>config.q2,"C2"=>config.c2,
        "group_factor_sha256"=>b.report["factor_sha256"],"local_Q_sha256"=>b.report["Q_sha256"],
        "group_tower_sha256"=>b.report["tower_sha256"],"preflight"=>preflight,
        "root_factor_path"=>abspath(fp),"character_basis_path"=>abspath(bp),
        "local_Q_path"=>abspath(qp),"group_tower_path"=>abspath(tp)))
    write_report(out,report)
    if full
        report["independent_basis_constructed"] || error("Full basis budget exhausted; validated partial checkpoints retained")
        finish_target(out,W,report,b,Q,source;coupling=-0.9437,factors)
    end
    report
end

if abspath(PROGRAM_FILE)==(@__FILE__)
    length(ARGS)>=2 || error("Usage: pipeline.jl DATA OUTPUT [--full | CAP] [scalar|stress|descendant|vector]")
    n10(ARGS[1],ARGS[2];full="--full" in ARGS,cap=length(ARGS)>=3 && ARGS[3]!="--full" ? parse(Int,ARGS[3]) : 32,
        sector=length(ARGS)>=4 ? Symbol(ARGS[4]) : :scalar)
end
