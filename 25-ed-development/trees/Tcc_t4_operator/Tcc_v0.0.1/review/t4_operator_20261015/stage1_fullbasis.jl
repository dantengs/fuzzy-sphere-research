#!/usr/bin/env julia
# Independent stage-1 full-Fock check. No Tcc/segment implementation is loaded.
# Usage: julia --project=<FuzzifiED environment> stage1_fullbasis.jl N g OUTDIR
# Options: --nev=64 --max-nev=256 --max-dim=2000000 --max-bytes=8000000000
#          --penalty=10 --tol=1e-12 --cert-tol=2e-7 --threads=1 --gram=true
# g must be supplied explicitly; no tuning value is silently extrapolated.
using FuzzifiED, LinearAlgebra, Printf, TOML, Serialization, SHA

const SX = ComplexF64[0 1;1 0]
const SY = ComplexF64[0 -im;im 0]
const SZ = ComplexF64[1 0;0 -1]
const ID2 = Matrix{ComplexF64}(I,2,2)
const GAMMAS = [kron(ID2,SX),kron(ID2,SZ),kron(SX,SY),kron(SY,SY),kron(SZ,SY)]
const STATE_NAMES = ["vacuum","S","phi","T14","t4_55"]

logmsg(s) = (println(s); flush(stdout))
function options(args)
    length(args)>=3 || error("Usage: stage1_fullbasis.jl N g OUTDIR [--key=value]")
    o=Dict{String,Any}("N"=>parse(Int,args[1]),"g"=>parse(Float64,args[2]),"out"=>abspath(args[3]),
        "nev"=>64,"max-nev"=>256,"max-dim"=>2000000,"max-bytes"=>8_000_000_000,
        "penalty"=>10.0,"tol"=>1e-12,"cert-tol"=>2e-7,"threads"=>1,"gram"=>true)
    for a in args[4:end]
        startswith(a,"--") || error("Bad option $a")
        k,v=split(a[3:end],'=';limit=2); haskey(o,k)||error("Unknown option $k")
        o[k]=o[k] isa Bool ? parse(Bool,v) : o[k] isa Int ? parse(Int,v) : parse(Float64,v)
    end
    4<=o["N"]<=7 || error("This bounded runner supports N=4..7 only")
    o["penalty"]>0 || error("penalty must be positive")
    o
end

function qndiags(N)
    [GetNeQNDiag(4N),GetLz2QNDiag(N,4),
     GetFlavQNDiag(N,4,[1,0,-1,0],1),GetFlavQNDiag(N,4,[0,1,0,-1],2)]
end

# Exact meet-in-the-middle sector count before native allocations.
function sector_count(N,sec)
    charges=[(1,2div(o-1,4)-(N-1),[1,0,-1,0][mod1(o,4)],
              [0,1,0,-1][mod1(o,4)]) for o in 1:4N]
    function counts(inds)
        d=Dict{NTuple{4,Int},Int}()
        for mask in 0:(1<<length(inds))-1
            q=(0,0,0,0)
            for (i,j) in enumerate(inds)
                iszero(mask & (1<<(i-1))) || (q=q.+charges[j])
            end
            d[q]=get(d,q,0)+1
        end
        d
    end
    a=counts(1:2N); b=counts(2N+1:4N); target=Tuple(sec)
    sum(v*get(b,target.-k,0) for (k,v) in a)
end
function checked_basis(N,sec,o)
    d=sector_count(N,sec)
    d<=o["max-dim"] || error("Sector $sec has dimension $d > --max-dim")
    # Basic states, Lin tables, and projected eigenvector/workspace estimate.
    bytes=8d*(4o["max-nev"]+32)+16*(1<<(2N))
    bytes<=o["max-bytes"] || error("Sector $sec workspace estimate $bytes exceeds --max-bytes")
    logmsg("BASIS sector=$sec predicted_dim=$d")
    bs=Basis(Confs(4N,sec,qndiags(N)))
    bs.dim==d || error("Native/deterministic sector count disagreement")
    bs
end

function real_terms(t)
    t=SimplifyTerms(t)
    maximum((abs(imag(x.coeff)) for x in t);init=0.0)<1e-11 || error("Unexpected complex coefficients in a real operator")
    [Term(real(x.coeff),x.cstr) for x in t]
end
function model_terms(N,g)
    # GetPairIntTerms consumes the upper/lower triangular representative of Ω.
    # This is the existing four-flavour convention (i-j==nf/2).
    omega=Float64[i-j==2 ? 1 : 0 for i in 1:4,j in 1:4]
    h=real_terms(GetDenIntTerms(N,4,[1.0])-g*GetPairIntTerms(N,4,[1.0],omega))
    l=real_terms(GetL2Terms(N,4)); c=real_terms(GetC2Terms(N,4,:Sp))
    transverse=[1,3,4,5]
    gens=[(GAMMAS[a]*GAMMAS[b]-GAMMAS[b]*GAMMAS[a])/(2im)
          for a in transverse for b in transverse if a<b]
    k=real_terms(GetC2Terms(N,4,gens))
    # Validate the explicit Γ generator convention against built-in Sp(2).
    allgens=[(GAMMAS[a]*GAMMAS[b]-GAMMAS[b]*GAMMAS[a])/(2im) for a in 1:5 for b in a+1:5]
    err=term_error(c,real_terms(GetC2Terms(N,4,allgens)))
    err<1e-11 || error("SO5 Casimir conventions differ: $err")
    h,l,c,k,err
end
function term_error(a,b)
    da=Dict(Tuple(t.cstr)=>t.coeff for t in SimplifyTerms(a))
    db=Dict(Tuple(t.cstr)=>t.coeff for t in SimplifyTerms(b))
    maximum((abs(get(da,k,0)-get(db,k,0)) for k in union(keys(da),keys(db)));init=0.0)
end
function bounded_mat(bs,t,o;hermitian=true)
    # sym_q=0 for measured operators: their Hermiticity is actually checked.
    a=OpMat(Operator(bs,t;sym_q=hermitian ? 1 : 0))
    bytes=16a.nel+8length(a.colptr)
    bytes<=o["max-bytes"] || error("Sparse matrix stores $bytes bytes > --max-bytes")
    logmsg("MATRIX dim=$(bs.dim) nnz=$(a.nel) bytes=$bytes")
    a
end

function clusters(vals;tol=2e-8)
    isempty(vals)&&return UnitRange{Int}[]
    out=UnitRange{Int}[]; first=1
    for j in 2:length(vals)
        if abs(vals[j]-vals[first])>tol
            push!(out,first:j-1);first=j
        end
    end
    push!(out,first:length(vals));out
end
# Resolve H, SO5, L2, and SO4 within every degeneracy. Thus an expectation value
# accidentally close to a Casimir eigenvalue is never accepted as an identity.
function purify(V,ops,depth=1)
    depth>length(ops)&&return V
    W=ops[depth]*V
    e=eigen(Hermitian((V'*W+W'*V)/2))
    U=V*e.vectors
    hcat([purify(Matrix(U[:,r]),ops,depth+1) for r in clusters(e.values)]...)
end
function labels(V,H,L,C,K)
    [begin
        v=Vector(V[:,j]);v./=norm(v)
        hv=H*v;lv=L*v;cv=C*v;kv=K*v
        e=dot(v,hv);l=dot(v,lv);c=dot(v,cv);k=dot(v,kv)
        (energy=e,l2=l,c2=c,so4=k,h_residual=norm(hv-e*v),
         l2_residual=norm(lv-l*v),c2_residual=norm(cv-c*v),
         so4_residual=norm(kv-k*v),state=v)
    end for j in axes(V,2)]
end
function selected(rows,tol)
    good=sort(filter(r->abs(r.l2)<tol && norm(r.so4)<tol && r.l2_residual<tol &&
        r.so4_residual<tol && r.h_residual<tol && r.c2_residual<tol,rows);by=r->r.energy)
    wanted=[0.,0.,2.,5.,14.]; picks=Int[]
    for (i,c) in enumerate(wanted)
        hits=findall(r->abs(r.c2-c)<tol,good)
        ix=i==2 ? 2 : 1
        length(hits)>=ix || return nothing
        push!(picks,hits[ix])
    end
    good[picks]
end
function write_audit(path,rows)
    open(path,"w") do io
        println(io,"index,energy,L2,C2,SO4,H_residual,L2_residual,C2_residual,SO4_residual")
        for (j,r) in enumerate(sort(rows;by=r->r.energy))
            println(io,join((j,r.energy,r.l2,r.c2,r.so4,r.h_residual,r.l2_residual,r.c2_residual,r.so4_residual),','))
        end
    end
end
function solve_states(bs,h,l,c,k,o)
    H=bounded_mat(bs,h,o);L=bounded_mat(bs,l,o);C=bounded_mat(bs,c,o);K=bounded_mat(bs,k,o)
    P=bounded_mat(bs,real_terms(h+o["penalty"]*(l+k)),o)
    n=min(o["nev"],bs.dim-2)
    while true
        logmsg("SOLVE nev=$n penalty=$(o["penalty"])")
        ee,V=GetEigensystem(P,n;tol=o["tol"],ncv=min(bs.dim,max(3n,n+20)))
        ix=sortperm(real.(ee));ee=real.(ee[ix]);V=V[:,ix]
        # A partial multiplet at the upper ARPACK boundary cannot be purified.
        cutoff=maximum(ee);keep=findall(x->x<cutoff-2e-8,ee)
        isempty(keep)&&error("Empty completed spectral window; increase --nev")
        U=hcat([purify(Matrix(V[:,keep[r]]),[H,C,L,K]) for r in clusters(ee[keep])]...)
        rows=labels(U,H,L,C,K)
        write_audit(joinpath(o["out"],"spectrum_audit.csv"),rows)
        s=selected(rows,o["cert-tol"])
        if s!==nothing
            maxE=maximum(r.energy for r in s)
            maxE<cutoff-2e-8 || error("Selected state reaches incomplete spectral boundary")
            return s,(penalized_cutoff=cutoff,nev=n,so5_terms_count=length(c),
                h_terms_count=length(h),dim=bs.dim,max_selected_energy=maxE)
        end
        n>=min(o["max-nev"],bs.dim-2)&&error("Required certified states missing; see spectrum_audit.csv and raise --max-nev")
        n=min(2n,o["max-nev"],bs.dim-2)
    end
end

# Read only a tiny arithmetic grammar, not eval of arbitrary CSV code.
function coefficient(s)
    m=match(r"^([+-]?)(?:sqrt\((\d+)\)|(\d+))(?:/(\d+))?$",strip(s))
    m===nothing&&error("Unsupported exported coefficient: $s")
    z=m[2]===nothing ? parse(Float64,m[3]) : sqrt(parse(Float64,m[2]))
    (m[1]=="-" ? -z : z)/(m[4]===nothing ? 1.0 : parse(Float64,m[4]))
end
flavors(s)=[parse(Int,string(x)) for x in s]
north_ids(N,a,b)=vcat(4(N-1).+flavors(a),4(N-2).+flavors(b))
cstr(p,ids)=vcat(([p,i] for i in ids)...)
function pole_terms(N)
    t=Term[]
    for line in readlines(joinpath(@__DIR__,"north_operator.csv"))[2:end]
        a,b,c,d,z=split(line,',')
        push!(t,Term(coefficient(z)/(3sqrt(42)),
            vcat(cstr(1,north_ids(N,a,b)),cstr(0,reverse(north_ids(N,c,d))))))
    end
    length(t)==148||error("Expected the 148-term pole export")
    real_terms(t)
end
function canonical(ids)
    length(unique(ids))==length(ids)||return nothing,0.0
    inv=sum(ids[i]>ids[j] for i in eachindex(ids) for j in i+1:length(ids))
    Tuple(sort(ids)),isodd(inv) ? -1.0 : 1.0
end
function north_creators(N)
    out=[Dict{NTuple{4,Int},Float64}() for _ in 1:14]; dims=zeros(Int,14)
    for line in readlines(joinpath(@__DIR__,"north_creators.csv"))[2:end]
        a,d,t,n,z=split(line,',');j=parse(Int,a);dims[j]=parse(Int,d)
        key,sg=canonical(north_ids(N,t,n));out[j][key]=sg*coefficient(z)
    end
    all(abs(sum(abs2,values(d))-1)<1e-12 for d in out)||error("North creators not normalized")
    out,dims
end
function lower_creator(d,N,J,M)
    out=Dict{NTuple{4,Int},Float64}()
    for (ids,z) in d, j in 1:4
        orbital=div(ids[j]-1,4)+1
        orbital==1&&continue
        x=collect(ids);x[j]-=4;key,sg=canonical(x);key===nothing&&continue
        a=z*sg*sqrt((orbital-1)*(N-orbital+1))/sqrt((J+M)*(J-M+1))
        out[key]=get(out,key,0.0)+a
    end
    filter!(p->abs(last(p))>1e-14,out)
end
function weight(ids)
    fa=[mod1(x,4) for x in ids]
    (count(==(1),fa)-count(==(3),fa),count(==(2),fa)-count(==(4),fa))
end
function cluster_gram(bs,V,creators,dims,N,M,o,tag)
    G=zeros(size(V,2),size(V,2)); norms=Float64[]
    # Different weights are orthogonal intermediate sectors. Preserve all cross
    # external-state products within each sector, then sum them before weighting.
    cache=Dict{Tuple{Int,Int},Basis}()
    for (a,d) in enumerate(creators)
        groups=Dict{Tuple{Int,Int},Terms}()
        for (ids,z) in d
            w=weight(ids)
            push!(get!(groups,w,Term[]),Term(z,cstr(0,reverse(ids))))
        end
        g=zeros(size(G))
        for (w,t) in groups
            target=get!(cache,w) do
                checked_basis(N,[2N-4,-2M,-w[1],-w[2]],o)
            end
            target.dim==0&&continue
            A=OpMat(Operator(bs,target,t;red_q=0,sym_q=0))
            16A.nel<=o["max-bytes"]||error("Gram sparse matrix exceeds resource bound")
            Y=A*V;g.+=Y'*Y
        end
        factor=(dims[a]==9 ? 1 : dims[a]==4 ? -6 : 15)/(3sqrt(42))
        G.+=factor*g;push!(norms,norm(g))
        logmsg("GRAM $tag cluster=$a terms=$(length(d)) norm=$(norm(g))")
    end
    G,norms
end
function qg_terms(N)
    rho=[GetDensityObs(N,4,GAMMAS[i];norm_r2=Float64(N)) for i in 1:5]
    obs=zero(SphereObs)
    for (z,i) in zip([-1,4,-1,-1,-1]./sqrt(20),1:5)
        obs+=z*rho[i]*rho[i]
    end
    real_terms(GetComponent(obs,0,0))
end
function write_matrix(path,M)
    open(path,"w") do io
        println(io,"bra,ket,value")
        for i in axes(M,1),j in axes(M,2)
            println(io,join((STATE_NAMES[i],STATE_NAMES[j],M[i,j]),','))
        end
    end
end
function main(args=ARGS)
    o=options(args);N=o["N"];g=o["g"]
    mkpath(o["out"]);FuzzifiED.ElementType=Float64;FuzzifiED.NumThreads=o["threads"]
    FuzzifiED.SilentStd=true;BLAS.set_num_threads(o["threads"])
    logmsg("STAGE1 N=$N g=$g output=$(o["out"]) Julia=$VERSION")
    bs=checked_basis(N,[2N,0,0,0],o)
    h,l,c,k,cgate=model_terms(N,g)
    s,solver=solve_states(bs,h,l,c,k,o)
    V=hcat([r.state for r in s]...)
    O=V'*(bounded_mat(bs,pole_terms(N),o;hermitian=false)*V)
    Q=V'*(bounded_mat(bs,qg_terms(N),o;hermitian=false)*V)
    herm(M)=norm(M-M')/max(norm(M),eps())
    gates=Dict{String,Any}("SO5_generator_terms_error"=>cgate,
        "state_orthogonality"=>norm(V'*V-I),"O_hermiticity"=>herm(O),"QG_hermiticity"=>herm(Q))
    Z4=abs(O[5,1]);ZT=abs(Q[4,1]);min(Z4,ZT)>1e-12||error("Vanishing Z4 or ZT: $Z4 $ZT")
    a4=sign(O[5,1]);aT=sign(Q[4,1])
    cg222=3/sqrt(20);cg224=5/sqrt(42);cg442=7/(6sqrt(5));cg444=20/(9sqrt(42))
    results=Dict{String,Any}("Z4"=>Z4,"ZT"=>ZT,"a4"=>a4,"aT"=>aT,
        "O_lambda444"=>O[5,5]/(Z4*cg444),"O_lambda224"=>O[4,4]/(Z4*cg224),
        "O_lambda442"=>a4*aT*O[5,4]/(Z4*cg442),
        "QG_lambdaTTT"=>Q[4,4]/(ZT*cg222),"QG_lambda224"=>a4*aT*Q[5,4]/(ZT*cg224),
        "QG_lambda442"=>Q[5,5]/(ZT*cg442))
    for (i,name) in enumerate(STATE_NAMES[1:3])
        gates["O_zero_"*name]=O[i,i];gates["O_zero_relative_"*name]=abs(O[i,i])/Z4
    end
    gates["QG_zero_vacuum"]=Q[1,1];gates["QG_zero_S"]=Q[2,2]
    if o["gram"]
        cr,dims=north_creators(N);J=2N-4
        Gpole,np=cluster_gram(bs,V,cr,dims,N,J,o,"pole")
        mid=cr
        for M in J:-1:1
            mid=[lower_creator(d,N,J,M) for d in mid]
        end
        maximum(abs(sum(abs2,values(d))-1) for d in mid)<1e-10||error("M0 creators failed normalization")
        Gzero,nz=cluster_gram(bs,V,mid,dims,N,0,o,"M0")
        write_matrix(joinpath(o["out"],"O_pole_gram.csv"),Gpole)
        write_matrix(joinpath(o["out"],"O_M0_gram.csv"),Gzero)
        gates["pole_terms_vs_gram_absolute"]=norm(O-Gpole)
        gates["pole_terms_vs_gram_relative"]=norm(O-Gpole)/max(norm(O),eps())
        gates["pole_vs_M0_absolute"]=norm(O-Gzero)
        gates["pole_vs_M0_relative"]=norm(O-Gzero)/max(norm(O),eps())
        gates["pole_cluster_gram_norms"]=np;gates["M0_cluster_gram_norms"]=nz
    end
    write_matrix(joinpath(o["out"],"O_pole.csv"),O)
    write_matrix(joinpath(o["out"],"QG.csv"),Q)
    states=Dict(name=>Dict(string(k)=>getproperty(r,k) for k in propertynames(r) if k!=:state)
                for (name,r) in zip(STATE_NAMES,s))
    report=Dict{String,Any}("N"=>N,"g"=>g,"julia"=>string(VERSION),"FuzzifiED_path"=>pathof(FuzzifiED),
        "runner_sha256"=>bytes2hex(sha256(read(@__FILE__))),"solver"=>Dict(string(k)=>v for (k,v) in pairs(solver)),
        "states"=>states,"results"=>results,"gates"=>gates,"options"=>o,
        "phase_convention"=>"vacuum raw; a4 makes <4|O|0> positive; aT makes <T|QG|0> positive",
        "finite_N_note"=>"Microscopic insertion proxies; equality between insertions is measured, not assumed",
        "parity_status"=>"Not assigned: SO4 singlet/C2/L2/H certificates are enforced; physical PH parity remains an independent audit")
    # Save evidence before asserting gates, including when a gate reveals a bug.
    serialize(joinpath(o["out"],"states.jls"),(N=N,g=g,V=V,energies=[r.energy for r in s],names=STATE_NAMES,confs=bs.cfs.conf))
    open(io->TOML.print(io,report),joinpath(o["out"],"stage1_report.toml"),"w")
    @show results gates
    gates["O_hermiticity"]<1e-9&&gates["QG_hermiticity"]<1e-9||error("Hermiticity failed")
    maximum(gates["O_zero_relative_"*x] for x in STATE_NAMES[1:3])<1e-6||error("55 forbidden-zero gate failed")
    if o["gram"]
        gates["pole_terms_vs_gram_relative"]<1e-8||error("Pole CSV/Gram gate failed")
        gates["pole_vs_M0_relative"]<1e-6||error("Pole/M0 rotation gate failed")
    end
    logmsg("STAGE1_COMPLETE N=$N")
end

if abspath(PROGRAM_FILE)==abspath(@__FILE__)
    main()
end
