#!/usr/bin/env julia
# Stage 1b: same physics as stage1_fullbasis.jl, extended to N=8,9 by exact Z2 reductions.
#   julia --project=<FuzzifiED env> stage1b_reduced.jl N g OUTDIR [--key=value]
# Reductions (all commute with H, L2, SO5/SO4 Casimirs, Q_G and the symmetrised O):
#   R_y(pi) (m -> -m), flavour perms (13)(24) = sigma_x(x)1 and (12)(34) = 1(x)sigma_x (SO(4) pi-rotations fixing the
#   Gamma^2 axis up to sign; zonal even-rank tensors are invariant), particle-hole with flavour pairing 1<->3, 2<->4 and
#   signs (+,+,-,-) (stage-0 PH, which leaves the north-pole O invariant).
# O_sym = (O_{M=J} + O_{M=-J})/2: equal L=0 matrix elements to the pole operator (Schur), invariant under R_y.
# phi lies in another PH/flavour sector, so vvt is not recomputed here (use Tcc / stage1 values).
# Options: --sector=auto|s1,s2,s3,s4  --scan=false --nev=64 --max-nev=256 --max-dim=4000000 --max-bytes=300000000000
#          --penalty=10 --tol=1e-12 --cert-tol=2e-7 --threads=1 --window-c2=0,5,14
using FuzzifiED, LinearAlgebra, Printf, TOML, Serialization, SHA
const SX = ComplexF64[0 1;1 0]; const SY = ComplexF64[0 -im;im 0]; const SZ = ComplexF64[1 0;0 -1]
const ID2 = Matrix{ComplexF64}(I,2,2)
const GAMMAS = [kron(ID2,SX),kron(ID2,SZ),kron(SX,SY),kron(SY,SY),kron(SZ,SY)]
const NAMES = ["vacuum","S","T14","t4_55"]
logmsg(s) = (println(s); flush(stdout))
function options(args)
    o=Dict{String,Any}("N"=>parse(Int,args[1]),"g"=>parse(Float64,args[2]),"out"=>abspath(args[3]),
        "nev"=>64,"max-nev"=>256,"max-dim"=>4_000_000,"max-bytes"=>300_000_000_000,"penalty"=>10.0,"tol"=>1e-12,
        "cert-tol"=>2e-7,"threads"=>1,"sector"=>"auto","scan"=>false,"window-c2"=>"0,5,14")
    for a in args[4:end]
        k,v=split(a[3:end],'=';limit=2); haskey(o,k)||error("Unknown option $k")
        o[k]=o[k] isa Bool ? parse(Bool,v) : o[k] isa Int ? parse(Int,v) : o[k] isa Float64 ? parse(Float64,v) : String(v)
    end
    4<=o["N"]<=9 || error("N=4..9 only"); o
end
qndiags(N)=[GetNeQNDiag(4N),GetLz2QNDiag(N,4),GetFlavQNDiag(N,4,[1,0,-1,0],1),GetFlavQNDiag(N,4,[0,1,0,-1],2)]
qnoffds(N)=[GetRotyQNOffd(N,4),GetFlavPermQNOffd(N,4,[3,4,1,2]),GetFlavPermQNOffd(N,4,[2,1,4,3]),
            GetParityQNOffd(N,4,[3,4,1,2],[1,1,-1,-1])]
function real_terms(t)
    t=SimplifyTerms(t)
    maximum((abs(imag(x.coeff)) for x in t);init=0.0)<1e-11 || error("complex coefficients")
    [Term(real(x.coeff),x.cstr) for x in t]
end
function model_terms(N,g)
    omega=Float64[i-j==2 ? 1 : 0 for i in 1:4,j in 1:4]
    h=real_terms(GetDenIntTerms(N,4,[1.0])-g*GetPairIntTerms(N,4,[1.0],omega))
    l=real_terms(GetL2Terms(N,4)); c=real_terms(GetC2Terms(N,4,:Sp))
    tr=[1,3,4,5]; gens=[(GAMMAS[a]*GAMMAS[b]-GAMMAS[b]*GAMMAS[a])/(2im) for a in tr for b in tr if a<b]
    h,l,c,real_terms(GetC2Terms(N,4,gens))
end
function bmat(bs,t,o,tag)
    a=OpMat(Operator(bs,t;sym_q=1)); bytes=16a.nel+8length(a.colptr)
    bytes<=o["max-bytes"]||error("$tag sparse matrix $bytes bytes > max-bytes")
    logmsg(@sprintf("MATRIX %s dim=%d nnz=%d GB=%.2f maxrss_GB=%.1f",tag,bs.dim,a.nel,bytes/1e9,Sys.maxrss()/1e9)); a
end
function clusters(v;tol=2e-8)
    out=UnitRange{Int}[]; f=1
    for j in 2:length(v); abs(v[j]-v[f])>tol && (push!(out,f:j-1); f=j); end
    push!(out,f:length(v)); out
end
function purify(V,ops,d=1)
    d>length(ops)&&return V
    W=ops[d]*V; e=eigen(Hermitian((V'*W+W'*V)/2)); U=V*e.vectors
    hcat([purify(Matrix(U[:,r]),ops,d+1) for r in clusters(e.values)]...)
end
function labels(V,H,L,C,K)
    [begin v=Vector(V[:,j]); v./=norm(v); hv=H*v; lv=L*v; cv=C*v; kv=K*v
        e=dot(v,hv); l=dot(v,lv); c=dot(v,cv); k=dot(v,kv)
        (energy=e,l2=l,c2=c,so4=k,h_residual=norm(hv-e*v),l2_residual=norm(lv-l*v),c2_residual=norm(cv-c*v),
         so4_residual=norm(kv-k*v),state=v) end for j in axes(V,2)]
end
good(rows,tol)=sort(filter(r->abs(r.l2)<tol&&abs(r.so4)<tol&&r.l2_residual<tol&&r.so4_residual<tol&&
                     r.h_residual<tol&&r.c2_residual<tol,rows);by=r->r.energy)
function selected(rows,tol)
    g=good(rows,tol); picks=Int[]
    for (c,ix) in ((0.,1),(0.,2),(5.,1),(14.,1))
        hits=findall(r->abs(r.c2-c)<tol,g); length(hits)>=ix||return nothing; push!(picks,hits[ix])
    end
    g[picks]
end
basis(N,secf)=Basis(Confs(4N,[2N,0,0,0],qndiags(N)),secf,qnoffds(N))
# --------- O from the stage-0 creators ---------
function coefficient(s)
    m=match(r"^([+-]?)(?:sqrt\((\d+)\)|(\d+))(?:/(\d+))?$",strip(s)); m===nothing&&error("coef $s")
    z=m[2]===nothing ? parse(Float64,m[3]) : sqrt(parse(Float64,m[2])); (m[1]=="-" ? -z : z)/(m[4]===nothing ? 1.0 : parse(Float64,m[4]))
end
flav(s)=[parse(Int,string(x)) for x in s]
north_ids(N,a,b)=vcat(4(N-1).+flav(a),4(N-2).+flav(b))
cstr(p,ids)=vcat(([p,i] for i in ids)...)
function canonical(ids)
    length(unique(ids))==length(ids)||return nothing,0.0
    inv=sum(ids[i]>ids[j] for i in eachindex(ids) for j in i+1:length(ids)); Tuple(sort(ids)),isodd(inv) ? -1.0 : 1.0
end
function north_creators(N)
    out=[Dict{NTuple{4,Int},Float64}() for _ in 1:14]; dims=zeros(Int,14)
    for line in readlines(joinpath(@__DIR__,"north_creators.csv"))[2:end]
        a,d,t,n,z=split(line,','); j=parse(Int,a); dims[j]=parse(Int,d)
        key,sg=canonical(north_ids(N,t,n)); out[j][key]=sg*coefficient(z)
    end
    out,dims
end
function lower_creator(d,N,J,M)
    out=Dict{NTuple{4,Int},Float64}()
    for (ids,z) in d, j in 1:4
        orb=div(ids[j]-1,4)+1; orb==1&&continue
        x=collect(ids); x[j]-=4; key,sg=canonical(x); key===nothing&&continue
        out[key]=get(out,key,0.0)+z*sg*sqrt((orb-1)*(N-orb+1))/sqrt((J+M)*(J-M+1))
    end
    filter!(p->abs(last(p))>1e-14,out)
end
function O_terms(cr,dims)
    t=Term[]
    for (a,d) in enumerate(cr)
        ga=(dims[a]==9 ? 1 : dims[a]==4 ? -6 : 15)/(3sqrt(42))
        for (i1,z1) in d, (i2,z2) in d
            push!(t,Term(ga*z1*z2,vcat(cstr(1,collect(i1)),cstr(0,reverse(collect(i2))))))
        end
    end
    real_terms(t)
end
function pole_terms(N)
    t=Term[]
    for line in readlines(joinpath(@__DIR__,"north_operator.csv"))[2:end]
        a,b,c,d,z=split(line,',')
        push!(t,Term(coefficient(z)/(3sqrt(42)),vcat(cstr(1,north_ids(N,a,b)),cstr(0,reverse(north_ids(N,c,d))))))
    end
    real_terms(t)
end
function term_error(a,b)
    da=Dict(Tuple(t.cstr)=>t.coeff for t in SimplifyTerms(a)); db=Dict(Tuple(t.cstr)=>t.coeff for t in SimplifyTerms(b))
    maximum((abs(get(da,k,0)-get(db,k,0)) for k in union(keys(da),keys(db)));init=0.0)
end
function osym_terms(N)
    cr,dims=north_creators(N); J=2N-4
    oj=O_terms(cr,dims); err=term_error(oj,pole_terms(N))   # creators reproduce the 148-term pole export
    mid=cr; for M in J:-1:-J+1; mid=[lower_creator(d,N,J,M) for d in mid]; end
    maximum(abs(sum(abs2,values(d))-1) for d in mid)<1e-10||error("south creators not normalised")
    real_terms(0.5*(oj+O_terms(mid,dims))),err
end
function qg_terms(N)
    rho=[GetDensityObs(N,4,GAMMAS[i];norm_r2=Float64(N)) for i in 1:5]; obs=zero(SphereObs)
    for (z,i) in zip([-1,4,-1,-1,-1]./sqrt(20),1:5); obs+=z*rho[i]*rho[i]; end
    real_terms(GetComponent(obs,0,0))
end
# --------- sector scan: lowest penalised level per Z2 sector ---------
function scan(N,o,h,l,k)
    res=Dict{String,Any}()
    for s in Iterators.product((1,-1),(1,-1),(1,-1),(1,-1))
        secf=collect(s); bs=basis(N,secf); bs.dim<4&&continue
        P=OpMat(Operator(bs,real_terms(h+o["penalty"]*(l+k));sym_q=1))
        ee,_=GetEigensystem(P,min(4,bs.dim-2);tol=1e-10); e=minimum(real.(ee))
        res[join(secf,",")]=[bs.dim,e]; logmsg(@sprintf("SCAN sector=%s dim=%d E0=%.12f",join(secf,","),bs.dim,e))
    end
    ok=[k for k in keys(res) if res[k][2]>1e-6]  # empty/inconsistent Z2 sectors return E=0
    best=argmin(k->res[k][2],ok); logmsg("SCAN_BEST $best"); res,best
end
function main(args=ARGS)
    o=options(args); N=o["N"]; g=o["g"]; mkpath(o["out"]); t0=time()
    FuzzifiED.ElementType=Float64; FuzzifiED.NumThreads=o["threads"]; FuzzifiED.SilentStd=true; BLAS.set_num_threads(o["threads"])
    logmsg("STAGE1B N=$N g=$g out=$(o["out"]) threads=$(o["threads"])")
    h,l,c,k=model_terms(N,g)
    scanres=nothing; sector=o["sector"]
    if o["scan"] || sector=="auto"; scanres,sector=scan(N,o,h,l,k); end
    secf=parse.(Int,split(sector,',')); bs=basis(N,secf); bs.dim<=o["max-dim"]||error("dim $(bs.dim) > max-dim")
    logmsg("BASIS sector=$sector dim=$(bs.dim)")
    P=bmat(bs,real_terms(h+o["penalty"]*(l+k)),o,"P")
    n=min(o["nev"],bs.dim-2); local s, rows, cutoff
    H=bmat(bs,h,o,"H"); L=bmat(bs,l,o,"L2"); C=bmat(bs,c,o,"C2"); K=bmat(bs,k,o,"SO4")
    while true
        logmsg("SOLVE nev=$n"); ee,V=GetEigensystem(P,n;tol=o["tol"],ncv=min(bs.dim,max(3n,n+20)))
        ix=sortperm(real.(ee)); ee=real.(ee[ix]); V=V[:,ix]; cutoff=maximum(ee); keep=findall(x->x<cutoff-2e-8,ee)
        U=hcat([purify(Matrix(V[:,keep[r]]),[H,C,L,K]) for r in clusters(ee[keep])]...)
        rows=labels(U,H,L,C,K); s=selected(rows,o["cert-tol"])
        s!==nothing&&maximum(r.energy for r in s)<cutoff-2e-8&&break
        n>=min(o["max-nev"],bs.dim-2)&&error("certified states missing; raise --max-nev"); n=min(2n,o["max-nev"],bs.dim-2)
    end
    P=nothing; GC.gc()
    open(joinpath(o["out"],"spectrum_audit.csv"),"w") do io
        println(io,"index,energy,L2,C2,SO4,H_residual,L2_residual,C2_residual,SO4_residual")
        for (j,r) in enumerate(sort(rows;by=r->r.energy)); println(io,join((j,r.energy,r.l2,r.c2,r.so4,r.h_residual,r.l2_residual,r.c2_residual,r.so4_residual),',')); end
    end
    ot,poleerr=osym_terms(N); qt=qg_terms(N)
    Om=OpMat(Operator(bs,ot;sym_q=0)); Qm=OpMat(Operator(bs,qt;sym_q=0))
    logmsg(@sprintf("OPS O_terms=%d nnz=%d Q_terms=%d nnz=%d pole_export_err=%.2e",length(ot),Om.nel,length(qt),Qm.nel,poleerr))
    V=hcat([r.state for r in s]...); O=V'*(Om*V); Q=V'*(Qm*V)
    wc=parse.(Float64,split(o["window-c2"],',')); gw=filter(r->any(abs(r.c2-c)<o["cert-tol"] for c in wc),good(rows,o["cert-tol"]))
    W=hcat([r.state for r in gw]...); OW=W'*(Om*W); QW=W'*(Qm*W)
    herm(M)=norm(M-M')/max(norm(M),eps())
    Z4=abs(O[4,1]); ZT=abs(Q[3,1]); a4=sign(O[4,1]); aT=sign(Q[3,1])
    cg222=3/sqrt(20); cg224=5/sqrt(42); cg442=7/(6sqrt(5)); cg444=20/(9sqrt(42))
    res=Dict{String,Any}("Z4"=>Z4,"ZT"=>ZT,"a4"=>a4,"aT"=>aT,"O_lambda444"=>O[4,4]/(Z4*cg444),"O_lambda224"=>O[3,3]/(Z4*cg224),
        "O_lambda442"=>a4*aT*O[4,3]/(Z4*cg442),"QG_lambdaTTT"=>Q[3,3]/(ZT*cg222),"QG_lambda224"=>a4*aT*Q[4,3]/(ZT*cg224),
        "QG_lambda442"=>Q[4,4]/(ZT*cg442))
    gates=Dict{String,Any}("O_hermiticity"=>herm(O),"QG_hermiticity"=>herm(Q),"state_orthogonality"=>norm(V'*V-I),
        "O_zero_relative_vacuum"=>abs(O[1,1])/Z4,"O_zero_relative_S"=>abs(O[2,2])/Z4,"QG_zero_vacuum"=>Q[1,1],"QG_zero_S"=>Q[2,2],
        "pole_export_vs_creators"=>poleerr,"window_O_hermiticity"=>herm(OW))
    open(joinpath(o["out"],"window_matrices.csv"),"w") do io
        println(io,"i,j,E_i,C2_i,E_j,C2_j,O,Q")
        for i in eachindex(gw), j in eachindex(gw)
            println(io,join((i,j,gw[i].energy,round(gw[i].c2;digits=6),gw[j].energy,round(gw[j].c2;digits=6),OW[i,j],QW[i,j]),','))
        end
    end
    states=Dict(nm=>Dict(string(kk)=>getproperty(r,kk) for kk in propertynames(r) if kk!=:state) for (nm,r) in zip(NAMES,s))
    rep=Dict{String,Any}("N"=>N,"g"=>g,"sector"=>sector,"dim"=>bs.dim,"nev"=>n,"cutoff"=>cutoff,"results"=>res,"gates"=>gates,
        "states"=>states,"seconds"=>time()-t0,"maxrss_GB"=>Sys.maxrss()/1e9,"runner_sha256"=>bytes2hex(sha256(read(@__FILE__))),
        "FuzzifiED"=>pathof(FuzzifiED),"scan"=>scanres===nothing ? Dict{String,Any}() : scanres,
        "note"=>"phi not in this sector; vvt from Tcc/stage1. O = (O_J+O_-J)/2")
    open(io->TOML.print(io,rep),joinpath(o["out"],"stage1b_report.toml"),"w")
    serialize(joinpath(o["out"],"states.jls"),(N=N,g=g,sector=secf,V=V,names=NAMES))
    @show res gates
    (gates["O_hermiticity"]<1e-9&&gates["QG_hermiticity"]<1e-9)||error("hermiticity gate")
    max(gates["O_zero_relative_vacuum"],gates["O_zero_relative_S"])<1e-6||error("55 zero gate")
    poleerr<1e-12||error("creator O differs from pole export")
    logmsg(@sprintf("STAGE1B_COMPLETE N=%d seconds=%.0f maxrss_GB=%.1f",N,time()-t0,Sys.maxrss()/1e9))
end
abspath(PROGRAM_FILE)==abspath(@__FILE__)&&main()
