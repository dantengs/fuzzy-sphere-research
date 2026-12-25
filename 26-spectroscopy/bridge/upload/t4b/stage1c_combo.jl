#!/usr/bin/env julia
# Stage 1c (from stage1b_reduced.jl): several cluster 55 insertions for descendant-free combinations.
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
        "cert-tol"=>2e-7,"threads"=>1,"sector"=>"auto","scan"=>false,"window-c2"=>"0,5,14","nosym"=>false,"need14"=>3)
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
basis(N,secf;nosym=false)=nosym ? Basis(Confs(4N,[2N,0,0,0],qndiags(N))) : Basis(Confs(4N,[2N,0,0,0],qndiags(N)),secf,qnoffds(N))
# --------- O from the stage-0 creators ---------
function coefficient(s)
    m=match(r"^([+-]?)(?:sqrt\((\d+)\)|(\d+))(?:/(\d+))?$",strip(s)); m===nothing&&error("coef $s")
    z=m[2]===nothing ? parse(Float64,m[3]) : sqrt(parse(Float64,m[2])); (m[1]=="-" ? -z : z)/(m[4]===nothing ? 1.0 : parse(Float64,m[4]))
end
flav(s)=[parse(Int,string(x)) for x in s]
north_ids(N,a,b;i=0,j=1)=vcat(4(N-1-i).+flav(a),4(N-1-j).+flav(b))
cstr(p,ids)=vcat(([p,i] for i in ids)...)
function canonical(ids)
    length(unique(ids))==length(ids)||return nothing,0.0
    inv=sum(ids[i]>ids[j] for i in eachindex(ids) for j in i+1:length(ids)); Tuple(sort(ids)),isodd(inv) ? -1.0 : 1.0
end
function north_creators(N;i=0,j=1)
    out=[Dict{NTuple{4,Int},Float64}() for _ in 1:14]; dims=zeros(Int,14)
    for line in readlines(joinpath(@__DIR__,"north_creators.csv"))[2:end]
        a,d,t,n,z=split(line,','); jj=parse(Int,a); dims[jj]=parse(Int,d)
        key,sg=canonical(north_ids(N,t,n;i,j)); out[jj][key]=sg*coefficient(z)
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
# mirror m -> -m (R_y(pi)); every cluster term has an even number of operators on each orbital, so the
# R_y phases (-1)^(m+s) cancel and the operator order is unchanged.
mirror_terms(t,N)=[Term(x.coeff,[k%2==1 ? x.cstr[k] : 4(N-1-div(x.cstr[k]-1,4))+mod1(x.cstr[k],4) for k in eachindex(x.cstr)]) for x in t]
function orbital_parity_ok(t)
    all(begin c=Dict{Int,Int}(); for k in 2:2:length(x.cstr); o=div(x.cstr[k]-1,4); c[o]=get(c,o,0)+1; end; all(iseven,values(c)) end for x in t)
end
function cluster_sym(N,i,j)
    cr,dims=north_creators(N;i,j); t=O_terms(cr,dims); orbital_parity_ok(t)||error("odd orbital occupation in cluster ($i,$j)")
    real_terms(0.5*(t+mirror_terms(t,N)))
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
    logmsg("STAGE1C N=$N g=$g out=$(o["out"]) threads=$(o["threads"])")
    h,l,c,k=model_terms(N,g)
    scanres=nothing; sector=o["sector"]
    if o["scan"] || sector=="auto"; scanres,sector=scan(N,o,h,l,k); end
    secf=parse.(Int,split(sector,',')); bs=basis(N,secf;nosym=o["nosym"]); bs.dim<=o["max-dim"]||error("dim $(bs.dim) > max-dim")
    logmsg("BASIS sector=$sector dim=$(bs.dim)")
    P=bmat(bs,real_terms(h+o["penalty"]*(l+k)),o,"P")
    n=min(o["nev"],bs.dim-2); local s, rows, cutoff
    H=bmat(bs,h,o,"H"); L=bmat(bs,l,o,"L2"); C=bmat(bs,c,o,"C2"); K=bmat(bs,k,o,"SO4")
    while true
        logmsg("SOLVE nev=$n"); ee,V=GetEigensystem(P,n;tol=o["tol"],ncv=min(bs.dim,max(3n,n+20)))
        ix=sortperm(real.(ee)); ee=real.(ee[ix]); V=V[:,ix]; cutoff=maximum(ee); keep=findall(x->x<cutoff-2e-8,ee)
        U=hcat([purify(Matrix(V[:,keep[r]]),[H,C,L,K]) for r in clusters(ee[keep])]...)
        rows=labels(U,H,L,C,K); s=selected(rows,o["cert-tol"])
        n14=count(r->abs(r.c2-14)<o["cert-tol"],good(rows,o["cert-tol"]))
        logmsg("WINDOW certified C2=14 states: $n14 (need $(o["need14"]))")
        s!==nothing&&n14>=o["need14"]&&maximum(r.energy for r in s)<cutoff-2e-8&&break
        n>=min(o["max-nev"],bs.dim-2)&&error("certified states missing; raise --max-nev"); n=min(2n,o["max-nev"],bs.dim-2)
    end
    P=nothing; GC.gc()
    open(joinpath(o["out"],"spectrum_audit.csv"),"w") do io
        println(io,"index,energy,L2,C2,SO4,H_residual,L2_residual,C2_residual,SO4_residual")
        for (j,r) in enumerate(sort(rows;by=r->r.energy)); println(io,join((j,r.energy,r.l2,r.c2,r.so4,r.h_residual,r.l2_residual,r.c2_residual,r.so4_residual),',')); end
    end
    ot,poleerr=osym_terms(N); qt=qg_terms(N)
    pairs=[(0,1),(0,2),(1,2)]; opsT=Dict("O01_lowered"=>ot,"Q"=>qt)
    for (i,j) in pairs; opsT["O$(i)$(j)"]=cluster_sym(N,i,j); end
    V=hcat([r.state for r in s]...)
    wc=parse.(Float64,split(o["window-c2"],',')); gw=filter(r->any(abs(r.c2-c)<o["cert-tol"] for c in wc),good(rows,o["cert-tol"]))
    W=hcat([r.state for r in gw]...)
    herm(M)=norm(M-M')/max(norm(M),eps())
    WM=Dict{String,Matrix{Float64}}(); gates=Dict{String,Any}("state_orthogonality"=>norm(W'*W-I),"pole_export_vs_creators"=>poleerr)
    for (nm,t) in opsT
        A=OpMat(Operator(bs,t;sym_q=0)); M=W'*(A*W); WM[nm]=M; gates["herm_"*nm]=herm(M)
        logmsg(@sprintf("OP %s terms=%d nnz=%d herm=%.1e",nm,length(t),A.nel,herm(M))); A=nothing; GC.gc()
    end
    gates["O01_mirror_vs_lowered"]=norm(WM["O01"]-WM["O01_lowered"])/norm(WM["O01"])
    iv=findfirst(r->abs(r.c2)<o["cert-tol"],gw)
    for nm in keys(WM); nm=="Q"&&continue
        i4=findfirst(r->abs(r.c2-14)<o["cert-tol"],gw); z=abs(WM[nm][i4,iv])
        for (k,r) in enumerate(gw); abs(r.c2)<o["cert-tol"]&&(gates["zero_rel_$(nm)_$(k)"]=abs(WM[nm][k,k])/z); end
    end
    open(joinpath(o["out"],"window_states.csv"),"w") do io
        println(io,"k,energy,C2,L2,SO4,h_residual")
        for (k,r) in enumerate(gw); println(io,join((k,r.energy,r.c2,r.l2,r.so4,r.h_residual),',')); end
    end
    open(joinpath(o["out"],"window_ops.csv"),"w") do io
        println(io,"op,i,j,value")
        for (nm,M) in WM, i in axes(M,1), j in axes(M,2); println(io,join((nm,i,j,M[i,j]),',')); end
    end
    res=Dict{String,Any}("n_window"=>length(gw))
    states=Dict(nm=>Dict(string(kk)=>getproperty(r,kk) for kk in propertynames(r) if kk!=:state) for (nm,r) in zip(NAMES,s))
    rep=Dict{String,Any}("N"=>N,"g"=>g,"sector"=>sector,"dim"=>bs.dim,"nev"=>n,"cutoff"=>cutoff,"results"=>res,"gates"=>gates,
        "states"=>states,"seconds"=>time()-t0,"maxrss_GB"=>Sys.maxrss()/1e9,"runner_sha256"=>bytes2hex(sha256(read(@__FILE__))),
        "FuzzifiED"=>pathof(FuzzifiED),"scan"=>scanres===nothing ? Dict{String,Any}() : scanres,
        "note"=>"stage1c: cluster insertions O_ij (pairs at s-i,s-j; N/S symmetrised) + Q over the certified window")
    open(io->TOML.print(io,rep),joinpath(o["out"],"stage1c_report.toml"),"w")
    
    @show gates
    maximum(v for (k,v) in gates if startswith(k,"herm_"))<1e-9||error("hermiticity gate")
    maximum(v for (k,v) in gates if startswith(k,"zero_rel_"))<1e-6||error("55 zero gate")
    gates["O01_mirror_vs_lowered"]<1e-9||error("mirror/lowered O01 differ")
    logmsg(@sprintf("STAGE1C_COMPLETE N=%d seconds=%.0f maxrss_GB=%.1f",N,time()-t0,Sys.maxrss()/1e9))
end
abspath(PROGRAM_FILE)==abspath(@__FILE__)&&main()
