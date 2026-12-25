#!/usr/bin/env julia

# Cache-only higher OPE amplitudes for VV, ST, SV, TV and SS.  TT is handled
# by the two dedicated Cartesian-component workers.

using Serialization
using LinearAlgebra
using Printf

function parse_args(args)
    d=Dict{String,String}()
    for a in args
        p=split(a,'=';limit=2);length(p)==2&&startswith(p[1],"--")||error("use --name=value");d[p[1][3:end]]=p[2]
    end
    for k in ("nm","zero-plus","zero-minus","v-plus","v-minus","source-root","output");haskey(d,k)||error("missing --$k");end
    (nm=parse(Int,d["nm"]),zp=abspath(d["zero-plus"]),zm=abspath(d["zero-minus"]),
     vp=abspath(d["v-plus"]),vm=abspath(d["v-minus"]),root=abspath(d["source-root"]),out=abspath(d["output"]))
end
const OPT=parse_args(ARGS)
include(joinpath(OPT.root,"dqcp_k_projection","dqcp_k_projection.jl"))
include(joinpath(OPT.root,"dqcp_analysis","vst_blind_comparison","external_ope","n10_microscopic_operators.jl"))

spin(x)=hasproperty(x,:ell) ? Int(x.ell) : Int(round((sqrt(1+4Float64(x.l2))-1)/2))
function labels(p)
    s=p.sector;s isa Tuple ? Int.(collect(s)) : Int.(collect(Tuple(values(s))))
end
function basis(p)
    l=labels(p);b=if length(l)==5
        Basis(Confs(4OPT.nm,[2OPT.nm,0,0,0],dqcp_qnd(OPT.nm)),l,dqcp_qnf(OPT.nm))
    elseif length(l)==3
        Basis(Confs(4OPT.nm,[2OPT.nm,0,1,1],dqcp_qnd(OPT.nm)),l,dqcp_qnf(OPT.nm)[[1,4,5]])
    else error("sector-label arity") end
    b.dim==p.basis_dim||error("basis/cache dimension mismatch");b
end
function groups(levels,l,c2;tol=2e-8)
    a=[x for x in levels if spin(x)==l&&abs(Float64(x.c2)-c2)<=5e-7];sort!(a;by=x->Float64(x.energy));g=Vector{Vector{eltype(a)}}()
    for x in a
        if isempty(g)||abs(Float64(x.energy)-Float64(first(last(g)).energy))>tol;push!(g,[x]);else push!(last(g),x);end
    end
    g
end
function canonical(g,image)
    q=reduce(hcat,(ComplexF64.(x.state) for x in g));c=q'*image;n=norm(c);n>1e-13||error("zero canonical projection");q*c/n,n
end

function internal_projectors()
    h5=Matrix{ComplexF64}[]
    for a in 1:4,b in a+1:5
        h=zeros(ComplexF64,5,5);h[a,b]=-im/sqrt(2);h[b,a]=im/sqrt(2);push!(h5,h)
    end
    tb=Matrix{ComplexF64}[]
    for i in 1:4,j in i+1:5;q=zeros(ComplexF64,5,5);q[i,j]=q[j,i]=inv(sqrt(2));push!(tb,q);end
    for k in 1:4
        q=zeros(ComplexF64,5,5);for i in 1:k;q[i,i]=inv(sqrt(k*(k+1)));end;q[k+1,k+1]=-k/sqrt(k*(k+1));push!(tb,q)
    end
    h14=Matrix{ComplexF64}[]
    for h in h5
        r=zeros(ComplexF64,14,14)
        for j in 1:14
            y=h*tb[j]+tb[j]*transpose(h);for i in 1:14;r[i,j]=tr(tb[i]'*y);end
        end
        push!(h14,r)
    end
    function decomp(ha,hb)
        ia=Matrix{ComplexF64}(I,size(first(ha),1),size(first(ha),1));ib=Matrix{ComplexF64}(I,size(first(hb),1),size(first(hb),1))
        c=zeros(ComplexF64,size(ia,1)*size(ib,1),size(ia,1)*size(ib,1))
        for (a,b) in zip(ha,hb);t=kron(a,ib)+kron(ia,b);c .+= t*t;end
        eigen(Hermitian(c))
    end
    d55=decomp(h5,h5);d145=decomp(h14,h5)
    v=ComplexF64[0,0,im/sqrt(2),1/sqrt(2),0]
    g=Diagonal(ComplexF64[-1,4,-1,-1,-1]./sqrt(20))|>Matrix;gc=ComplexF64[tr(q'*g) for q in tb]
    function norms(d,p,vals)
        Dict(c2=>norm(d.vectors[:,findall(x->abs(x-c2)<2e-8,d.values)]'*p) for c2 in vals)
    end
    vv=norms(d55,kron(conj(v),v),(0.0,3.0,5.0));tv=norms(d145,kron(gc,v),(2.0,6.0,8.0))
    vv,tv
end
function csv_escape(x);s=string(x);occursin(r"[,\"\n]",s) ? "\""*replace(s,"\""=>"\"\"")*"\"" : s;end
function write_csv(path,rows)
    n=propertynames(first(rows));mkpath(dirname(path));open(path,"w") do io
        println(io,join(n,','));for r in rows;println(io,join((csv_escape(getproperty(r,x)) for x in n),','));end
    end
end

function main()
    paths=(OPT.zp,OPT.zm,OPT.vp,OPT.vm);all(isfile,paths)||error("missing cache")
    pzp,pzm,pvp,pvm=(open(deserialize,x) for x in paths);all(p->p.nm==OPT.nm,(pzp,pzm,pvp,pvm))||error("N mismatch")
    bzp,bzm,bvp,bvm=basis(pzp),basis(pzm),basis(pvp),basis(pvm)
    FuzzifiED.NumThreads=Threads.nthreads();m=vector_and_tensor_observables(OPT.nm)
    ztarget(l)=isodd(l) ? (pzm,bzm) : (pzp,bzp);vtarget(l)=isodd(l) ? (pvm,bvm) : (pvp,bvp)
    vfor=Dict{Int,Any}();vback=Dict{Int,Any}();gzero=Dict{Int,Any}();gvec=Dict{Int,Any}()
    for l in 0:4
        pz,bz=ztarget(l);pv,bv=vtarget(l)
        vfor[l]=Operator(bzp,bv,SimplifyTerms(GetComponent(m.density_plus,Float64(l),0.0));red_q=0)
        vback[l]=Operator(bvp,bz,SimplifyTerms(GetComponent(m.density_plus',Float64(l),0.0));red_q=0)
        gzero[l]=Operator(bzp,bz,SimplifyTerms(GetComponent(m.tensor_g,Float64(l),0.0)))
        gvec[l]=Operator(bvp,bv,SimplifyTerms(GetComponent(m.tensor_g,Float64(l),0.0)))
    end
    vg=groups(pzp.levels,0,0.0);vac=ComplexF64.(only(first(vg)).state);s_group=vg[2]
    v,zv=canonical(first(groups(pvp.levels,0,2.0)),vfor[0]*vac)
    t,zt=canonical(first(groups(pzp.levels,0,5.0)),gzero[0]*vac)
    stress_group=first(groups(pzp.levels,2,0.0));alpha=3/(Float64(first(stress_group).energy)-Float64(only(first(vg)).energy))
    spec=dqcp_model_spec(OPT.nm,1.0,-TUNED_V_OVER_U[OPT.nm]);FuzzifiED.ObsNormRadSq=OPT.nm
    den=GetDensityObs(OPT.nm,spec.nf);pair=GetPairingObs(OPT.nm,spec.nf,spec.omega;mom_incr=false)
    cand=Any[StoreComps(den'*den),StoreComps(pair'*pair)];biso=Dict{Int,Vector{Any}}()
    for l in (0,2,4)
        pz,bz=ztarget(l);biso[l]=[Operator(bzp,bz,SimplifyTerms(GetComponent(x,Float64(l),0.0))) for x in cand]
    end
    s,_=canonical(s_group,biso[0][1]*vac);stress,_=canonical(stress_group,biso[2][1]*vac)
    sa=ComplexF64[dot(s,o*vac) for o in biso[0]];ta=ComplexF64[dot(stress,o*vac) for o in biso[2]]
    maximum(abs.(imag.(sa)))<1e-8&&maximum(abs.(imag.(ta)))<1e-8||error("singlet candidate phase")
    R=[real(ta[1]) real(ta[2]);real(sa[1]) real(sa[2])];coef=R\[0.0,1.0];isocond=cond(R)
    sobs=StoreComps(coef[1]*cand[1]+coef[2]*cand[2])
    sops=Dict{Int,Any}()
    for l in keys(biso)
        pz,bz=ztarget(l);sops[l]=Operator(bzp,bz,SimplifyTerms(GetComponent(sobs,Float64(l),0.0)))
    end
    zs=real(dot(s,sops[0]*vac))
    abs(zs-1)<1e-8||error("singlet normalization")
    vv_cg,tv_cg=internal_projectors();repdim=Dict("1"=>1,"5"=>5,"10"=>10,"14"=>14,"30"=>30,"35"=>35)
    rows=NamedTuple[]
    function add(family,rep,l,payload,image,z,cg)
        for (ord,gp) in enumerate(groups(payload.levels,l,Dict("1"=>0.0,"5"=>2.0,"10"=>3.0,"14"=>5.0,"30"=>6.0,"35"=>8.0)[rep]))
            q=reduce(hcat,(ComplexF64.(x.state) for x in gp));amps=q'*image;raw=norm(amps);fc=sqrt(2l+1)*raw/z;lam=fc/cg;beta=repdim[rep]^(1/4)*lam
            e=sum(Float64(x.energy) for x in gp)/length(gp);delta=alpha*(e-Float64(only(first(vg)).energy))
            push!(rows,(nm=OPT.nm,external_pair=family,representation=rep,spin=l,root_ordinal=ord,
                subspace_dimension=length(gp),state_indices=join((x.state_index for x in gp),';'),energy=e,delta_stress=delta,
                raw_subspace_amplitude=raw,external_normalizer=z,spatial_factor=sqrt(2l+1),so5_cg_component_norm=cg,
                raw_amplitudes_real=join(real.(amps),';'),raw_amplitudes_imag=join(imag.(amps),';'),
                lambda_iso_abs=lam,beta_abs=beta,beta_squared=beta^2,singlet_isolation_condition=isocond,
                status=family=="ss" ? "CONDITIONAL_S_ISOLATION; primary/K2 classification required" : "RAW_ENERGY_SUBSPACE; primary/K2 classification required"))
        end
    end
    for l in 0:4
        pz,bz=ztarget(l);pv,bv=vtarget(l)
        if iseven(l)
            add("vv","1",l,pz,vback[l]*v,zv,vv_cg[0.0]);add("vv","14",l,pz,vback[l]*v,zv,vv_cg[5.0])
        else
            add("vv","10",l,pz,vback[l]*v,zv,vv_cg[3.0])
        end
        add("st","14",l,pz,gzero[l]*s,zt,1.0)
        add("sv","5",l,pv,vfor[l]*s,zv,1.0)
        for (rep,c2) in (("5",2.0),("30",6.0),("35",8.0));tv_cg[c2]>1e-13&&add("tv",rep,l,pv,gvec[l]*v,zt,tv_cg[c2]);end
        iseven(l)&&add("ss","1",l,pz,sops[l]*s,zs,1.0)
    end
    isempty(rows)&&error("no non-TT rows");write_csv(OPT.out,rows)
    @printf("PASS higher non-TT N=%d rows=%d ZV=%.12g ZT=%.12g Scond=%.6g output=%s\n",OPT.nm,length(rows),zv,zt,isocond,OPT.out)
end
main()
