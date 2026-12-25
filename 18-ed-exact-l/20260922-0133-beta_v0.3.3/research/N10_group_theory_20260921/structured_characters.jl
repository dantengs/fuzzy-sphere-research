module StructuredCharacters
using LinearAlgebra, Serialization, TOML, SHA, Random
include(joinpath(@__DIR__,"basis_probe.jl"))
const P=N10BasisProbe
const D=P.D
const Local=P.Local
export CharacterBasis,build_characters,lift!,restrict!,apply_generator!,run_characters

"""Local PH gauges followed by disjoint signed coordinate orbits (at most four).
owner=0 denotes the character-forbidden coordinates. No product-space dense Q.
"""
struct CharacterBasis
    groups::Vector
    gauges::Dict{NTuple{3,Int},Matrix{Float64}}
    owner::Vector{Int}
    coefficient::Vector{Float64}
    dim::Int
    Cperm::Vector{Int}
    Csign::Vector{Int8}
    Xperm::Vector{Int}
    Xsign::Vector{Int8}
    report::Dict{String,Any}
end

phkey(k,N)=(N-k[2],N-k[1],k[3])

function cluster_ph(t,Q,k,flavour,leafcache)
    ko=phkey(k,t.N);li=Local.local_layout(t,k...);lo=Local.local_layout(t,ko...)
    g=D.dqcp_generators(t.N).C;A=zeros(lo.dim,li.dim)
    outstates=Dict(D.cluster_key(o)=>o for o in lo.states)
    leaf(f,n,J,no)=get!(()->D.leaf_block(t,g,f,n,J,no,J),leafcache,(f,n,J,no))
    for s in li.states
        key=(ko[1],ko[2],s.Jb,s.Ja,s.Jc);o=outstates[key]
        # C reverses the two flavours within each cluster. alpha_b is fastest.
        La=leaf(flavour,s.na,s.Ja,ko[2]);Lb=leaf(flavour+2,s.nb,s.Jb,ko[1])
        ro=lo.offsets[key];ci=li.offsets[D.cluster_key(s)]
        sign=D.phase((s.Ja+s.Jb-s.Jc)÷2)
        for ia=1:s.ma,ib=1:s.mb,oa=1:o.ma,ob=1:o.mb
            A[ro+(oa-1)*o.mb+ob,ci+(ia-1)*s.mb+ib]=sign*Lb[oa,ib]*La[ob,ia]
        end
    end
    R=Q[ko]'*A*Q[k]
    closure=norm(A*Q[k]-Q[ko]*R);orth=norm(R'*R-I)
    closure<2e-8 && orth<2e-8 || error("PH local failure $k flavour=$flavour closure=$closure orth=$orth")
    R,closure,orth
end

function representative(t,g)
    a=first(Local.local_layout(t,g.k13...).states);b=first(Local.local_layout(t,g.k24...).states)
    D.FourChannel(a.na,a.nb,b.na,b.nb,a.Ja,a.Jb,b.Ja,b.Jb,a.Jc,b.Jc,a.ma,a.mb,b.ma,b.mb,0)
end

function build_characters(t,Q,groups;L,C,X,atol=2e-8)
    C in (-1,1) && X in (-1,1) || error("Characters must be ±1")
    started=time();keysused=sort!(unique(vcat([g.k13 for g in groups],[g.k24 for g in groups])))
    raw=Dict{Tuple{NTuple{3,Int},Int},Matrix{Float64}}();leafcache=Dict{Any,Matrix{Float64}}()
    closure=0.0;orth=0.0
    for k in keysused,f in (0,1)
        R,c,o=cluster_ph(t,Q,k,f,leafcache);raw[(k,f)]=R;closure=max(closure,c);orth=max(orth,o)
    end
    gauges=Dict{NTuple{3,Int},Matrix{Float64}}();maxeig=0;local_involution=0.0
    for k in keysused
        haskey(gauges,k) && continue
        ko=phkey(k,t.N);R=raw[(k,0)];r=size(R,2)
        if ko==k
            norm(R-R')<atol || error("Fixed local PH is not symmetric: $k")
            e=eigen(Symmetric((R+R')/2));maximum(abs.(abs.(e.values).-1);init=0.0)<atol || error("Non-involutive local PH")
            gauges[k]=e.vectors;maxeig=max(maxeig,r)
        else
            gauges[k]=Matrix{Float64}(I,r,r);gauges[ko]=copy(R)
        end
    end
    signs=Dict{Tuple{NTuple{3,Int},Int},Vector{Int8}}();monoerr=0.0
    for k in keysused,f in (0,1)
        ko=phkey(k,t.N);R=raw[(k,f)];B=gauges[ko]'*R*gauges[k]
        s=Int8.(ifelse.(diag(B).>=0,1,-1));err=norm(B-Diagonal(s));monoerr=max(monoerr,err)
        err<atol || error("PH not diagonal in common cluster gauge: $k flavour=$f error=$err")
        signs[(k,f)]=s
        # A two-flavour local PH may square to a scalar sign. Global C² is checked below.
        R2=raw[(ko,f)]*R;v=tr(R2)/size(R2,1)
        local_involution=max(local_involution,norm(R2-round(v)*I))
    end
    n=sum(g.dimension for g in groups);cp=zeros(Int,n);xp=zeros(Int,n);cs=zeros(Int8,n);xs=zeros(Int8,n)
    lookup=Dict((g.k13,g.k24)=>i for (i,g) in enumerate(groups));transforms=D.dqcp_generators(t.N)
    for g in groups
        co=groups[lookup[(phkey(g.k13,t.N),phkey(g.k24,t.N))]]
        xo=groups[lookup[(g.k24,g.k13)]];ch=representative(t,g)
        cphase=Int8(D.tree_cross_phase(t,transforms.C,ch))
        xphase=Int8(D.tree_cross_phase(t,transforms.X,ch)*D.phase((g.k13[3]+g.k24[3]-2L)÷2))
        for a=1:g.dim13,b=1:g.dim24
            i=g.offset+(a-1)*g.dim24+b
            cp[i]=co.offset+(a-1)*co.dim24+b;cs[i]=cphase*signs[(g.k13,0)][a]*signs[(g.k24,1)][b]
            xp[i]=xo.offset+(b-1)*xo.dim24+a;xs[i]=xphase
        end
    end
    for i=1:n
        cp[cp[i]]==i && cs[i]*cs[cp[i]]==1 || error("C² failed")
        xp[xp[i]]==i && xs[i]*xs[xp[i]]==1 || error("X² failed")
        cp[xp[i]]==xp[cp[i]] && xs[i]*cs[xp[i]]==cs[i]*xs[cp[i]] || error("CX commutator failed")
    end
    owner=zeros(Int,n);coeff=zeros(n);seen=falses(n);d=0;maxorbit=0
    for seed=1:n
        seen[seed] && continue
        members=Int[seed];orbitvalues=Int8[1];ok=true;j=1
        while j<=length(members)
            i=members[j];v=orbitvalues[j]
            for (p,s,char) in ((cp,cs,C),(xp,xs,X))
                dest=p[i];new=Int8(char*s[i]*v);at=findfirst(==(dest),members)
                if at===nothing;push!(members,dest);push!(orbitvalues,new)
                elseif orbitvalues[at]!=new;ok=false;end
            end
            j+=1
        end
        length(members)<=4 || error("Unexpected finite orbit size")
        seen[members].=true;maxorbit=max(maxorbit,length(members))
        if ok
            d+=1;scale=1/sqrt(length(members))
            for (i,v) in zip(members,orbitvalues);owner[i]=d;coeff[i]=v*scale;end
        end
    end
    report=Dict{String,Any}("N"=>t.N,"L"=>L,"C"=>C,"X"=>X,"source_dimension"=>n,"character_dimension"=>d,
        "max_local_eigen_dimension"=>maxeig,"max_coordinate_orbit"=>maxorbit,"local_PH_closure"=>closure,
        "local_PH_orthogonality"=>orth,"local_PH_square_scalar_residual"=>local_involution,
        "local_PH_diagonal_gauge_residual"=>monoerr,"exact_signed_C2_X2_commutation"=>true,
        "gauge_bytes"=>sum(sizeof,values(gauges)),"construction_seconds"=>time()-started,
        "scope"=>"Complete C/X character basis on local highest-weight intermediate; NOT remaining-root kernel or full SO5 irrep basis")
    CharacterBasis(collect(groups),gauges,owner,coeff,d,cp,cs,xp,xs,report)
end

function gauge_transform!(y,b,x;adjoint=false)
    for g in b.groups
        r=g.offset+1:g.offset+g.dimension;A=b.gauges[g.k13];B=b.gauges[g.k24]
        Z=reshape(view(x,r),g.dim24,g.dim13)
        view(y,r).=vec(adjoint ? B'*Z*A : B*Z*A')
    end
    y
end

function lift!(y,b::CharacterBasis,x)
    length(x)==b.dim && length(y)==length(b.owner) || throw(DimensionMismatch())
    z=similar(y)
    for i in eachindex(z);z[i]=b.owner[i]==0 ? zero(eltype(z)) : b.coefficient[i]*x[b.owner[i]];end
    gauge_transform!(y,b,z)
end
function restrict!(x,b::CharacterBasis,y)
    length(x)==b.dim && length(y)==length(b.owner) || throw(DimensionMismatch())
    z=similar(y);gauge_transform!(z,b,y;adjoint=true);fill!(x,0)
    for i in eachindex(z);o=b.owner[i];o==0 || (x[o]+=b.coefficient[i]*z[i]);end
    x
end
function apply_generator!(y,b::CharacterBasis,x,name::Symbol)
    p,s=name==:C ? (b.Cperm,b.Csign) : name==:X ? (b.Xperm,b.Xsign) : error("C or X required")
    z=similar(x);w=similar(x);gauge_transform!(z,b,x;adjoint=true)
    for i in eachindex(z);w[p[i]]=s[i]*z[i];end
    gauge_transform!(y,b,w)
end

function run_characters(out,coeffdir,factordir)
    mkpath(out);BLAS.set_num_threads(1)
    tp=joinpath(coeffdir,"tower.jls");qp=joinpath(coeffdir,"coefficients.jls")
    t=deserialize(tp);q=deserialize(qp);records=Dict{String,Any}[]
    for (rep,L,C,X) in ((:singlet,0,1,1),(:singlet,1,-1,1),(:singlet,2,1,1),(:vector,0,-1,-1))
        name="$(rep)_L$(L)";fp=joinpath(factordir,"root_factors_$name.jls");f=deserialize(fp)
        f.N==t.N==q.N && f.L==L && f.representation==rep || error("Payload sector mismatch")
        b=build_characters(t,q.Q,f.source;L,C,X)
        rng=MersenneTwister(20260921);x=randn(rng,b.dim);x/=norm(x);y=zeros(length(b.owner));back=similar(x);z=similar(y)
        lift!(y,b,x);restrict!(back,b,y);e=norm(back-x);c=norm(apply_generator!(z,b,y,:C)-C*y);xx=norm(apply_generator!(z,b,y,:X)-X*y)
        maximum((e,c,xx))<2e-8 || error("Character basis verification failed")
        merge!(b.report,Dict("roundtrip_residual"=>e,"C_character_residual"=>c,"X_character_residual"=>xx,
            "tower_sha256"=>bytes2hex(open(sha256,tp)),"Q_sha256"=>bytes2hex(open(sha256,qp)),
            "factor_file"=>basename(fp),"factor_sha256"=>bytes2hex(open(sha256,fp)),"representation"=>string(rep)))
        serialize(joinpath(out,"characters_$name.jls"),b)
        open(joinpath(out,"characters_$name.toml"),"w") do io;TOML.print(io,b.report);end
        push!(records,b.report);println("CHARACTERS $name $(length(b.owner)) -> $(b.dim) residual=$e");flush(stdout)
    end
    open(joinpath(out,"report.toml"),"w") do io;TOML.print(io,Dict("cases"=>records));end
    records
end
if abspath(PROGRAM_FILE)==(@__FILE__)
    length(ARGS)==3 || error("Usage: structured_characters.jl OUTPUT_DIRECTORY COEFFICIENT_DIRECTORY ROOT_FACTOR_DIRECTORY")
    run_characters(ARGS...)
end
end
