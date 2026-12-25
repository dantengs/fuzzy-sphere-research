# Small-N, single-Ritz-vector oracle only. Never included by production Hv.
using LinearAlgebra, Test, TOML, SHA
include(joinpath(@__DIR__,"../src/channel.jl"))
const SC=GammaChannel.SingletCoordinates
const RA=GammaChannel.GammaReducedAction
const GS=GammaChannel.GammaSolver

function car(s::UInt64,ops)
    sign=1.0
    for (create,mode) in reverse(ops)
        occ=(s>>mode)&UInt64(1)
        occ==(create ? 1 : 0) && return UInt64(0),0.0
        isodd(count_ones(s&((UInt64(1)<<mode)-1))) && (sign=-sign)
        s ⊻= UInt64(1)<<mode
    end
    s,sign
end
function accumulate!(v,s,z)
    iszero(z) || (v[s]=get(v,s,0.0)+z)
end
function add_vector!(v,w,z=1.0)
    for (s,c) in w;accumulate!(v,s,z*c);end
    v
end
rawnorm(v)=sqrt(sum(abs2,values(v);init=0.0))

# Solve L' w=x directly from packed lower entries. No inverse or W is built.
function inverse_transpose(x,F)
    w=copy(x)
    for i=F.rank:-1:1
        for j=i+1:F.rank;w[i]-=F.data[j*(j-1)÷2+i]*w[j];end
        w[i]/=F.data[i*(i-1)÷2+i]
    end
    w
end
function raw_seed(ctx,L,M,x)
    length(x)==1 || error("unexpected primitive seed multiplicity")
    ctx.R==(0,0) && return Dict(UInt64(0)=>x[1])
    N=ctx.N;out=Dict{UInt64,Float64}()
    for a=0:N-1,b=0:N-1
        s,z=car(UInt64(0),((true,4a),(true,4b+(ctx.R==(1,0) ? 1 : 0))))
        coefficient=SC.cg2(N-1,2a-N+1,N-1,2b-N+1,2L,2M)
        accumulate!(out,s,x[1]*z*coefficient/(ctx.R==(1,0) ? 1 : sqrt(2)))
    end
    out
end
function pair_create(v,N,ell,mu)
    out=Dict{UInt64,Float64}()
    for a=0:N-1,b=0:N-1
        orbital=SC.cg2(N-1,2a-N+1,N-1,2b-N+1,2ell,2mu)/sqrt(8)
        iszero(orbital) && continue
        for (f,g,j) in ((0,2,1),(1,3,1),(2,0,-1),(3,1,-1)),(s,c) in v
            u,z=car(s,((true,4a+f),(true,4b+g)))
            accumulate!(out,u,c*z*j*orbital)
        end
    end
    out
end

"""Expand exactly one coordinate vector, with no basis-column cache.
At each recursion branch, parent coefficients are combined before expansion.
The resulting raw vector is an independent test witness, never an Hv step.
"""
function raw_vector(ctx,p,L,M,x)
    p==0 && return raw_seed(ctx,L,M,x)
    layer=ctx.layers[p+1];prev=ctx.layers[p]
    length(x)==layer.dims[L] || error("coordinate dimension mismatch")
    w=inverse_transpose(x,layer.factors[L]);out=Dict{UInt64,Float64}()
    parents=Dict{NTuple{3,Int},Vector{Float64}}()
    for (i,(J,a,ell)) in enumerate(layer.selected[L])
        iszero(w[i]) && continue
        for mu=-ell:ell
            m=M-mu;abs(m)<=J || continue
            z=w[i]*SC.cg0(J,m,ell,mu,L,M);iszero(z) && continue
            parent=get!(() -> zeros(prev.dims[J]),parents,(J,ell,mu))
            parent[a]+=z
        end
    end
    for ((J,ell,mu),xparent) in parents
        all(iszero,xparent) && continue
        parent=raw_vector(ctx,p-1,J,M-mu,xparent)
        add_vector!(out,pair_create(parent,ctx.N,ell,mu))
    end
    out
end

# Direct four-fermion Hamiltonian from orbital coefficients and CAR signs.
# This does not call reduced D/E or any matrix action from the new backend.
function raw_quartic(v,N,kind)
    out=Dict{UInt64,Float64}()
    C(m,n)=sqrt(binomial(N-1,m)*binomial(N-1,n)/binomial(2N-2,m+n))
    flavors=kind==:density ? [(f,g,g,f) for f=0:3 for g=0:3] :
        [(f,g,h,l) for (f,g) in ((2,0),(3,1)) for (h,l) in ((0,2),(1,3))]
    for m=0:N-1,n=0:N-1,s=0:N-1
        r=m+n-s;0<=r<N || continue
        coefficient=C(m,n)*C(r,s)
        for (f,g,h,l) in flavors,(state,c) in v
            next,z=car(state,((true,4m+f),(true,4n+g),(false,4s+h),(false,4r+l)))
            accumulate!(out,next,c*coefficient*z)
        end
    end
    out
end
function raw_onebody(v,N,terms)
    out=Dict{UInt64,Float64}()
    for (a,f,b,g,z) in terms,(state,c) in v
        s,sign=car(state,((true,4a+f),(false,4b+g)))
        accumulate!(out,s,c*z*sign)
    end
    out
end

reports=Dict{String,Any}[]
@testset "N4 single low-state independent raw CAR witnesses" begin
    for (R,L) in (((1,0),0),((1,1),1))
        started=time();N=4;Ne=8;p=3;g=-0.9437
        ctx=SC.Context(N;R);layer=SC.build!(ctx,p;target_L=L)
        H=RA.build_action(N,p,L,layer.dims,ctx.layers[end-1].dims,layer.D,layer.E;R,Ne,g)
        states=GS.low_states(H;nev=1)
        energy=states.values[1];x=states.vectors[:,1]
        raw=raw_vector(ctx,p,L,L,x);nrm=rawnorm(raw)
        defect=raw_quartic(raw,N,:density)
        add_vector!(defect,raw_quartic(raw,N,:pair),g)
        add_vector!(defect,raw,-energy)
        hres=rawnorm(defect)/nrm
        root1=[(a,0,a,1,1.0) for a=0:N-1]
        append!(root1,[(a,3,a,2,-1.0) for a=0:N-1])
        root2=[(a,1,a,3,1.0) for a=0:N-1]
        rootres=max(rawnorm(raw_onebody(raw,N,root1)),rawnorm(raw_onebody(raw,N,root2)))/nrm
        orbital=[(a+1,f,a,f,sqrt((N-1-a)*(a+1))) for a=0:N-2 for f=0:3]
        lres=rawnorm(raw_onebody(raw,N,orbital))/nrm
        @test abs(nrm-1)<2e-8
        @test hres<2e-8
        @test rootres<2e-8
        @test lres<2e-8
        expected_q=R==(1,0) ? (1,1) : (2,0)
        for (s,c) in raw
            abs(c)>1e-12 || continue
            @test count_ones(s)==Ne
            q1=sum(Int((s>>(4a))&1)-Int((s>>(4a+2))&1) for a=0:N-1)
            q2=sum(Int((s>>(4a+1))&1)-Int((s>>(4a+3))&1) for a=0:N-1)
            @test (q1,q2)==expected_q
        end
        record=Dict("N"=>N,"Ne"=>Ne,"R_so5_rows"=>collect(R),"sp4_weight"=>collect(expected_q),
            "L"=>L,"dimension"=>size(H,1),"energy"=>energy,"coupling"=>g,
            "coordinate_eigen_residual"=>only(states.residuals),"raw_norm"=>nrm,
            "raw_H_eigen_residual_relative"=>hres,"raw_SO5_simple_root_residual_relative"=>rootres,
            "raw_orbital_highest_weight_residual_relative"=>lres,
            "raw_nonzero_support"=>count(!iszero,values(raw)),"tested_Ritz_vectors"=>1,
            "seconds"=>time()-started,"full_W_H_G_constructed"=>false,
            "scope"=>"One N4 low state per nontrivial irrep; independent quartic CAR witness only, not full spectrum acceptance")
        push!(reports,record);TOML.print(stdout,Dict("case"=>record))
    end
end
if !isempty(ARGS)
    sources=Dict(name=>bytes2hex(open(sha256,joinpath(@__DIR__,"../src",name))) for name in
        ("singlet_coordinates.jl","vector_seed.jl","reduced_action.jl","angular_coefficients.jl"))
    open(ARGS[1],"w") do io;TOML.print(io,Dict("cases"=>reports,"source_sha256"=>sources));end
end
