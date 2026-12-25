# Independent CAR witness only. Fock dictionaries never enter action.jl/basis.jl.
include("basis.jl")
include("action.jl")
using .JointDirect, .JointReducedAction, LinearAlgebra, TOML, Random
BLAS.set_num_threads(1)

function fermions(state::UInt64,ops)
    sign=1.0
    for (create,mode) in reverse(ops)
        occupied=(state>>mode)&UInt64(1)
        occupied==(create ? 1 : 0) && return UInt64(0),0.0
        isodd(count_ones(state&((UInt64(1)<<mode)-1))) && (sign=-sign)
        state ⊻= UInt64(1)<<mode
    end
    state,sign
end
function add!(target,source,a)
    for (s,c) in source;target[s]=get(target,s,0.0)+a*c;end
    target
end
function create_pair(v,N,ell,mu)
    # Independent ordered sum: Pdag/sqrt8 = sum S_mn J_fg cdag_mf cdag_ng /sqrt8.
    S=JointDirect.pair_matrix(N,ell,mu);out=Dict{UInt64,Float64}()
    for (s,c) in v,m in 0:N-1,n in 0:N-1,(f,g,j) in ((0,2,1),(1,3,1),(2,0,-1),(3,1,-1))
        t,sgn=fermions(s,((true,4m+f),(true,4n+g)))
        # The physical ordered sum is 2*S*J before the conventional 1/2.
        val=c*sgn*j*S[m+1,n+1]/sqrt(8)
        iszero(val) || (out[t]=get(out,t,0.0)+val)
    end
    # Above S*J sum is Pdag (A=2S kron J): yes no extra half.
    out
end
function witness(ctx,p,L,M,a,cache)
    get!(cache,(p,L,M,a)) do
        p==0 && return Dict(UInt64(0)=>1.0)
        out=Dict{UInt64,Float64}();layer=ctx.layers[p+1]
        for (i,(J,b,ell)) in enumerate(layer.channels[L])
            w=layer.W[L][i,a];abs(w)<1e-15 && continue
            for mu in -ell:ell
                m=M-mu;abs(m)<=J || continue
                z=w*JointDirect.cg0(J,m,ell,mu,L,M);abs(z)<1e-15 && continue
                add!(out,create_pair(witness(ctx,p-1,J,m,b,cache),ctx.N,ell,mu),z)
            end
        end
        filter!(kv->abs(kv.second)>1e-14,out);out
    end
end
function quartic_action(v,N,kind)
    out=Dict{UInt64,Float64}()
    C(m,n)=sqrt(binomial(N-1,m)*binomial(N-1,n)/binomial(2N-2,m+n))
    flavors=kind==:density ? [(f,g,g,f) for f in 0:3 for g in 0:3] : [(f,g,h,l) for (f,g) in ((2,0),(3,1)) for (h,l) in ((0,2),(1,3))]
    for m in 0:N-1,n in 0:N-1,s in 0:N-1
        r=m+n-s;0<=r<N || continue
        coefficient=C(m,n)*C(r,s)
        for (f,g,h,l) in flavors,(state,c) in v
            next,sgn=fermions(state,((true,4m+f),(true,4n+g),(false,4s+h),(false,4r+l)))
            sgn==0 || (out[next]=get(out,next,0.0)+c*coefficient*sgn)
        end
    end
    out
end
function residual(vs,mat,raw)
    maximum(1:length(vs)) do col
        v=copy(raw(vs[col]));for row in eachindex(vs);add!(v,vs[row],-mat[row,col]);end
        sqrt(sum(abs2,values(v)))
    end
end

function tensor_check(N)
    Ts=Dict((k,q)=>orbital_tensor(N,k,q) for k in 0:N-1 for q in -k:k)
    w=density_weights(N);err=0.0;gram=0.0
    for m in 0:N-1,n in 0:N-1,r in 0:N-1,s in 0:N-1
        direct=m+n==r+s ? JointReducedAction.maxpaircg(N,m,n)*JointReducedAction.maxpaircg(N,r,s) : 0.0
        value=sum(w[k+1]*(-1.0)^q*Ts[(k,q)][m+1,r+1]*Ts[(k,-q)][n+1,s+1] for k in 0:N-1 for q in -k:k)
        err=max(err,abs(value-direct))
    end
    for ((k,q),a) in Ts,((l,r),b) in Ts
        gram=max(gram,abs(dot(a,b)-(k==l && q==r)))
    end
    Dict("quartic_tensor_coefficient_max_error"=>err,"orbital_tensor_orthonormality"=>gram)
end

function run()
    results=Dict{String,Any}("scope"=>"New reduced action against independent raw CAR; no old operator caches")
    for N in (2,4,6,8)
        check=tensor_check(N);results["N$(N)_orbital_tensor"]=check
        maximum(values(check))<3e-11 || error("orbital tensor coefficient failure N=$N")
    end
    for (N,p,L) in ((2,2,0),(4,2,2),(4,3,2),(4,4,2))
        ctx=Context(N);build!(ctx,p);layer=ctx.layers[p+1];parent=ctx.layers[p]
        A=build_action(N,p,L,layer.dims,parent.dims,layer.D,layer.E)
        hd,hp=dense_components(A);cache=Dict{NTuple{4,Int},Dict{UInt64,Float64}}()
        vs=[witness(ctx,p,L,L,a,cache) for a in 1:layer.dims[L]]
        overlap=[sum(c*get(b,s,0.0) for (s,c) in a) for a in vs,b in vs]
        ed=residual(vs,hd,v->quartic_action(v,N,:density));ep=residual(vs,hp,v->quartic_action(v,N,:pair))
        checks=Dict("orthogonality"=>norm(overlap-I),"Hd_raw_CAR_residual"=>ed,"Hp_raw_CAR_residual"=>ep,
                    "Hd_hermiticity"=>norm(hd-transpose(hd)),"Hp_hermiticity"=>norm(hp-transpose(hp)))
        println("ACTION_CHECK N=$N p=$p L=$L $checks")
        maximum(values(checks))<2e-8 || error("CAR validation failure")
        x=randn(MersenneTwister(20260921),length(vs));y=A*x
        checks["direct_Hv_dense_reference"]=norm(y-(hd+A.g*hp)*x)
        warm=copy(y);mul!(warm,A,x);samples=Float64[]
        for _ in 1:20;t=time_ns();mul!(warm,A,x);push!(samples,(time_ns()-t)/1e9);end
        results["N$(N)_p$(p)_L$(L)"]=Dict("checks"=>checks,"dimension"=>length(vs),
            "energies"=>eigvals(Symmetric(hd+A.g*hp)),"cache_bytes"=>Base.summarysize(A),
            "warmed_Hv_count"=>length(samples),"warmed_Hv_mean_seconds"=>sum(samples)/length(samples),
            "warmed_Hv_min_seconds"=>minimum(samples),"coupling"=>A.g)
    end
    results["status"]="PASS_LOCAL_ACTION_CAR"
    open(joinpath(@__DIR__,"action_validation.toml"),"w") do io;TOML.print(io,results);end
    println("ACTION_VALIDATION_COMPLETE")
end
run()
