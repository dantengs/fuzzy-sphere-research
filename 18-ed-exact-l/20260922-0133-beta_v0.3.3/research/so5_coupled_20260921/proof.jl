# Small-N proof of simultaneous total L and SO5-singlet pair construction.
# Sparse Fock expansion is only the evaluator for this proof, not a scalable CFP implementation.
include(joinpath(@__DIR__,"../so5_standalone_20260921/standalone.jl"))
include(joinpath(@__DIR__,"../../packages/FuzzySphereCore/src/angular_momentum.jl"))
const AM=AngularMomentum
function pairmultiplet(N,ell)
    result=Dict{Int,Dict{Int,Float64}}()
    for mu in -ell:ell
        v=Dict{Int,Float64}()
        for m in 0:N-1,n in 0:N-1
            c=AM.cg(N-1,2m-N+1,N-1,2n-N+1,2ell,2mu)
            abs(c)<1e-14 && continue
            for (f,g,a) in ((0,2,1),(1,3,1),(2,0,-1),(3,1,-1))
                s,t=fermions(0,((true,4m+f),(true,4n+g)))
                t==0 || (v[s]=get(v,s,0.)+c*a*t)
            end
        end
        filter!(p->abs(p.second)>1e-13,v);result[mu]=v
    end
    result
end
function wedge(a,b)
    a&b!=0 && return (0,0)
    inversions=0
    for i in 0:62
        (a>>i)&1==1 && (inversions+=count_ones(b&((1<<i)-1)))
    end
    a|b,isodd(inversions) ? -1 : 1
end
function couple(A,la,B,lb,L)
    out=Dict{Int,Dict{Int,Float64}}()
    for M in -L:L
        v=Dict{Int,Float64}()
        for ma in -la:la
            mb=M-ma;abs(mb)>lb && continue
            c=AM.cg(2la,2ma,2lb,2mb,2L,2M);abs(c)<1e-14 && continue
            for (a,x) in A[ma],(b,y) in B[mb]
                s,t=wedge(a,b);t==0 || (v[s]=get(v,s,0.)+t*c*x*y)
            end
        end
        filter!(p->abs(p.second)>1e-12,v);out[M]=v
    end
    out
end
function proof(N,out)
    start=time();allowed=collect((N-1)%2:2:N-1)
    pairs=Dict(l=>pairmultiplet(N,l) for l in allowed)
    # Enumerate sparse-coordinate labels for verification only, no pre-existing L basis.
    states=sort!(reduce(vcat,[fockstates(w) for w in occupations(N,2)]));index=Dict(s=>i for (i,s) in enumerate(states))
    expected=N==4 ? 4 : N==6 ? 43 : error("Proof gated at N4/N6")
    B=zeros(length(states),expected);rank=0;attempts=0;rng=MersenneTwister(52021)
    generation=0.;reduction=0.;paths=Vector{Vector{Int}}()
    while rank<expected && attempts<1000
        attempts+=1;l=rand(rng,allowed);A=pairs[l];path=[l]
        t=time()
        for k in 2:N
            choices=[(p,L) for p in allowed for L in abs(l-p):l+p if (k<N || L==2) && L<=2+(N-k)*(N-1)]
            isempty(choices) && break
            p,L=rand(rng,choices);A=couple(A,l,pairs[p],p,L);l=L;append!(path,[p,L])
        end
        length(path)==2N-1 && l==2 || continue
        x=zeros(length(states))
        for (s,v) in A[2]
            x[index[s]]+=v
            cs,sgn=transform_C(s,N);x[index[cs]]+=sgn*v
        end
        generation+=time()-t;t=time();z=norm(x)
        if z>1e-10
            x/=z
            for _ in 1:2
                rank>0 && (x-=B[:,1:rank]*(B[:,1:rank]'*x))
            end
            z=norm(x)
            if z>1e-9;rank+=1;B[:,rank]=x/z;push!(paths,path);println("rank=$rank attempts=$attempts");flush(stdout);end
        end
        reduction+=time()-t
    end
    @assert rank==expected
    raised=Dict{Int,Vector{Float64}}();hc=zeros(size(B));cres=0.
    for (row,s) in enumerate(states)
        cs,sgn=transform_C(s,N);cres+=sum(abs2,B[index[cs],:]-sgn*B[row,:])
        for m in 0:N-2,f in 0:3
            ns,sgn=fermions(s,((true,4(m+1)+f),(false,4m+f)));sgn==0 && continue
            get!(()->zeros(rank),raised,ns) .+= sgn*sqrt((N-1-m)*(m+1))*B[row,:]
        end
    end
    htime=@elapsed for (scale,kind) in ((1.,:density),(-.9437,:pair))
        for (row,s) in enumerate(states),(v,ops) in quartics(N,kind)
            ns,sgn=fermions(s,ops);sgn==0 && continue
            hc[index[ns],:] .+= scale*v*sgn*B[row,:]
        end
    end
    h=B'*hc;e=eigen(Hermitian(h));ref=TOML.parsefile(joinpath(@__DIR__,"../so5_standalone_20260921/local_N$(N)/standalone_N$(N).toml"))
    checks=Dict("raising"=>sqrt(sum(sum(abs2,v) for v in values(raised))),"C"=>sqrt(cres),"orthogonality"=>norm(B'*B-I),"H"=>norm(hc-B*h),"spectrum"=>maximum(abs.(e.values-ref["energies"])))
    if N==6
        old=TOML.parsefile(joinpath(@__DIR__,"../so5_standalone_20260921/local_baseline_N6/baseline_N6.toml"))
        checks["compact_spectrum"]=maximum(abs.(e.values-old["energies"]))
    end
    @assert maximum(values(checks))<2e-8
    r=Dict("N"=>N,"target_L"=>2,"SO5"=>"singlet","C"=>1,"rank"=>rank,"attempts"=>attempts,"pair_ell"=>allowed,"accepted_paths"=>paths,"checks"=>checks,"energies"=>e.values,"candidate_generation_seconds"=>generation,"relation_reduction_seconds"=>reduction,"H_action_all_basis_seconds"=>htime,"wall_seconds"=>time()-start,"maxrss_bytes"=>Sys.maxrss(),"scope"=>"Direct CG coupled pairs plus C symmetrization; no L+ kernel or fixed-M singlet construction. Sparse Fock evaluator only for N4/N6 proof, not scalable reduced CFP.")
    mkpath(out);open(joinpath(out,"proof_N$(N).toml"),"w") do io;TOML.print(io,r);end;println(r)
end
if abspath(PROGRAM_FILE)==@__FILE__
    proof(length(ARGS)>1 ? parse(Int,ARGS[2]) : 4,ARGS[1])
end



