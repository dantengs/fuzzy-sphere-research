using Test, LinearAlgebra, TOML
include(joinpath(@__DIR__,"../src/vector_seed.jl"))
using .VectorSeed
const V=VectorSeed

# Independent raw CAR witness; a single two-particle vector at a time.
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
function add!(v,s,z)
    iszero(z) || (v[s]=get(v,s,0.0)+z)
    v
end
function seed_raw(N,L,M;R=(1,0))
    S=seed_matrix(N,L,M;R);v=Dict{UInt64,Float64}()
    for a=0:N-1,b=0:N-1
        s,z=car(UInt64(0),((true,4a),(true,4b+(R==(1,0) ? 1 : 0))))
        add!(v,s,z*S[a+1,b+1]/(R==(1,0) ? 1 : sqrt(2)))
    end
    v
end
norm_raw(v)=sqrt(sum(abs2,values(v);init=0.0))
function onebody_raw(v,N,t,F)
    out=Dict{UInt64,Float64}()
    for (s,c) in v,a=0:N-1,b=0:N-1,f=0:3,g=0:3
        z=t[a+1,b+1]*F[f+1,g+1];iszero(z) && continue
        u,sgn=car(s,((true,4a+f),(false,4b+g)))
        add!(out,u,c*z*sgn)
    end
    out
end
function pair_annihilate(v,N,ell,M)
    S=seed_matrix(N,ell,M);out=Dict{UInt64,Float64}()
    for (s,c) in v,a=0:N-1,b=0:N-1,(f,g,j) in ((0,2,1),(1,3,1),(2,0,-1),(3,1,-1))
        u,sgn=car(s,((false,4b+g),(false,4a+f)))
        add!(out,u,c*sgn*j*S[a+1,b+1]/sqrt(8))
    end
    out
end

reports=Dict{String,Any}[]
@testset "SO5 vector/adjoint primitive seeds, raw two-particle CAR" begin
    for N in (2,4,6), R in ((1,0),(1,1))
        b=seed_data(N;R);maxnorm=0.0;maxroot=0.0;maxpair=0.0;maxrme=0.0;maxorb=0.0
        eyeorb=Matrix{Float64}(I,N,N);eyef=Matrix{Float64}(I,4,4)
        root1=zeros(4,4);root1[1,2]=1;root1[4,3]=-1
        root2=zeros(4,4);root2[2,4]=1
        lp=zeros(N,N)
        for a=0:N-2;lp[a+2,a+1]=sqrt((N-1-a)*(a+1));end
        @test sum(2L+1 for L in keys(b.dims))==N*(N+(R==(1,0) ? 1 : -1))÷2
        for Li in sort!(collect(keys(b.dims))),Mi=-Li:Li
            v=seed_raw(N,Li,Mi;R);maxnorm=max(maxnorm,abs(norm_raw(v)-1))
            for (s,c) in v
                iszero(c) && continue
                @test count_ones(s)==2
                q1=sum(Int((s>>(4a))&1)-Int((s>>(4a+2))&1) for a=0:N-1)
                q2=sum(Int((s>>(4a+1))&1)-Int((s>>(4a+3))&1) for a=0:N-1)
                @test (q1,q2)==b.sp4_weight
            end
            maxroot=max(maxroot,norm_raw(onebody_raw(v,N,eyeorb,root1)),norm_raw(onebody_raw(v,N,eyeorb,root2)))
            Mi==Li && (maxorb=max(maxorb,norm_raw(onebody_raw(v,N,lp,eyef))))
            for ell=(N-1)%2:2:N-1,mu=-ell:ell
                maxpair=max(maxpair,norm_raw(pair_annihilate(v,N,ell,mu)))
            end
            for k=0:N-1,q=-k:k
                out=onebody_raw(v,N,V.orbital_tensor(N,k,q),eyef);Mo=Mi+q
                for Lo in keys(b.dims)
                    abs(Mo)<=Lo && haskey(b.E,(Lo,Li,k)) || continue
                    z=V.cg2(2Li,2Mi,2k,2q,2Lo,2Mo)*b.E[(Lo,Li,k)][1,1]
                    for (s,c) in seed_raw(N,Lo,Mo;R);add!(out,s,-z*c);end
                end
                maxrme=max(maxrme,norm_raw(out))
            end
        end
        @test maxnorm<2e-12
        @test maxroot<2e-12
        @test maxpair<2e-12
        @test maxorb<2e-11
        @test maxrme<2e-11
        push!(reports,Dict("N"=>N,"R"=>collect(R),"sp4_weight"=>collect(b.sp4_weight),"norm_error"=>maxnorm,"positive_simple_root_residual"=>maxroot,
            "invariant_pair_annihilation_residual"=>maxpair,"orbital_highest_weight_residual"=>maxorb,
            "onebody_all_magnetic_CAR_residual"=>maxrme,"physicalNe"=>2,
            "scope"=>"Seed-only raw CAR witness, no full W/H and no higher-layer claim"))
    end
end
if !isempty(ARGS)
    open(ARGS[1],"w") do io;TOML.print(io,Dict("cases"=>reports));end
end
TOML.print(stdout,Dict("cases"=>reports))
