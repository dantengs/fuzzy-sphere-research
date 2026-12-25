using FuzzySphereCore, SO5DQCP, LinearAlgebra, Random, TOML, Test
BLAS.set_num_threads(1)
const REPO = normpath(joinpath(@__DIR__, "..", "..", "kimi-ds-gemini"))
include(joinpath(REPO,"test","dqcp_fock_oracle.jl"))
const RECORDS = Dict{String,Any}[]
function record(x)
    push!(RECORDS,x)
    println("AUDIT_RECORD ",x); flush(stdout)
    open(joinpath(@__DIR__,"physical_results.toml"),"w") do io
        TOML.print(io,Dict("source_commit"=>"a8d5c4cf909a69b400b0988e28f0d63c12f452b5","julia"=>string(VERSION),"threads"=>Threads.nthreads(),"records"=>RECORDS))
    end
end
function physical_case(N,L,q1,q2,c0; solve=true)
    s=SO5DQCP.build_sector(N;two_L=L,q1=q1,q2=q2)
    n=s.dim; eye=Matrix{Float64}(I,n,n)
    H=SO5DQCP.BlockAction(s,1.0,-0.8717;parallel=false)
    Hp=SO5DQCP.BlockAction(s,1.0,-0.8717;parallel=true)
    hd=hcat((H*eye[:,j] for j in 1:n)...)
    hpd=hcat((Hp*eye[:,j] for j in 1:n)...)
    C=SO5DQCP.so5_casimir(s;parallel=false)
    cd=hcat((C*eye[:,j] for j in 1:n)...)
    streamed=SO5DQCP.project_so5_casimir_subspace(s,eye;parallel=true)
    applied=zeros(n,n)
    for j in 1:n
        SO5DQCP.apply_so5_casimir_streamed!(view(applied,:,j),s,view(eye,:,j);parallel=true)
    end
    # Independent many-body fermion-string Hamiltonian, with only basis embedding shared.
    states,U=DQCPFockOracle.isometry(s)
    Hd,Hpair=DQCPFockOracle.hamiltonian_components(N,states)
    fock=U'*(Hd-0.8717Hpair)*U
    # Independent Casimir from flavour charges acting on explicit Fock occupation states.
    # All intermediate charges at fixed particle number/M are included.
    allstates=Int[]
    for st in 0:(1<<(4N))-1
        count_ones(st)==2N || continue
        mz=sum((2k-N+1)*((st>>(4k+f))&1) for k in 0:N-1 for f in 0:3)
        mz==L && push!(allstates,st)
    end
    lookup=Dict(st=>j for (j,st) in enumerate(allstates))
    Csmall=zeros(ComplexF64,length(states),length(states))
    # Independent Clifford matrices (same declared normalization, no model charge action).
    sx=ComplexF64[0 1;1 0]; sy=ComplexF64[0 -im;im 0]; sz=ComplexF64[1 0;0 -1]; id=Matrix{ComplexF64}(I,2,2)
    gamma=(kron(id,sx),kron(id,sz),kron(sx,sy),kron(sy,sy),kron(sz,sy))
    for a in 1:5,b in a+1:5
        g=-im*(gamma[a]*gamma[b]-gamma[b]*gamma[a])/(4sqrt(2))
        B=zeros(ComplexF64,length(allstates),length(states))
        for (j,st) in enumerate(states),k in 0:N-1,f in 1:4,h in 1:4
            iszero(g[f,h]) && continue
            out,sgn=DQCPFockOracle.apply_fermions(st,[(true,4k+f-1),(false,4k+h-1)])
            sgn==0 && continue
            B[lookup[out],j]+=g[f,h]*sgn
        end
        Csmall .+= B'*B
    end
    cfock=U'*Csmall*U
    F=eigen(Hermitian(cd)); inds=findall(x->abs(x-c0)<1e-9,F.values)
    W=F.vectors[:,inds]
    exact=isempty(inds) ? Float64[] : eigvals(Hermitian(W'*hd*W))
    metrics=Dict{String,Any}("N"=>N,"two_L"=>L,"q1"=>q1,"q2"=>q2,"target"=>c0,"dim"=>n,
        "H_fock_error"=>norm(hd-fock),"H_parallel_error"=>norm(hd-hpd),"H_hermiticity"=>norm(hd-hd'),
        "C_fock_error"=>norm(cd-cfock),"C_stream_gram_error"=>norm(cd-streamed),
        "C_stream_action_error"=>norm(cd-applied),"HC_commutator"=>norm(hd*cd-cd*hd),
        "target_dim"=>length(inds),"exact_values"=>exact,"casimir_spectrum"=>F.values)
    @test maximum([metrics[k] for k in ("H_fock_error","H_parallel_error","H_hermiticity","C_fock_error","C_stream_gram_error","C_stream_action_error","HC_commutator")]) < 1e-8
    if solve && !isempty(inds)
        nev=min(3,length(inds))
        try
            sol=SO5DQCP.solve_dqcp_sector(s;target_casimir=c0,nev=nev,parallel=true)
            metrics["production_values"]=sol.values
            metrics["production_residuals"]=sol.residuals
            metrics["production_c2_expectation_devs"]=sol.c2_dev
            metrics["production_C_residuals"]=[norm(cd*sol.vectors[:,j]-c0*sol.vectors[:,j]) for j in axes(sol.vectors,2)]
            metrics["production_count"]=length(sol.values)
            metrics["requested_count"]=nev
            metrics["production_spectral_error"]=length(sol.values)==nev ? maximum(abs.(sol.values-exact[1:nev])) : Inf
            metrics["production_orthogonality"]=norm(sol.vectors'*sol.vectors-I)
        catch e
            metrics["production_exception"]=sprint(showerror,e,catch_backtrace())
        end
    end
    record(metrics)
end
@testset "Independent N2/N3/N4 physical operator audit" begin
    for args in ((2,0,0,0,0.0),(3,0,0,0,0.0),(3,2,0,0,0.0),(3,0,1,1,2.0),(4,0,0,0,0.0),(4,2,0,0,0.0))
        physical_case(args...)
    end
end
