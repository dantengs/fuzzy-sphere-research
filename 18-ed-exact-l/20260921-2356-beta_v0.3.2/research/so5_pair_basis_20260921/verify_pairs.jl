using LinearAlgebra, Random, TOML
const CODE=normpath(joinpath(@__DIR__,"../.."))
pushfirst!(LOAD_PATH,joinpath(CODE,"models")); pushfirst!(LOAD_PATH,joinpath(CODE,"packages"))
using FuzzySphereCore, SO5DQCP
include(joinpath(CODE,"test/dqcp_fock_oracle.jl"))
const D=SO5DQCP
const F=DQCPFockOracle
BLAS.set_num_threads(4)

function pairproduct(pairs)
    v=Dict(0=>1)
    for (m,n) in pairs
        w=Dict{Int,Int}()
        for (state,coef) in v,(f,g,sign) in ((0,2,1),(1,3,1),(2,0,-1),(3,1,-1))
            out,s=F.apply_fermions(state,((true,4m+f),(true,4n+g)))
            s==0 && continue
            w[out]=get(w,out,0)+sign*s*coef
        end
        filter!(p->p.second!=0,w); v=w
    end
    v
end

function raising_check(N,v,root)
    w=Dict{Int,Int}()
    terms=root==1 ? ((0,1,1),(3,2,-1)) : ((1,3,1),)
    for (state,coef) in v,m in 0:N-1,(f,g,sign) in terms
        out,s=F.apply_fermions(state,((true,4m+f),(false,4m+g)))
        s==0 && continue
        w[out]=get(w,out,0)+sign*s*coef
    end
    all(iszero,values(w))
end

function candidates(N,L)
    ps=[(m,n) for m in 0:N-1 for n in m:N-1]
    sort!(ps;by=p->(sum(p),p))
    answer=Vector{Vector{Int}}(); path=Int[]
    function visit(first,left,total)
        if left==0
            total==0 && push!(answer,copy(path))
            return
        end
        total<left*sum(ps[first]) && return
        total>left*sum(ps[end]) && return
        for i in first:length(ps)
            left*sum(ps[i])>total && break
            push!(path,i); visit(i,left-1,total-sum(ps[i])); pop!(path)
        end
    end
    visit(1,N,N*(N-1)+L)
    ps,answer
end

# Coordinate evaluator only: exact L and discrete symmetries, NO SO5 projection.
# Candidate vectors originate from explicit fermion pair products.
function coordinate_evaluator(s,U)
    t=s.transition_sector.tower;N=s.N
    groups=Dict{NTuple{4,Int},Vector{D.FourChannel}}()
    for c in s.channels; push!(get!(() -> D.FourChannel[],groups,(c.n1,c.n3,c.n2,c.n4)),c); end
    stateindices=Dict{Tuple{Int,Int},Dict{Int,Int}}()
    function evaluate(state)
        leaf=ntuple(a->sum(((state>>(4k+(0,2,1,3)[a]))&1)<<k for k in 0:N-1),4)
        ns=count_ones.(leaf)
        ms=ntuple(a->sum((2k-N+1)*((leaf[a]>>k)&1) for k in 0:N-1),4)
        _,sign=D.leaf_product_global(N,leaf...)
        indices=ntuple(a->get!(stateindices,(ns[a],ms[a])) do
            Dict(v=>i for (i,v) in enumerate(D.blocks(t,ns[a])[ms[a]]))
        end[leaf[a]],4)
        row=zeros(size(U,2))
        for c in get(groups,ns,D.FourChannel[])
            js=(c.two_J1,c.two_J3,c.two_J2,c.two_J4)
            any(abs(ms[a])>js[a] for a in 1:4) && continue
            coef=D.cg(js[1],ms[1],js[2],ms[2],c.two_J13,ms[1]+ms[2])*
                 D.cg(js[3],ms[3],js[4],ms[4],c.two_J24,ms[3]+ms[4])*
                 D.cg(c.two_J13,ms[1]+ms[2],c.two_J24,ms[3]+ms[4],s.two_L,s.two_L)
            abs(coef)<1e-15 && continue
            leafrows=ntuple(a->view(D.leaf_states(t,ns[a],js[a],ms[a]),indices[a],:),4)
            v=kron(leafrows...)
            mul!(row,transpose(view(U,c.offset+1:c.offset+length(v),:)),v,sign*coef,1.0)
        end
        row
    end
    evaluate
end

function verify(N)
    start=time();phases=Dict{String,Float64}()
    phases["prepare_exact_L_coordinates"]=@elapsed begin
        s=D.build_sector(N;two_L=4)
        U=D.compact_isometry(s;C=1,X1=1,X2=1,X=1)
        Umat=apply(U,Matrix{Float64}(I,size(U,2),size(U,2)))
    end
    evaluator=coordinate_evaluator(s,Umat)
    # Check coordinate ordering against independent complete Fock isometry at N4.
    coordinate_error=0.0
    if N==4
        basis,embed=F.isometry(s); ref=embed*Umat
        coordinate_error=maximum(norm(evaluator(basis[i])-ref[i,:]) for i in eachindex(basis))
        @assert coordinate_error<1e-10
    end
    ps,paths=candidates(N,2); shuffle!(MersenneTwister(947),paths)
    d=size(U,2);Q=zeros(d,d);rank=0;tested=0;nonzero=0
    accepted=Vector{Vector{Int}}();cache=Dict{Int,Vector{Float64}}()
    expected=N==4 ? 4 : 43
    phases["explicit_pair_generation_and_rank"]=@elapsed begin
        for path in paths
            tested+=1; v=pairproduct(ps[path]); isempty(v) && continue
            @assert raising_check(N,v,1) && raising_check(N,v,2)
            x=zeros(d)
            for (state,coef) in v
                row=get!(() -> evaluator(state),cache,state)
                axpy!(coef,row,x)
            end
            norm(x)>1e-10 || continue; nonzero+=1
            x ./= norm(x)
            for _ in 1:2
                if rank>0; x .-= view(Q,:,1:rank)*(transpose(view(Q,:,1:rank))*x); end
            end
            scale=norm(x)
            if scale>1e-9
                rank+=1; Q[:,rank]=x/scale;push!(accepted,copy(path))
                println("N=$N tested=$tested pair_rank=$rank");flush(stdout)
            end
            # N4 exhausts every monomial; N6 sufficiency is certified by the independent
            # reference rank and Casimir subspace equality below, not sampling alone.
            N==6 && rank==expected && break
        end
    end
    Q=Q[:,1:rank]
    checks=Dict("coordinate_error_N4"=>coordinate_error,"orthogonality"=>norm(Q'*Q-I))
    phases["spectrum_and_C2_reference"]=@elapsed begin
        H=D.hamiltonian(s,-0.9437;compact=true,isometry=U)
        C=IsometryAction(D.so5_casimir(s),U)
        reduced=Q'*apply(H,Q);ev=eigen(Hermitian(reduced));V=Q*ev.vectors
        checks["H_residual"]=norm(apply(H,V)-V*Diagonal(ev.values))
        checks["C2_residual"]=norm(apply(C,Q))
        c=eigen(Hermitian(apply(C,Matrix{Float64}(I,d,d))))
        z=c.vectors[:,findall(x->abs(x)<1e-8,c.values)]
        @assert rank==size(z,2)==expected
        checks["singlet_projector_error"]=norm(Q*Q'-z*z')
        checks["complete_spectrum_error"]=maximum(abs.(ev.values-eigvals(Hermitian(z'*apply(H,z)))))
        B=Umat*V
        checks["uncompressed_H_residual"]=norm(apply(D.hamiltonian(s,-0.9437),B)-B*Diagonal(ev.values))
        checks["uncompressed_C2_residual"]=norm(apply(D.so5_casimir(s),B))
        @assert maximum(values(checks))<2e-8
    end
    young=Dict{String,Any}()
    if N==6
        phases["SU4_branch_mixing_check"]=@elapsed begin
            B=Umat*Q
            c4=zeros(ComplexF64,rank,rank)
            for f in 1:4,g in 1:4
                Fmat=zeros(4,4); Fmat[f,g]=1
                shift=D.SO5_CHARGES[f].-D.SO5_CHARGES[g]
                target=D.observable_sector(s;q1=shift[1],q2=shift[2])
                Y=apply(D.flavour_charge(s,target,Fmat),B)
                c4 .+= Y'*Y
            end
            c4 .-= (2N)^2/4 .* Matrix{Float64}(I,rank,rank)
            cf=eigen(Hermitian(c4));labels=round.(Int,cf.values)
            @assert maximum(abs.(cf.values-labels))<1e-8
            @assert all(x->x in (0,12,32,60),labels)
            hd=B'*apply(D.BlockAction(s,1.0,0.0),B)
            hp=B'*apply(D.BlockAction(s,0.0,1.0),B)
            cross=cf.vectors'*hp*cf.vectors
            for a in 1:rank,b in 1:rank
                labels[a]==labels[b] && (cross[a,b]=0)
            end
            dencomm=norm(c4*hd-hd*c4); paircomm=norm(c4*hp-hp*c4)
            @assert dencomm<2e-8
            young=Dict("SU4_quadratic_values"=>sort(unique(labels)),
                "dimensions_after_discrete"=>[count(==(v),labels) for v in sort(unique(labels))],
                "density_C4_commutator"=>dencomm,"pair_C4_commutator"=>paircomm,
                "pair_cross_Young_blocks_norm"=>norm(cross),
                "scope"=>"Young labels distinguish SU4 branches; nonzero pair commutator means they are not independent H blocks")
            println("Young check: $young");flush(stdout)
        end
    end
    phases["total"]=time()-start
    record=Dict("N"=>N,"L"=>2,"coupling"=>-0.9437,"candidate_monomials"=>length(paths),
        "tested_monomials"=>tested,"nonzero_projected"=>nonzero,"pair_span_rank"=>rank,
        "compact_dimension"=>d,"cached_fock_rows"=>length(cache),"checks"=>checks,"phases"=>phases,"young_branch_check"=>young,
        "pair_list"=>[collect(p) for p in ps],"accepted_paths"=>accepted,
        "scope"=>"Independent explicit pair generation, exact internal raising checks, then existing orbital/discrete coordinate projection; NOT a scalable standard-tableau implementation",
        "status"=>"PASS_PAIR_SPAN_AND_COMPLETE_SPECTRUM")
    open(joinpath(@__DIR__,"pair_results_N$(N).toml"),"w") do io; TOML.print(io,record); end
    println("PASS N=$N rank=$rank checks=$checks phases=$phases");flush(stdout)
end
for n in parse.(Int,ARGS); verify(n); end
