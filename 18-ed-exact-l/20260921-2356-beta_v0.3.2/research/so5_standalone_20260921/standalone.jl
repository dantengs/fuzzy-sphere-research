# Independent singlet construction. No SO5DQCP, FuzzySphereCore, old isometry,
# old H, Casimir projector or cached production basis is loaded here.
using LinearAlgebra, SparseArrays, Random, TOML, Serialization
BLAS.set_num_threads(parse(Int,get(ENV,"PROBE_BLAS_THREADS","4")))
const WEIGHTS=((1,0),(0,1),(-1,0),(0,-1))
const ROOTS=((1,-1),(0,2),(1,1),(2,0))
const DEN=[(sum(ROOTS[i][1] for i in 1:4 if (mask>>(i-1))&1==1;init=0),
 sum(ROOTS[i][2] for i in 1:4 if (mask>>(i-1))&1==1;init=0),(-1)^count_ones(mask)) for mask in 0:15]
const LOCAL=[[(bits,sum(WEIGHTS[f+1][1] for f in 0:3 if bits>>f&1==1;init=0),
 sum(WEIGHTS[f+1][2] for f in 0:3 if bits>>f&1==1;init=0)) for bits in 0:15 if count_ones(bits)==n] for n in 0:4]
const ASSEMBLY_STATS=Dict{String,Any}()
struct Group
    occupation::Vector{Int}
    states::Vector{Int}
    basis::Matrix{Float64}
    offset::Int
end
function fermions(state,ops)
    sign=1
    for (create,mode) in Iterators.reverse(ops)
        occupied=(state>>mode)&1
        occupied==(create ? 1 : 0) && return (0,0)
        isodd(count_ones(state&((1<<mode)-1))) && (sign=-sign)
        state ⊻= 1<<mode
    end
    state,sign
end
function localmultiplicity(occupation)
    weights=Dict((0,0)=>1)
    for n in occupation
        next=Dict{Tuple{Int,Int},Int}()
        for ((x,y),v) in weights,(_,dx,dy) in LOCAL[n+1]
            key=(x+dx,y+dy);next[key]=get(next,key,0)+v
        end
        weights=next
    end
    sum(sign*get(weights,(x,y),0) for (x,y,sign) in DEN)
end
function occupations(N,M)
    result=Vector{Vector{Int}}();w=zeros(Int,N)
    function visit(k,particles,magnetic)
        if k==N
            0<=particles<=4 && magnetic==(2k-N-1)*particles || return
            w[k]=particles;push!(result,copy(w));return
        end
        for n in max(0,particles-4*(N-k)):min(4,particles)
            w[k]=n;visit(k+1,particles-n,magnetic-(2k-N-1)*n)
        end
    end
    visit(1,2N,2M);result
end
function fockstates(w)
    result=Int[];N=length(w)
    function visit(k,bits,x,y)
        if k>N
            x==y==0 && push!(result,bits);return
        end
        abs(x)+abs(y)>sum(min(n,4-n) for n in w[k:end]) && return
        for (b,dx,dy) in LOCAL[w[k]+1];visit(k+1,bits|(b<<(4(k-1))),x+dx,y+dy);end
    end
    visit(1,0,0,0);sort!(result)
end
function pairvector(w,rng)
    filled=0;labels=Int[]
    for (i,n) in enumerate(w)
        if n==4; filled |= 15<<(4(i-1))
        else;append!(labels,fill(i-1,n));end
    end
    shuffle!(rng,labels);v=Dict(filled=>1)
    for j in 1:2:length(labels)
        m,n=labels[j:j+1];next=Dict{Int,Int}()
        for (state,c) in v,(f,g,coef) in ((0,2,1),(1,3,1),(2,0,-1),(3,1,-1))
            out,sign=fermions(state,((true,4m+f),(true,4n+g)))
            sign==0 && continue
            next[out]=get(next,out,0)+c*sign*coef
        end
        filter!(p->p.second!=0,next);v=next
    end
    v
end
function groupbasis(w,expected)
    setup_start=time_ns()
    states=fockstates(w);index=Dict(s=>i for (i,s) in enumerate(states))
    B=zeros(length(states),expected);r=0;attempts=0
    setup_seconds=(time_ns()-setup_start)/1e9;generation_seconds=0.0;reduction_seconds=0.0
    rng=MersenneTwister(123+sum((i+17)^3*n for (i,n) in enumerate(w)))
    while r<expected
        attempts+=1
        attempts<=max(2000,100expected) || error("pair basis did not reach exact multiplicity: $w $r/$expected")
        generation_start=time_ns();v=pairvector(w,rng)
        generation_seconds+=(time_ns()-generation_start)/1e9
        isempty(v) && continue
        reduction_start=time_ns()
        x=zeros(length(states))
        for (s,c) in v;x[index[s]]=c;end
        x ./= norm(x)
        for _ in 1:2
            if r>0;x .-= view(B,:,1:r)*(transpose(view(B,:,1:r))*x);end
        end
        z=norm(x);reduction_seconds+=(time_ns()-reduction_start)/1e9
        z>1e-10 || continue
        r+=1;B[:,r]=x/z
    end
    @assert norm(B'*B-I)<1e-9
    states,B,attempts,setup_seconds,generation_seconds,reduction_seconds
end
function buildbasis(N,M,out)
    groups=Group[];offset=0;attempts=0;peakrows=0;peakrank=0
    setup_seconds=0.0;generation_seconds=0.0;reduction_seconds=0.0
    for (gi,w) in enumerate(occupations(N,M))
        r=localmultiplicity(w);r==0 && continue
        states,B,a,ts,tg,tr=groupbasis(w,r);attempts+=a
        setup_seconds+=ts;generation_seconds+=tg;reduction_seconds+=tr
        push!(groups,Group(w,states,B,offset));offset+=r
        peakrows=max(peakrows,length(states));peakrank=max(peakrank,r)
        if gi%50==0;println("basis N=$N M=$M groups=$(length(groups)) dim=$offset");flush(stdout);end
    end
    metadata=Dict("M"=>M,"groups"=>length(groups),"dimension"=>offset,"candidates"=>attempts,
        "largest_local_Fock_rows"=>peakrows,"largest_local_singlet_rank"=>peakrank,
        "basis_bytes"=>Base.summarysize(groups),"local_coordinate_setup_seconds"=>setup_seconds,
        "candidate_generation_seconds"=>generation_seconds,"local_relation_reduction_seconds"=>reduction_seconds)
    serialize(joinpath(out,"basis_M$(M).jls"),groups)
    println("BASIS_COMPLETE $metadata");flush(stdout)
    groups,metadata
end
dimension(gs)=sum(size(g.basis,2) for g in gs)
function lookup(gs)
    index=Dict{Int,Tuple{Int,Int}}()
    for (gi,g) in enumerate(gs),(row,s) in enumerate(g.states);index[s]=(gi,row);end
    index
end
function transform_C(state,N)
    occupied=[i for i in 0:4N-1 if state>>i&1==1]
    image=[4*(N-1-div(i,4))+mod(i+2,4) for i in occupied]
    parity=sum(image[a]>image[b] for a in eachindex(image) for b in a+1:length(image);init=0)
    parity+=sum(image)+count(i->isodd(div(i,4)+(mod(i,4)<2)),occupied)
    out=foldl((b,i)->b|(1<<i),image;init=0) ⊻ ((1<<(4N))-1)
    out,(-1)^parity
end
function quartics(N,kind)
    ops=Tuple{Float64,NTuple{4,Tuple{Bool,Int}}}[]
    cg(a,b)=sqrt(binomial(N-1,a)*binomial(N-1,b)/binomial(2N-2,a+b))
    for k1 in 0:N-1,k2 in 0:N-1,k3 in 0:N-1
        k4=k1+k2-k3;0<=k4<N || continue
        coefficient=cg(k1,k2)*cg(k4,k3)
        if kind==:density
            for f in 0:3,g in 0:3
                push!(ops,(coefficient,((true,4k1+f),(true,4k2+g),(false,4k3+g),(false,4k4+f))))
            end
        else
            for (f,g) in ((2,0),(3,1)),(h,l) in ((0,2),(1,3))
                push!(ops,(coefficient,((true,4k1+f),(true,4k2+g),(false,4k3+h),(false,4k4+l))))
            end
        end
    end
    ops
end
# Local normal-form/coordinate reduction: B_out' * local fermion action * B_in.
# At no point is the old exact-L basis or its Hamiltonian used.
function assemble(N,source,target,kind)
    index=lookup(target); rows=Int[];cols=Int[];values=Float64[]
    action_seconds=0.0;reduction_seconds=0.0
    ops=kind in (:density,:pair) ? quartics(N,kind) : nothing
    for (gi,g) in enumerate(source)
        action_start=time_ns()
        entries=Dict{Int,Tuple{Vector{Int},Vector{Int},Vector{Float64}}}()
        function put(state,col,value)
            abs(value)<1e-15 && return
            oi,row=index[state]
            rr,cc,vv=get!(() -> (Int[],Int[],Float64[]),entries,oi)
            push!(rr,row);push!(cc,col);push!(vv,value)
        end
        for (col,state) in enumerate(g.states)
            if kind==:C
                next,sign=transform_C(state,N);put(next,col,Float64(sign))
            elseif kind==:raising
                for m in 0:N-2,f in 0:3
                    next,sign=fermions(state,((true,4(m+1)+f),(false,4m+f)))
                    sign==0 || put(next,col,sign*sqrt((N-1-m)*(m+1)))
                end
            else
                for (coefficient,term) in ops
                    next,sign=fermions(state,term)
                    sign==0 || put(next,col,sign*coefficient)
                end
            end
        end
        action_seconds+=(time_ns()-action_start)/1e9
        reduction_start=time_ns()
        for (oi,(rr,cc,vv)) in entries
            o=target[oi]
            localop=sparse(rr,cc,vv,length(o.states),length(g.states))
            reduced=o.basis'*(localop*g.basis)
            for b in axes(reduced,2),a in axes(reduced,1)
                abs(reduced[a,b])<1e-13 && continue
                push!(rows,o.offset+a);push!(cols,g.offset+b);push!(values,reduced[a,b])
            end
        end
        reduction_seconds+=(time_ns()-reduction_start)/1e9
        if gi%50==0;println("assemble $kind group=$gi/$(length(source)) entries=$(length(values))");flush(stdout);end
    end
    ASSEMBLY_STATS[string(kind)]=Dict("local_fermion_action_seconds"=>action_seconds,
        "local_relation_reduction_seconds"=>reduction_seconds)
    sparse(rows,cols,values,dimension(target),dimension(source))
end
function kernel_of_raising(R,k)
    # L+ : M=L -> M=L+1 is surjective. Sparse QR of R' provides the orthogonal
    # complement without a full square Q. k is fixed by the dimension difference.
    f=qr(sparse(transpose(R)))
    seed=zeros(size(R,2),k)
    for i in 1:k;seed[size(R,1)+i,i]=1;end
    Matrix(f.Q*seed)[invperm(f.prow),:]
end
function run(N,out;coupling=-0.9437)
    mkpath(out);phases=Dict{String,Float64}();checks=Dict{String,Float64}();start=time()
    phases["basis_M2_with_local_relation_reduction"]=@elapsed g2,m2=buildbasis(N,2,out)
    phases["basis_M3_with_local_relation_reduction"]=@elapsed g3,m3=buildbasis(N,3,out)
    phases["raising_assembly"]=@elapsed R=assemble(N,g2,g3,:raising)
    phases["exact_L_kernel"]=@elapsed Z=kernel_of_raising(R,dimension(g2)-dimension(g3))
    checks["raising_residual"]=norm(R*Z)
    phases["C_assembly_and_restriction"]=@elapsed begin
        C=assemble(N,g2,g2,:C)
        c=Z'*(C*Z);cf=eigen(Hermitian(c));selected=findall(>(0),cf.values)
        @assert maximum(abs.(abs.(cf.values).-1))<1e-8
        W=Z*cf.vectors[:,selected]
    end
    checks["orthogonality"]=norm(W'*W-I);checks["C_residual"]=norm(C*W-W)
    phases["density_assembly_local_reduction"]=@elapsed Hd=assemble(N,g2,g2,:density)
    phases["pair_assembly_local_reduction"]=@elapsed Hp=assemble(N,g2,g2,:pair)
    phases["target_operator_assembly"]=@elapsed begin
        hd=W'*(Hd*W);hp=W'*(Hp*W);h=hd+coupling*hp
    end
    phases["complete_diagonalization"]=@elapsed eig=eigen(Hermitian(h))
    checks["H_symmetry"]=norm(h-h')
    checks["singlet_M2_H_residual"]=norm((Hd+coupling*Hp)*(W*eig.vectors)-(W*eig.vectors)*Diagonal(eig.values))
    @assert maximum(values(checks))<2e-8
    phases["physics_total_before_microbenchmarks"]=time()-start
    x=randn(MersenneTwister(7),size(h,1));y=similar(x);mul!(y,h,x)
    action_elapsed=@elapsed begin
        for _ in 1:100;mul!(y,h,x);end
    end
    phases["H_action_seconds"]=action_elapsed/100
    phases["total"]=time()-start
    record=Dict("N"=>N,"coupling"=>coupling,"target_dimension"=>size(h,1),
        "singlet_exact_L_before_C"=>size(Z,2),"M2"=>m2,"M3"=>m3,"phases"=>phases,"checks"=>checks,
        "energies"=>eig.values,"status"=>"PASS_STANDALONE_INTERNAL_CHECKS","assembly_details"=>ASSEMBLY_STATS,
        "scope"=>"Occupation-local orthonormal pair basis with local fermion-coordinate relation reduction; no old large-space projection; not an analytic Young/GT straightening implementation",
        "raising_nnz"=>nnz(R),"density_nnz"=>nnz(Hd),"pair_nnz"=>nnz(Hp),"target_operator_bytes"=>Base.summarysize(h))
    open(joinpath(out,"standalone_N$(N).toml"),"w") do io;TOML.print(io,record);end
    serialize(joinpath(out,"operators.jls"),(hd=hd,hp=hp))
    println(record);flush(stdout)
end
if abspath(PROGRAM_FILE)==@__FILE__
    run(parse(Int,ARGS[1]),ARGS[2];coupling=length(ARGS)>2 ? parse(Float64,ARGS[3]) : -0.9437)
end
