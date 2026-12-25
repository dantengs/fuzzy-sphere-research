module SO5DirectFock

using LinearAlgebra, TOML
include(joinpath(@__DIR__, "../../models/SO5DQCP/src/angular.jl"))

export build_target, validate_target, character_singlet_dimension,
       character_singlet_multiplicities, channel_path_count, car

const State = UInt64
const VectorF = Dict{State,Float64}
const JTERMS = ((0,2,1.0),(1,3,1.0),(2,0,-1.0),(3,1,-1.0))

# Operators are written left to right. The rightmost one acts first.
function car(s::State, ops)
    sign = 1
    for (create, mode) in reverse(ops)
        bit = State(1) << mode
        occupied = (s & bit) != 0
        occupied == create && return s, 0
        isodd(count_ones(s & (bit-1))) && (sign = -sign)
        s ⊻= bit
    end
    s, sign
end

function prune!(v::VectorF; tol=1e-12)
    filter!(p -> abs(p.second)>tol, v)
    v
end
function pair_multiplet(N, ell)
    out = Dict{Int,VectorF}()
    for mu in -ell:ell
        v = VectorF()
        for a in 0:N-1, b in 0:N-1
            z = cg(N-1,2a-N+1,N-1,2b-N+1,2ell,2mu)
            abs(z)<1e-14 && continue
            for (f,g,j) in JTERMS
                s,sign = car(0x0000000000000000, ((true,4a+f),(true,4b+g)))
                sign==0 || (v[s]=get(v,s,0.0)+z*j*sign)
            end
        end
        out[mu]=prune!(v)
    end
    out
end

function wedge(a::State,b::State)
    a & b != 0 && return a,0
    parity = 0
    x=a
    while x!=0
        i=trailing_zeros(x)
        parity += count_ones(b & ((State(1)<<i)-1))
        x &= x-1
    end
    a|b, isodd(parity) ? -1 : 1
end
function couple(A,la,B,lb,L)
    out = Dict{Int,VectorF}()
    for M in -L:L
        v=VectorF()
        for ma in -la:la
            mb=M-ma
            abs(mb)>lb && continue
            z=cg(2la,2ma,2lb,2mb,2L,2M)
            abs(z)<1e-14 && continue
            for (a,x) in A[ma], (b,y) in B[mb]
                s,sign=wedge(a,b)
                sign==0 || (v[s]=get(v,s,0.0)+sign*z*x*y)
            end
        end
        out[M]=prune!(v)
    end
    out
end

dot_sparse(a::VectorF,b::VectorF) = sum(x*get(b,s,0.0) for (s,x) in a; init=0.0)
norm_sparse(a::VectorF)=sqrt(dot_sparse(a,a))
function add_scaled!(a::VectorF,b::VectorF,c; trim=true)
    for (s,x) in b
        a[s]=get(a,s,0.0)+c*x
    end
    trim && prune!(a)
    a
end
function accept!(basis::Vector{VectorF}, candidate::VectorF; tol=1e-9)
    n=norm_sparse(candidate)
    n<tol && return false
    v=Dict(s=>x/n for (s,x) in candidate)
    for _ in 1:2, b in basis
        add_scaled!(v,b,-dot_sparse(b,v))
    end
    n=norm_sparse(v)
    n<tol && return false
    push!(basis, Dict(s=>x/n for (s,x) in v))
    true
end

function transform_C(s::State,N)
    image=Int[]; occupied=Int[]
    for i in 0:4N-1
        (s & (State(1)<<i))==0 && continue
        push!(occupied,i)
        push!(image,4*(N-1-div(i,4))+mod(i+2,4))
    end
    parity=sum(image[a]>image[b] for a in eachindex(image) for b in a+1:length(image); init=0)
    parity+=sum(image)+count(i->isodd(div(i,4)+(mod(i,4)<2)),occupied)
    result=foldl((b,i)->b|(State(1)<<i),image;init=State(0)) ⊻ ((State(1)<<(4N))-1)
    result, isodd(parity) ? -1 : 1
end
function C_action(v::VectorF,N)
    out=VectorF()
    for (s,x) in v
        t,sign=transform_C(s,N)
        out[t]=get(out,t,0.0)+sign*x
    end
    prune!(out)
end

"""Exhaust all pair-coupling channels. No fixed-M Fock list or global QR is built."""
function build_target(N::Int; L=2, Cplus=true)
    N in (2,4) || throw(ArgumentError("bounded prototype supports N=2 or N=4"))
    allowed=collect((N-1)%2:2:N-1)
    pairs=Dict(ell=>pair_multiplet(N,ell) for ell in allowed)
    singlets=VectorF[]; target=VectorF[]
    attempts=Ref(0); nonzero=Ref(0); t0=time()
    function visit(A,ell,depth)
        if depth==N
            ell==L || return
            attempts[]+=1
            v=A[L]
            norm_sparse(v)>1e-10 || return
            nonzero[]+=1
            accept!(singlets,v)
            if Cplus
                c=C_action(v,N)
                w=copy(v); add_scaled!(w,c,1.0)
                accept!(target,w)
            end
            return
        end
        for p in allowed, J in abs(ell-p):ell+p
            # A remaining pair has angular momentum at most N-1.
            abs(J-L)>(N-depth-1)*(N-1) && continue
            visit(couple(A,ell,pairs[p],p,J),J,depth+1)
        end
    end
    for ell in allowed
        visit(pairs[ell],ell,1)
    end
    Cplus || (target=singlets)
    meta=(N=N,Ne=2N,L=L,allowed=allowed,attempts=attempts[],nonzero=nonzero[],
          singlet_rank=length(singlets),target_rank=length(target),
          stored_fock_states=length(union((collect(keys(v)) for v in target)...)),
          construction_seconds=time()-t0)
    target,meta
end

function raising(v::VectorF,N)
    out=VectorF()
    for (s,x) in v, m in 0:N-2, f in 0:3
        t,sign=car(s,((true,4(m+1)+f),(false,4m+f)))
        sign==0 || (out[t]=get(out,t,0.0)+sign*sqrt((N-1-m)*(m+1))*x)
    end
    out
end
function root_action(v::VectorF,N,terms)
    out=VectorF()
    for (s,x) in v, m in 0:N-1, (f,g,z) in terms
        t,sign=car(s,((true,4m+f),(false,4m+g)))
        sign==0 || (out[t]=get(out,t,0.0)+sign*z*x)
    end
    out
end

function so5_generators()
    x=ComplexF64[0 1;1 0]; y=ComplexF64[0 -im;im 0]
    z=ComplexF64[1 0;0 -1]; e=Matrix{ComplexF64}(I,2,2)
    gammas=(kron(e,x),kron(e,z),kron(x,y),kron(y,y),kron(z,y))
    [-im*(gammas[a]*gammas[b]-gammas[b]*gammas[a])/(4sqrt(2))
     for a in 1:5 for b in a+1:5]
end
function bilinear_action(v,N,T)
    out=Dict{State,ComplexF64}()
    for (s,x) in v, m in 0:N-1, f in 0:3, g in 0:3
        abs(T[f+1,g+1])<1e-15 && continue
        t,sign=car(s,((true,4m+f),(false,4m+g)))
        sign==0 || (out[t]=get(out,t,0im)+sign*T[f+1,g+1]*x)
    end
    out
end
function casimir_action(v,N,generators)
    out=Dict{State,ComplexF64}()
    for T in generators
        mid=bilinear_action(v,N,T)
        y=bilinear_action(mid,N,T)
        for (s,x) in y;out[s]=get(out,s,0im)+x;end
    end
    out
end

# Independent exterior-power character. This counts the SO(5) trivial weight
# after the Weyl denominator, then differences adjacent orbital M weights.
function character_singlet_multiplicities(N,Ne)
    N<=8 || throw(ArgumentError("this direct character enumerator is gated at N<=8"))
    0<=Ne<=4N || throw(ArgumentError("invalid electron count"))
    weights=((1,0),(0,1),(-1,0),(0,-1))
    roots=((1,-1),(0,2),(1,1),(2,0))
    dp=Dict((0,0,0,0)=>1)
    for m in 0:N-1
        next=Dict{NTuple{4,Int},Int}()
        for ((ne,M,x,y),v) in dp, bits in 0:15
            n=count_ones(bits); ne+n<=Ne || continue
            dx=sum(weights[f+1][1] for f in 0:3 if (bits>>f)&1==1;init=0)
            dy=sum(weights[f+1][2] for f in 0:3 if (bits>>f)&1==1;init=0)
            key=(ne+n,M+(2m-N+1)*n,x+dx,y+dy)
            next[key]=get(next,key,0)+v
        end
        dp=next
    end
    function at_M(M)
        total=0
        for mask in 0:15
            x=sum(roots[i][1] for i in 1:4 if (mask>>(i-1))&1==1;init=0)
            y=sum(roots[i][2] for i in 1:4 if (mask>>(i-1))&1==1;init=0)
            total+=(-1)^count_ones(mask)*get(dp,(Ne,2M,x,y),0)
        end
        total
    end
    max_L=N*(N-1)
    Dict(L=>at_M(L)-at_M(L+1) for L in 0:max_L if at_M(L)-at_M(L+1)>0)
end
character_singlet_dimension(N,L)=get(character_singlet_multiplicities(N,2N),L,0)

"""Angular coupling path census only; no Fock candidates are generated."""
function channel_path_count(N,L)
    allowed=collect((N-1)%2:2:N-1)
    counts=Dict(ell=>big(1) for ell in allowed)
    for _ in 2:N
        next=Dict{Int,BigInt}()
        for (J,n) in counts, ell in allowed, K in abs(J-ell):J+ell
            next[K]=get(next,K,big(0))+n
        end
        counts=next
    end
    get(counts,L,big(0))
end

function quartics(N,kind)
    ops=Tuple{Float64,NTuple{4,Tuple{Bool,Int}}}[]
    top(a,b)=sqrt(binomial(N-1,a)*binomial(N-1,b)/binomial(2N-2,a+b))
    for a in 0:N-1,b in 0:N-1,c in 0:N-1
        d=a+b-c
        0<=d<N || continue
        coef=top(a,b)*top(d,c)
        if kind==:density
            for f in 0:3,g in 0:3
                push!(ops,(coef,((true,4a+f),(true,4b+g),(false,4c+g),(false,4d+f))))
            end
        else
            for (f,g) in ((2,0),(3,1)), (h,k) in ((0,2),(1,3))
                push!(ops,(coef,((true,4a+f),(true,4b+g),(false,4c+h),(false,4d+k))))
            end
        end
    end
    ops
end
function apply_terms(v::VectorF,terms;deadline=Inf,
                     max_rss_bytes=typemax(Int),max_output_entries=5_000_000)
    out=VectorF()
    operations=0
    for (s,x) in v, (coef,ops) in terms
        t,sign=car(s,ops)
        sign==0 || (out[t]=get(out,t,0.0)+sign*coef*x)
        operations+=1
        if operations%8192==0
            time()>deadline && throw(ArgumentError("Fock H action time budget"))
            Sys.maxrss()>max_rss_bytes && throw(ArgumentError("Fock H action RSS budget"))
            length(out)>max_output_entries &&
                throw(ArgumentError("Fock H action sparse-entry budget"))
        end
    end
    length(out)>max_output_entries &&
        throw(ArgumentError("Fock H action sparse-entry budget"))
    out
end

function checked_hermitian(raw::AbstractMatrix; label="H", atol=2e-10)
    defect=norm(raw-raw')
    defect<=atol || throw(ArgumentError("$label raw projected matrix is not Hermitian: defect=$defect"))
    Matrix(Symmetric(0.5*(raw+raw'))),defect
end

"""H is evaluated on target basis columns in sparse physical Fock coordinates."""
function validate_target(basis, N; coupling=-0.9437, reference=nothing,
                         deadline=Inf,max_rss_bytes=typemax(Int),
                         max_output_entries=5_000_000)
    d=length(basis)
    t0=time()
    hdterms=quartics(N,:density); hpterms=quartics(N,:pair)
    hdcols=[apply_terms(v,hdterms;deadline,max_rss_bytes,max_output_entries)
            for v in basis]
    hpcols=[apply_terms(v,hpterms;deadline,max_rss_bytes,max_output_entries)
            for v in basis]
    action_seconds=time()-t0
    Hd_raw=[dot_sparse(basis[i],hdcols[j]) for i in 1:d,j in 1:d]
    Hp_raw=[dot_sparse(basis[i],hpcols[j]) for i in 1:d,j in 1:d]
    _,hd_defect=checked_hermitian(Hd_raw;label="Hd")
    _,hp_defect=checked_hermitian(Hp_raw;label="Hp")
    Hraw=Hd_raw+coupling*Hp_raw
    H,h_defect=checked_hermitian(Hraw;label="H")
    columns=VectorF[]
    for j in 1:d
        v=copy(hdcols[j]);add_scaled!(v,hpcols[j],coupling;trim=false);push!(columns,v)
    end
    energies=eigvals(Symmetric(H))
    residual=0.0
    for j in 1:d
        r=copy(columns[j])
        for i in 1:d
            add_scaled!(r,basis[i],-H[i,j];trim=false)
        end
        residual+=norm_sparse(r)^2
    end
    residual=sqrt(residual)
    generators=so5_generators()
    function action_residual(cols)
        h=[dot_sparse(basis[i],cols[j]) for i in 1:d,j in 1:d]
        sumval=0.0
        for j in 1:d
            r=copy(cols[j])
            for i in 1:d;add_scaled!(r,basis[i],-h[i,j];trim=false);end
            sumval+=norm_sparse(r)^2
        end
        sqrt(sumval)
    end
    checks=Dict(
        "orthogonality"=>norm([dot_sparse(a,b) for a in basis,b in basis]-I),
        "raising"=>sqrt(sum(norm_sparse(raising(v,N))^2 for v in basis)),
        "root_1"=>sqrt(sum(norm_sparse(root_action(v,N,((0,1,1.0),(3,2,-1.0))))^2 for v in basis)),
        "root_2"=>sqrt(sum(norm_sparse(root_action(v,N,((1,3,1.0),)))^2 for v in basis)),
        "C2"=>sqrt(sum(sum(abs2,x for x in values(casimir_action(v,N,generators))) for v in basis)),
        "C_plus"=>sqrt(sum(norm_sparse(add_scaled!(C_action(v,N),v,-1.0))^2 for v in basis)),
        "Hd_residual"=>action_residual(hdcols),
        "Hp_residual"=>action_residual(hpcols),
        "H_residual"=>residual,
        "Hd_hermiticity_raw"=>hd_defect,
        "Hp_hermiticity_raw"=>hp_defect,
        "H_hermiticity_raw"=>h_defect)
    reference===nothing || (checks["spectrum_reference"]=maximum(abs.(energies-reference)))
    (energies=energies,checks=checks,H_action_seconds=action_seconds,
     validation_seconds=time()-t0-action_seconds)
end

end
