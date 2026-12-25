module JointReducedAction

using LinearAlgebra
export cg2, orbital_tensor, density_weights, ReducedHamiltonian, build_action,
       components!, dense_components, coupling

# Doubled-angular-momentum Condon--Shortley CG, using only stdlib arithmetic.
const LOGFACT = cumsum(vcat(0.0, log.(Float64.(1:1024))))
lf(n::Int) = n < 0 ? Inf : LOGFACT[n+1]
phase(n::Int) = isodd(n) ? -1.0 : 1.0
function cg2(a::Int, ma::Int, b::Int, mb::Int, c::Int, mc::Int)
    ma+mb==mc && abs(ma)<=a && abs(mb)<=b && abs(mc)<=c || return 0.0
    abs(a-b)<=c<=a+b && iseven(a+b+c) || return 0.0
    iseven(a+ma) && iseven(b+mb) && iseven(c+mc) || return 0.0
    x=(a+b-c)÷2; y=(a-b+c)÷2; z=(-a+b+c)÷2
    logpref = log(c+1)+lf(x)+lf(y)+lf(z)-lf((a+b+c)÷2+1)
    logpref += lf((a+ma)÷2)+lf((a-ma)÷2)+lf((b+mb)÷2)+lf((b-mb)÷2)
    logpref += lf((c+mc)÷2)+lf((c-mc)÷2)
    lo=max(0,(b-c-ma)÷2,(a+mb-c)÷2)
    hi=min(x,(a-ma)÷2,(b+mb)÷2)
    total=0.0
    for k in lo:hi
        den=lf(k)+lf(x-k)+lf((a-ma)÷2-k)+lf((b+mb)÷2-k)
        den+=lf((c-b+ma)÷2+k)+lf((c-a-mb)÷2+k)
        total += phase(k)*exp(logpref/2-den)
    end
    total
end
cg(L,m,k,q,J,M)=cg2(2L,2m,2k,2q,2J,2M)

"""Frobenius-orthonormal orbital tensor in increasing m order."""
function orbital_tensor(N::Int,k::Int,q::Int)
    0<=k<N && abs(q)<=k || throw(ArgumentError("invalid orbital tensor"))
    t=zeros(N,N); j2=N-1
    for a in 0:N-1,b in 0:N-1
        t[a+1,b+1]=phase(N-1-b)*cg2(j2,2a-j2,j2,j2-2b,2k,2q)
    end
    t
end

maxpaircg(N,m,n)=sqrt(Float64(binomial(big(N-1),m)*binomial(big(N-1),n)/binomial(big(2N-2),m+n)))
"""Hd = sum_k w[k+1] sum_q (-1)^q E_kq E_k,-q - (2N-1)Ne/N."""
function density_weights(N::Int)
    [sum(maxpaircg(N,m,n)^2*t[m+1,m+1]*t[n+1,n+1]
         for m in 0:N-1,n in 0:N-1) for t in (orbital_tensor(N,k,0) for k in 0:N-1)]
end

struct DensityChannel
    J::Int
    k::Int
    coefficient::Float64
    outward::Matrix{Float64}
    inward::Matrix{Float64}
end
struct ReducedHamiltonian <: AbstractMatrix{Float64}
    N::Int
    pairs::Int
    L::Int
    dim::Int
    density::Vector{DensityChannel}
    pair::Vector{Matrix{Float64}}
    normal_shift::Float64
    g::Float64
end
Base.size(A::ReducedHamiltonian)=(A.dim,A.dim)
coupling(A::ReducedHamiltonian,g::Real)=ReducedHamiltonian(A.N,A.pairs,A.L,A.dim,A.density,A.pair,A.normal_shift,Float64(g))

"""
Build a direct reduced Hv from complete CFP matrices, without a many-body
fixed-M space, exact-L matrix, Fock embedding, or stored Hamiltonian.

Angular momenta in dims, parent_dims, D and E keys are ordinary integers.
D[(Lout,Lin,ell)] uses p†=P†/sqrt(8), and E[(Lout,Lin,k)] uses
orbital_tensor above. Both obey <out|T_kq|in>=CG(Lin Min,kq|Lout Mout)*RME.
All symmetry-allowed blocks must exist (including explicit zero matrices).
Input matrices are read-only during actions; each action call owns its scratch.
"""
function build_action(N::Int,p::Int,L::Int,dims,parent_dims,D,E;g::Real=-0.9437)
    p>=0 || throw(ArgumentError("negative pair number"))
    d=get(dims,L,0); d>0 || throw(ArgumentError("target L absent"))
    weights=density_weights(N); channels=DensityChannel[]
    for k in 0:N-1, J in sort!(collect(keys(dims)))
        abs(L-k)<=J<=L+k || continue
        haskey(E,(L,J,k)) && haskey(E,(J,L,k)) || error("missing E block for L=$L J=$J k=$k")
        left=Matrix{Float64}(E[(L,J,k)]); right=Matrix{Float64}(E[(J,L,k)])
        size(left)==(d,dims[J]) && size(right)==(dims[J],d) || error("E block shape mismatch")
        a=sum(phase(q)*cg(J,L-q,k,q,L,L)*cg(L,L,k,-q,J,L-q) for q in -k:k)
        push!(channels,DensityChannel(J,k,weights[k+1]*a,left,right))
    end
    pair=Matrix{Float64}[]; ell=N-1
    if p>0
        for J in sort!(collect(keys(parent_dims)))
            abs(J-ell)<=L<=J+ell || continue
            haskey(D,(L,J,ell)) || error("missing normalized pair block ($L,$J,$ell)")
            block=Matrix{Float64}(D[(L,J,ell)])
            size(block)==(d,parent_dims[J]) || error("pair block shape mismatch")
            push!(pair,block)
        end
    end
    ReducedHamiltonian(N,p,L,d,channels,pair,(2N-1)*2p/N,Float64(g))
end

function components!(yd,yp,A::ReducedHamiltonian,x)
    length(x)==A.dim && length(yd)==A.dim && length(yp)==A.dim || throw(DimensionMismatch())
    # Inputs may alias output, so freeze x before modifying either component.
    xx=copy(x); yd .= -A.normal_shift .* xx; fill!(yp,zero(eltype(yp)))
    for c in A.density
        yd .+= c.coefficient .* (c.outward*(c.inward*xx))
    end
    for D in A.pair
        yp .+= 2 .* (D*(transpose(D)*xx))
    end
    yd,yp
end
function LinearAlgebra.mul!(y::AbstractVector,A::ReducedHamiltonian,x::AbstractVector,alpha::Number=true,beta::Number=false)
    yd=similar(y);yp=similar(y);components!(yd,yp,A,x)
    if iszero(beta)
        y .= alpha .* (yd .+ A.g .* yp)
    else
        y .= alpha .* (yd .+ A.g .* yp) .+ beta .* y
    end
    y
end
function Base.:*(A::ReducedHamiltonian,x::AbstractVector)
    y=zeros(promote_type(Float64,eltype(x)),A.dim);mul!(y,A,x)
end
"""Explicit small-target diagnostic only; production use should call mul!."""
function dense_components(A::ReducedHamiltonian)
    hd=zeros(A.dim,A.dim);hp=similar(hd)
    for i in 1:A.dim
        x=zeros(A.dim);x[i]=1;components!(view(hd,:,i),view(hp,:,i),A,x)
    end
    hd,hp
end

end
