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


