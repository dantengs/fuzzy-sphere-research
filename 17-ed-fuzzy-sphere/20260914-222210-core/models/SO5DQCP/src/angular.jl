# Selected mathematical functions from e55410c FourTowerDQCP.jl; see docs/dqcp-migration.md.

phase(n::Integer) = isodd(n) ? -1.0 : 1.0
triangle(a, b, c) = abs(a-b) <= c <= a+b && iseven(a+b+c)

# -----------------------------------------------------------------------------
# Doubled-argument Wigner algebra (MIT FuzzySphereLDiag convention)
# -----------------------------------------------------------------------------

const _LOGFACT = Float64[0.0]
function logfact(n::Integer)
    n < 0 && return Inf
    while length(_LOGFACT) <= n
        push!(_LOGFACT, _LOGFACT[end] + log(length(_LOGFACT)))
    end
    return _LOGFACT[n+1]
end
logfact(512)

function wigner3j(j1, j2, j3, m1, m2, m3)
    (m1+m2+m3 != 0 || abs(m1)>j1 || abs(m2)>j2 || abs(m3)>j3) && return 0.0
    (isodd(j1+j2+j3) || j3>j1+j2 || j3<abs(j1-j2)) && return 0.0
    parts = (j1+m1,j1-m1,j2+m2,j2-m2,j3+m3,j3-m3)
    any(isodd, parts) && return 0.0
    a,b,c = (j1+j2-j3)÷2,(j1-j2+j3)÷2,(-j1+j2+j3)÷2
    min(a,b,c) < 0 && return 0.0
    triangle_log = logfact(a)+logfact(b)+logfact(c)-logfact((j1+j2+j3)÷2+1)
    numerator = sum(logfact(p÷2) for p in parts)
    isodd(j1-j2-m3) && return 0.0
    prefactor = phase((j1-j2-m3)÷2)*exp(0.5*(triangle_log+numerator))
    zb,zc = (j1-m1)÷2,(j2+m2)÷2
    zd,ze = (j3-j2+m1)÷2,(j3-j1-m2)÷2
    total = 0.0
    for z in max(0,-zd,-ze):min(a,zb,zc)
        total += phase(z)*exp(-(logfact(z)+logfact(a-z)+logfact(zb-z)+
                                logfact(zc-z)+logfact(zd+z)+logfact(ze+z)))
    end
    prefactor*total
end

const _CG = Dict{NTuple{6,Int},Float64}()
function cg(j1,m1,j2,m2,J,M)
    m1+m2 == M || return 0.0
    get!(_CG,(j1,m1,j2,m2,J,M)) do
        phase((j1-j2+M)÷2)*sqrt(J+1.0)*wigner3j(j1,j2,J,m1,m2,-M)
    end
end

const _SIXJ = Dict{NTuple{6,Int},Float64}()
function sixj(j1,j2,j3,j4,j5,j6)
    get!(_SIXJ,(j1,j2,j3,j4,j5,j6)) do
        triangles = ((j1,j2,j3),(j1,j5,j6),(j4,j2,j6),(j4,j5,j3))
        all(t -> triangle(t...), triangles) || return 0.0
        logpref = 0.0
        for (a,b,c) in triangles
            logpref += 0.5*(logfact((a+b-c)÷2)+logfact((a-b+c)÷2)+
                            logfact((-a+b+c)÷2)-logfact((a+b+c)÷2+1))
        end
        lows = ((j1+j2+j3)÷2,(j1+j5+j6)÷2,(j4+j2+j6)÷2,(j4+j5+j3)÷2)
        highs = ((j1+j2+j4+j5)÷2,(j2+j3+j5+j6)÷2,(j3+j1+j6+j4)÷2)
        total = Rational{BigInt}(0)
        for t in maximum(lows):minimum(highs)
            den = BigInt(1)
            for low in lows; den *= factorial(big(t-low)); end
            for high in highs; den *= factorial(big(high-t)); end
            total += Rational{BigInt}((-1)^t*factorial(big(t+1)),den)
        end
        total == 0 && return 0.0
        sign(total)*exp(logpref+Float64(log(abs(numerator(total)))-log(denominator(total))))
    end
end

function ninej(a,b,c,d,e,f,g,h,i)
    lo=max(abs(a-i),abs(b-f),abs(d-h)); hi=min(a+i,b+f,d+h)
    lo>hi && return 0.0
    sum((x+1)*phase(x)*sixj(a,b,c,f,i,x)*sixj(d,e,f,b,x,h)*
        sixj(g,h,i,x,a,d) for x in lo:2:hi)
end

scalar_coef(j1o,j2o,j1i,j2i,L,k) =
    phase((j1i+j2o+L)÷2)*sixj(j1o,j2o,L,j2i,j1i,k)
