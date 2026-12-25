# Independent N=Ne=5 reference. Only model.jl definitions are reused.
include("model.jl")

function assemble(h,v1)
    bs = Basis(Confs(10,[5],[GetNeQNDiag(10)]))
    bs.dim == binomial(10,5) || error("fixed number")
    dense(t) = Matrix(OpMat(Operator(bs,bs,t; red_q=0,sym_q=0); type=Float64))
    H = dense(hamiltonian(5,h,v1))
    L2 = dense(GetL2Terms(5,2))
    X = dense(GetPolTerms(5,2,[0 1;1 0]))
    row(m) = bs.cfgr[GetConfId(bs.cfs,m)]
    # Each doubly occupied orbital contributes a fermion transposition.
    F = zeros(size(H))
    up = sum(1 << (2i) for i in 0:4)
    for m in 0:1023
        count_ones(m) == 5 || continue
        k = GetConfId(bs.cfs,m)
        abs(bs.cffac[k]-1) < 1e-13 || error("configuration phase")
        a,b = m & up, (m >> 1) & up
        F[row((a << 1) | b),row(m)] = (-1)^count_ones(a & b)
    end
    norm(F*F-I) == 0 || error("exchange map")
    # All up, then one down at 0 or 1. Pair sum 1 has symmetric
    # and antisymmetric unit vectors (1,+/-1)/sqrt(2).
    i,j,k = row(up),row(xor(up,3)),row(xor(up,12))
    signs = maximum(abs, (H[i,i], H[j,i]+h, X[j,i]-1,
                          H[k,j]+(9.5-v1)/2))
    signs < 1e-10 || error("assembled signs or offset")
    herm = maximum(A -> norm(A-A'), (H,L2,F,X))
    comm = maximum((norm(H*F-F*H),norm(H*L2-L2*H),norm(F*L2-L2*F)))
    herm < 1e-10 && comm < 1e-9 || error("symmetries")

    # L² and I+F are commuting positive semidefinite operators.
    minimum(eigvals(Symmetric(L2))) >= -1e-9 || error("negative Casimir")
    d,Q = eigen(Symmetric(L2+I+F))
    all(x -> abs(x)<1e-9 || x>1.99,d) || error("ambiguous sector")
    B = Q[:,abs.(d) .< 1e-9]
    norm(B'*B-I)+norm(L2*B)+norm(F*B+B) < 1e-9 || error("odd scalar basis")
    (;bs,H,L2,F,X,B,signs,herm,comm)
end

function lowest(H,B,t)
    isempty(B) && error("missing sector")
    e,V = eigen(Symmetric(B'*H*B))
    U = B*V
    res = norm(H*U-U*Diagonal(e))
    orth = norm(U'*U-I)
    res < 1e-9 && orth < 1e-10 || error("eigensystem")
    eta = res + norm(H-H') + max(1,norm(H))*(orth+10*size(H,1)*eps())
    m = count(x -> x-first(e) <= 2eta,e)
    sep = m == length(e) ? Inf : e[m+1]-e[m]
    a = norm(U[:,1:m]'*t)
    da = sep > 4eta ? orth+2eta/(sep-2eta) : 1.0
    state = sep <= 4eta ? "unresolved" :
            a <= da ? "absent_or_unresolved" :
            m > 1 ? "cluster_only" : "supported"
    (;energy=first(e), dimension=length(e), multiplicity=m, width=e[m]-first(e),
      separation=sep, residual=res, orth, eta, weight=a^2,
      low=max(0,a-da)^2, high=min(1,a+da)^2, state, e,U)
end

function trials(a)
    T = boundary(a.bs,5,[1,2])
    norm(a.L2*T)+norm(a.F*T-T*Diagonal([1,-1])) < 1e-9 || error("trial sector")
    norm(a.X*T-T*Diagonal([5,3])) < 1e-10 || error("trial spinors")
    T
end

function projected(H,g,T,beta)
    # Both columns use the complete fixed-number spectrum.
    W = g.U * (exp.((-beta/2).*g.e) .* (g.U'*T))
    direct = exp((-beta/2)*H)*T
    # Absolute numerical estimates, not certificates. Assume Float64
    # normwise errors of 10 dense accumulation lengths per operation.
    theta = beta/2
    gamma = 10*size(H,1)*eps(Float64)
    M = norm(H)  # Frobenius upper estimate for the operator norm
    # At most five flips and six opposite-flavor pairs of norm V0.
    assembly = norm(H-H') + gamma*(5*3.160 + 6*9.5)
    # Dimensionless perturbation of the direct exponential argument.
    b = theta*assembly + gamma*max(1,theta*M)
    # Hermitian semigroup growth with global minimum uncertainty and
    # perturbation margin. Duhamel gives b*growth for exponential error.
    growth = exp(theta*(g.eta-g.energy)+b)
    function column(j)
        w = W[:,j]
        z = dot(w,w)
        z >= floatmin(Float64) && isfinite(z) || error("metric")
        E = dot(w,H*w)/z
        r = norm(w-direct[:,j])/sqrt(z)
        isfinite(E) && r < 1e-9 || error("projection")
        d = direct[:,j]
        delta = norm(w/sqrt(z)-d/norm(d))
        # Trial and final matvec rounding each contribute gamma.
        # Normalizing can double relative error, and the unit-vector
        # Rayleigh quotient is 2M-Lipschitz. Budget four reductions.
        relative = growth*(b+2gamma)/norm(d)
        u = assembly + 2M*(delta+2relative) + 4gamma*M
        isfinite(u) && u >= 0 || error("finite uncertainty")
        (z,E,r,u)
    end
    p,m = column(1),column(2)
    ugap = p[4]+m[4]
    isfinite(ugap) || error("gap uncertainty")
    (p[1:3]...,m[1:3]...,m[2]-p[2],p[4],m[4],ugap)
end

const contract = "A44F2D47D6242FB23070F7E46E8E5BF1A17552641E7C59B4B43CCE2A8C47327A"
function main(out,source,stage)
    occursin(r"^[0-9a-f]{40}$",source) || error("source pin")
    stage in ("check","0.5","1","2") || error("stage")
    mkdir(out)
    open(joinpath(out,"reference.csv"),"w") do io
        emit(xs...) = println(io,join(xs,","))
        emit("meta",source,contract,VERSION,Base.pkgversion(FuzzifiED),stage,
             5,5,3.160,9.5,2.0,"absolute_total","D","sum_Di_over_sqrt5","half_beta")
        phase = "runtime"
        try
            VERSION == v"1.11.7" && Base.pkgversion(FuzzifiED) == v"2.0.1" ||
                error("version")
            FuzzifiED.SilentStd = true
            BLAS.set_num_threads(1)
            phase = "assembly"
            a = assemble(3.160,2.0)
            emit("assembly",size(a.B,2),a.signs,a.herm,a.comm)
            phase = "trials"
            T = trials(a)
            isempty(a.B) && error("missing odd scalar sector")
            if stage == "check"
                emit("check","pass")
                return
            end
            function record(name,s)
                emit(name,s.energy,s.dimension,s.multiplicity,s.width,s.separation,
                     s.residual,s.orth,s.eta,s.weight,s.low,s.high,s.state)
                flush(io)
            end
            phase = "global"
            g = lowest(a.H,Matrix{Float64}(I,size(a.H)...),T[:,1])
            record(phase,g)
            phase = "odd"
            o = lowest(a.H,a.B,T[:,2])
            record(phase,o)
            phase = "gap"
            gap = o.energy-g.energy
            gap >= -(o.eta+g.eta) || error("ordering")
            emit("gap",gap,o.eta+g.eta)
            phase = "finite"
            beta = parse(Float64,stage)
            emit(phase,beta,beta/2,projected(a.H,g,T,beta)...)
            phase = "support"
            g.state == o.state == "supported" || error("inspect support flags")
            emit("complete")
        catch ex
            emit("failure",phase,replace(sprint(showerror,ex),r"[,\r\n\x22]" => " "))
            rethrow()
        end
    end
end

main(ARGS...)
