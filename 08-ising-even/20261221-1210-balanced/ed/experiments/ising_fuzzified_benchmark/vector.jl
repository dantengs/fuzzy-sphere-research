# Independent vector reference. Include definitions only.
include(joinpath(@__DIR__, "model.jl"))

const VECTOR_CONTRACT =
    "E6DBCDB4DF1CF654E14CCC5CA366E7A9E2942D1682D4D0E8ED5737FFB4927D86"
const ONEGAP_CONTRACT =
    "A44F2D47D6242FB23070F7E46E8E5BF1A17552641E7C59B4B43CCE2A8C47327A"
const ED_BASE = "4b38d211788554bb598158ecfc089fcd439865bc"

requirecheck(ok, msg) = ok || error(msg)
fro(A) = norm(A)

# Apply one fermion operator in ascending orbital/flavor order.
# A zero sign denotes a forbidden operation.
function fermion(mask, p, create)
    bit = 1 << p
    occupied = (mask & bit) != 0
    occupied == create && return (mask, 0)
    sign = isodd(count_ones(mask & (bit-1))) ? -1 : 1
    (xor(mask, bit), sign)
end

function hop(mask, a, i)
    m, s = fermion(mask, i, false)
    s == 0 && return (mask, 0)
    m, r = fermion(m, a, true)
    (m, s*r)
end

# Ordered distinguishable-spin orbital pair space.
function paircheck()
    index(i,j) = 5i+j+1
    P4 = zeros(25,25)
    P3 = zeros(25,25)
    R = zeros(25,25)
    Z = zeros(25,25)
    for i in 0:4, j in 0:4
        k = index(i,j)
        Z[k,k] = i+j-4
        if i < 4
            R[index(i+1,j),k] = sqrt((4-i)*(i+1))
        end
        if j < 4
            R[index(i,j+1),k] = sqrt((4-j)*(j+1))
        end
    end
    for q in 0:8
        a = collect(max(0,q-4):min(4,q))
        ids = [index(i,q-i) for i in a]
        y = [sqrt(binomial(4,i)*binomial(4,q-i)) for i in a]
        z = (2 .* a .- q) .* y
        P4[ids,ids] = y*y'/dot(y,y)
        if !iszero(norm(z))
            P3[ids,ids] = z*z'/dot(z,z)
        end
    end
    C = R'*R + Z*Z + Z
    Q = Matrix{Float64}(I,25,25) - P4 - P3
    # Remaining pair irreps are J=0,1,2.
    d = eigvals(Symmetric(C))
    for j in 0:4
        requirecheck(count(x -> abs(x-j*(j+1)) < 1e-9,d) == 2j+1,
                     "pair Casimir multiplicity")
    end
    e = maximum((
        norm(R*R'-R'*R-2Z),
        norm(P4-P4'), norm(P3-P3'),
        norm(P4*P4-P4), norm(P3*P3-P3),
        norm(P4*P3), norm(Q*Q-Q),
        norm(C*P4-20P4), norm(C*P3-12P3),
        norm(C*(C-2I)*(C-6I)*Q),
        abs(tr(P4)-9), abs(tr(P3)-7), abs(tr(Q)-9)
    ))
    requirecheck(e < 1e-9, "pair projector completeness")
    (9.5P4 + 2.0P3, e)
end

function assembly()
    bs = Basis(Confs(10,[5],[GetNeQNDiag(10)]))
    n = bs.dim
    requirecheck(n == binomial(10,5), "fixed-number dimension")
    dense(t) = Matrix(OpMat(Operator(bs,bs,t; red_q=0,sym_q=0);
                            type=Float64))
    H = dense(hamiltonian(5,3.160,2.0))
    L2 = dense(GetL2Terms(5,2))
    X = dense(GetPolTerms(5,2,[0 1;1 0]))
    requirecheck(all(A -> size(A)==(n,n) && all(isfinite,A),
                     (H,L2,X)), "operator shape or finiteness")

    masks = zeros(Int,n)
    seen = falses(n)
    row(m) = bs.cfgr[GetConfId(bs.cfs,m)]
    for m in 0:1023
        count_ones(m) == 5 || continue
        k = GetConfId(bs.cfs,m)
        r = bs.cfgr[k]
        requirecheck(1 <= r <= n && !seen[r], "configuration bijection")
        requirecheck(abs(bs.cffac[k]-1) < 1e-13, "configuration phase")
        seen[r] = true
        masks[r] = m
    end
    requirecheck(all(seen), "incomplete fixed-number basis")

    U, pairerror = paircheck()
    F = zeros(n,n)
    R = zeros(n,n)
    X0 = zeros(n,n)
    H0 = zeros(n,n)
    mz = zeros(Int,n)
    up = sum(1 << (2i) for i in 0:4)

    for (k,m) in enumerate(masks)
        a = m & up
        b = (m >> 1) & up
        F[row((a << 1) | b),k] = isodd(count_ones(a & b)) ? -1 : 1
        for i in 0:4, f in 0:1
            p = 2i+f
            ((m >> p) & 1) == 1 || continue
            mz[k] += i-2
            dest, s = hop(m,2i+1-f,p)
            if s != 0
                X0[row(dest),k] += s
            end
            if i < 4
                dest, s = hop(m,p+2,p)
                if s != 0
                    R[row(dest),k] += s*sqrt((4-i)*(i+1))
                end
            end
        end

        # Rightmost annihilation acts first.
        for i in 0:4, j in 0:4
            m1, s1 = fermion(m,2i,false)
            s1 == 0 && continue
            m2, s2 = fermion(m1,2j+1,false)
            s2 == 0 && continue
            for a0 in max(0,i+j-4):min(4,i+j)
                b0 = i+j-a0
                m3, s3 = fermion(m2,2b0+1,true)
                s3 == 0 && continue
                m4, s4 = fermion(m3,2a0,true)
                s4 == 0 && continue
                H0[row(m4),k] += s1*s2*s3*s4*U[5a0+b0+1,5i+j+1]
            end
        end
    end
    H0 .-= 3.160 .* X0
    Z = Diagonal(Float64.(mz))
    C = R'*R + Z*Z + Z
    signs = maximum((norm(H-H0), norm(X-X0), norm(L2-C)))
    requirecheck(signs < 1e-9, "independent operator reconstruction")
    herm = maximum(A -> norm(A-A'), (H,L2,F,X))
    algebra = maximum((
        norm(F*F-I), norm(R*R'-R'*R-2Z),
        norm(Z*R-R*Z-R), norm(F*R-R*F),
        norm(F*Z-Z*F), norm(C-C')
    ))
    comm = maximum((
        norm(H*F-F*H), norm(H*L2-L2*H),
        norm(F*L2-L2*F), norm(H*Z-Z*H),
        norm(H*R-R*H), norm(L2*Z-Z*L2)
    ))
    requirecheck(herm < 1e-10 && algebra < 1e-9 && comm < 1e-9,
                 "symmetry or angular momentum algebra")
    requirecheck(minimum(eigvals(Symmetric(L2))) >= -1e-9,
                 "negative Casimir")

    # Independent representation count at fixed exchange parity.
    # Each odd spin-L irrep contributes one state at every |M| <= L.
    function oddcount(m)
        ids = findall(==(m),mz)
        x = length(ids)-tr(F[ids,ids])
        requirecheck(isinteger(x) && iseven(Int(x)), "parity dimension")
        Int(x) ÷ 2
    end
    expected = oddcount(1)-oddcount(2)
    requirecheck(expected > 0, "empty vector representation")

    # At M=0 the shifted Casimir is L(L+1) in odd parity
    # and L(L+1)+1 in even parity. Only odd L=1 gives 2.
    ids = findall(iszero,mz)
    K = L2[ids,ids] + (I+F[ids,ids])/2
    d, V = eigen(Symmetric(K))
    requirecheck(all(x -> abs(x-2)<1e-9 || abs(x-2)>0.99,d),
                 "ambiguous sector")
    selected = abs.(d .- 2) .< 1e-9
    requirecheck(count(selected) == expected, "sector completeness")
    B = zeros(n,expected)
    B[ids,:] = V[:,selected]
    sector = maximum((
        norm(B'*B-I), norm(L2*B-2B),
        norm(F*B+B), norm(Z*B),
        norm(R'*R*B-2B), norm(R*R'*B-2B)
    ))
    requirecheck(sector < 1e-9, "sector basis")
    (;bs,H,L2,F,X,R,Z,B,masks,signs,herm,algebra,comm,
      pairerror,sector,expected)
end

function vectortrial(a)
    # Construct every D_i directly using creation operators.
    # Reverse application gives the ascending ordered product.
    n = length(a.masks)
    D = zeros(n,5)
    for bits in 0:31
        for i in 0:4
            mask = 0
            amp = 1.0
            for j in 4:-1:0
                f = (bits >> j) & 1
                mask, s = fermion(mask,2j+f,true)
                amp *= s * ((i == j && f == 1) ? -1.0 : 1.0)
            end
            r = a.bs.cfgr[GetConfId(a.bs.cfs,mask)]
            D[r,i+1] += amp/sqrt(32.0)
        end
    end
    t = D*collect(-2.0:2.0)/sqrt(10.0)
    inherited = boundary(a.bs,5,[3])[:,1]
    # Direct equality fixes global phase as well as relative signs.
    phase = max(norm(D'*D-I),norm(t-inherited))
    requirecheck(phase < 1e-10, "trial phase or component Gram matrix")
    charge = maximum((
        abs(dot(t,t)-1), norm(a.X*t-3t),
        norm(a.F*t+t), norm(a.Z*t), norm(a.L2*t-2t),
        norm(a.R'*(a.R*t)-2t), norm(a.R*(a.R'*t)-2t),
        norm(a.R*(a.R*t)), norm(a.R'*(a.R'*t)),
        norm(t-a.B*(a.B'*t))
    ))
    requirecheck(charge < 1e-9, "trial quantum numbers or support")
    (;t,phase,charge)
end

function numerical(a)
    H,B = a.H,a.B
    n = size(H,1)
    gamma = 10n*eps(Float64)
    M = fro(H)
    A = fro(H-H') + gamma*(5*3.160+6*9.5)
    raw = B'*H*B
    K = Matrix(Symmetric(raw))
    # Intertwining defect includes residual sector leakage.
    leak = fro(H*B-B*K)
    ob = fro(B'*B-I)
    requirecheck(leak < 1e-9 && ob < 1e-10, "sector restriction")
    # Additional allowance for restriction, basis and arithmetic.
    Ar = A + leak + fro(raw-raw') + max(1.0,M)*(ob+gamma)
    requirecheck(all(isfinite,(M,A,Ar)) && M > 0 && Ar >= A,
                 "assembly budget")
    (;K,gamma,M,A,Ar,leak,ob)
end

function lowestvector(a,t,p)
    e,V = eigen(Symmetric(p.K))
    U = a.B*V
    requirecheck(!isempty(e) && all(isfinite,e) && all(isfinite,U),
                 "vector eigensystem")
    res = norm(a.H*U-U*Diagonal(e))
    orth = norm(U'*U-I)
    requirecheck(res < 1e-9 && orth < 1e-10, "eigensystem residual")
    eta = res + p.Ar + max(1.0,p.M)*(orth+p.gamma)
    requirecheck(isfinite(eta) && eta >= 0, "asymptotic uncertainty")
    m = count(x -> x-first(e) <= 2eta,e)
    sep = m == length(e) ? Inf : e[m+1]-e[m]
    width = e[m]-first(e)
    coeff = U'*t
    requirecheck(abs(dot(coeff,coeff)-1) < 1e-9, "spectral completeness")
    amp = norm(coeff[1:m])
    da = sep > 4eta ?
         orth+p.ob+2p.gamma+2eta/(sep-2eta) : 1.0
    state = sep <= 4eta ? "unresolved" :
            amp <= da ? "absent_or_unresolved" :
            m > 1 ? "cluster_only" : "supported"
    low = max(0.0,amp-da)^2
    high = min(1.0,amp+da)^2
    weight = amp^2
    requirecheck(all(isfinite,(width,weight,low,high)) &&
                 0 <= low <= high <= 1 && weight <= 1+1e-9,
                 "support interval")
    (;energy=first(e),dimension=length(e),multiplicity=m,width,
      separation=sep,residual=res,orth,eta,weight,low,high,state,e,U)
end

function projectedvector(a,t,p,s,beta)
    theta = beta/2
    # Complete vector sector only. All coherent components are retained.
    w = s.U*(exp.((-theta).*s.e) .* (s.U'*t))
    d = a.B*(exp((-theta)*p.K)*(a.B'*t))
    z = dot(w,w)
    nd = norm(d)
    requirecheck(isfinite(z) && z >= floatmin(Float64) &&
                 isfinite(nd) && nd >= sqrt(floatmin(Float64)),
                 "projected metric")
    E = dot(w,a.H*w)/z
    r = norm(w-d)/sqrt(z)
    delta = norm(w/sqrt(z)-d/nd)
    requirecheck(isfinite(E) && isfinite(delta) && r < 1e-9,
                 "projection disagreement")
    # Both paths act within the same complete invariant sector.
    # Its lowest energy controls the reduced semigroup growth.
    gamma,M = p.gamma,p.M
    b = theta*p.Ar + gamma*max(1.0,theta*M)
    growth = exp(theta*(s.eta-s.energy)+b)
    # Include restriction/lifting products and the measured trial defect.
    trialdefect = norm(t-a.B*(a.B'*t))
    relative = growth*(b+4gamma+2p.ob+trialdefect)/nd
    u = p.Ar + 2M*(delta+2relative) + 4gamma*M
    # Absolute squared-norm uncertainty from direct-vector discrepancy.
    dw = norm(w-d) + growth*(b+4gamma+2p.ob+trialdefect)
    uz = (2sqrt(z)+dw)*dw + gamma*z
    requirecheck(all(isfinite,(b,growth,relative,u,uz)) &&
                 growth > 0 && u >= 0 && uz >= 0,
                 "finite uncertainty")
    requirecheck(E >= s.energy-(u+s.eta), "variational ordering")
    (;z,E,r,u,uz,delta)
end

function vector_main(args)
    length(args) == 3 || error("arguments")
    out,source,stage = args
    requirecheck(isabspath(out) && !ispath(out), "new absolute directory")
    requirecheck(occursin(r"\A[0-9a-f]{40}\z",source), "source pin")
    requirecheck(stage in ("check","0.5","1","2"), "stage")
    mkdir(out)
    filename = stage == "check" ? "check.csv" : "reference.csv"
    open(joinpath(out,filename),"w") do io
        function emit(xs...)
            println(io,join(xs,","))
            flush(io)
        end
        phase = "runtime"
        try
            emit("meta",source,VECTOR_CONTRACT,VERSION,
                 Base.pkgversion(FuzzifiED),stage,5,5,"3.160","9.5","2.0",
                 "absolute_total","sum_mi_Di_over_sqrt10","half_beta",
                 1,0,-1,ED_BASE,ONEGAP_CONTRACT)
            requirecheck(VERSION == v"1.11.7" &&
                         Base.pkgversion(FuzzifiED) == v"2.0.1",
                         "version")
            requirecheck(Threads.nthreads() == 1, "Julia thread count")
            FuzzifiED.SilentStd = true
            BLAS.set_num_threads(1)
            requirecheck(BLAS.get_num_threads() == 1, "BLAS thread count")

            phase = "assembly"
            a = assembly()
            emit("assembly",size(a.H,1),size(a.B,2),a.expected,
                 a.signs,a.herm,a.comm,a.pairerror,a.algebra,a.sector)
            phase = "trial"
            trial = vectortrial(a)
            emit("trial",trial.phase,trial.charge)
            phase = "restriction"
            p = numerical(a)
            emit("restriction",p.leak,p.ob,p.gamma,p.M,p.A,p.Ar)

            if stage == "check"
                emit("check","pass")
                return true
            end

            phase = "vector"
            s = lowestvector(a,trial.t,p)
            emit("vector",s.energy,s.dimension,s.multiplicity,s.width,
                 s.separation,s.residual,s.orth,s.eta,s.weight,
                 s.low,s.high,s.state,3*s.multiplicity)
            phase = "support"
            requirecheck(s.state == "supported", "inspect support flags")

            phase = "finite"
            beta = parse(Float64,stage)
            f = projectedvector(a,trial.t,p,s,beta)
            emit("finite",beta,beta/2,f.z,f.E,f.r,f.u,f.uz,f.delta)
            emit("complete")
            return true
        catch
            try
                emit("failure",phase,"rejected")
            catch marker_error
                @error "CSV failure marker write failed" exception=(marker_error,catch_backtrace())
            end
            rethrow()
        end
    end
end

if abspath(PROGRAM_FILE) == @__FILE__
    vector_main(ARGS)
end
