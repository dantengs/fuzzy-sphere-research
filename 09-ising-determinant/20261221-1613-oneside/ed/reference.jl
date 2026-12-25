# Two-flavor Ising, Ne=N, X=+1, L=0. Entry point and sealed I/O in run.jl.
# Matrix rows and columns use [D,D2]. The pair state P in trials() is D2.
# Top-level E0,E1 are exact-sector roots. Each row holds projected roots.
include("sector.jl")
const BETAS = [0.20,0.40]  # diagnostic, primary. Units inverse to H.

seconds_since(t) = (time_ns()-t)*1e-9

function build(n,p)
    a = assemble(n,p)
    v = trials(a.bs,n)
    (; a.H, a.L2, a.dims, v)
end

# L² selects the entire scalar subspace at M=0. Retain every eigenvector
# of the restriction of H. Residuals below refer to the larger M=0 space.
function diagonalize(a)
    l,q = eigen(Symmetric(a.L2))
    minimum(l) >= -1e-9 || error("negative L²")
    z = q[:,abs.(l) .<= 1e-9]
    size(z,2) == a.dims.scalar || error("scalar dimension")
    e,b = eigen(Symmetric(z'*a.H*z))
    u = z*b
    angular_residual = norm(a.L2*u)
    eigen_residual = norm(a.H*u-u*Diagonal(e))
    orthogonality = norm(u'*u-I)
    max(angular_residual,eigen_residual) <= 1e-9 &&
        orthogonality <= 1e-10 || error("scalar eigensystem")
    diagnostics = (; dim_M0_plus=a.dims.plus, dim_scalar=a.dims.scalar,
                    angular_residual,eigen_residual,orthogonality)
    (; e,u,diagnostics)
end

# W = exp(-βH/2) [D,D2] in the exact eigenbasis. No energy offset or
# normalization. Whiten W by the thin SVD, avoiding an explicit inverse G.
function project(e,overlap,beta)
    w = exp.((-beta/2) .* e) .* overlap
    G = w'*w
    k = w'*(e .* w)
    norm(k-k') <= 1e-12*max(1,norm(k)) || error("asymmetric K")
    K = (k+k')/2
    f = svd(w)
    gram_min = f.S[2]^2
    f.S[2] > 1e-12*norm(w) && isposdef(Symmetric(G)) || error("projection rank")
    values,r = eigen(Symmetric(f.U'*(e .* f.U)))
    c = f.V * (Diagonal(1 ./ f.S)*r)
    phi = f.U*r
    gevp_residual = norm(K*c-G*c*Diagonal(values)) / max(1.0,norm(K*c))
    max(gevp_residual,norm(w*c-phi),norm(phi'*phi-I)) <= 1e-9 || error("GEVP")
    minimum(values-e[1:2]) >= -1e-9 || error("variational bound")
    E0,E1 = values
    (; beta,G,K,E0,E1,gap=E1-E0,gevp_residual,gram_min)
end

function projections(a,s,betas)
    overlap = s.u'*a.v
    norm(s.u*overlap-a.v) <= 1e-10 || error("incomplete trial support")
    [project(s.e,overlap,b) for b in betas]
end

# Independent check in the larger M=0, X-even basis, without a spectral sum.
function direct_check(H,v,rows)
    worst = 0.0
    for row in rows
        z = exp(-row.beta*H)*v
        g,k = v'*z, v'*(H*z)
        worst = max(worst, norm(row.G-g)/max(1,norm(g)), norm(row.K-k)/max(1,norm(k)))
    end
    worst <= 1e-9 || error("direct exponential")
    worst
end

function validate(a,rows,n,p)
    commutator = norm(a.H*a.L2-a.L2*a.H)
    commutator <= 1e-9 || error("orbital symmetry")
    # Both trial spin states are symmetric. The occupied orbital determinant
    # has 2N-3 pairs in the V1 channel and no pairs in V0. The unlike-flavor
    # projector is (1-Z_i Z_j)/2. This tests sign, order and absolute zero.
    off = -1/sqrt(binomial(n,2))
    pp = 1 - 4*(n-2)/(n*(n-1))
    k0 = (2n-3)*p.V1/2 * [1 off; off pp] - p.h*Diagonal([n,n-4])
    k0_residual = norm(a.v'*a.H*a.v-k0)
    k0_residual <= 1e-10 || error("trial moment")
    direct_residual = direct_check(a.H,a.v,rows)
    (; commutator,k0_residual,direct_residual)
end

function solve(n,p,betas)
    build_s = @elapsed a = build(n,p)
    eigensolver_s = @elapsed s = diagonalize(a)
    project_s = @elapsed rows = projections(a,s,betas)
    verify_s = @elapsed checks = validate(a,rows,n,p)
    E0,E1 = s.e[1:2]
    diagnostics = merge(s.diagnostics,checks)
    result = (; N=n,Ne=n,p...,E0,E1,gap=E1-E0,rows,diagnostics)
    (; result,build_s,eigensolver_s,project_s,verify_s)
end

# JSON for finite numbers, ASCII field names, row-ordered matrices and lists.
function json(io,x::Real)
    isfinite(x) || error("non-finite output")
    print(io,x)
end
function json(io,a::AbstractVector)
    print(io,'[')
    for (i,x) in enumerate(a)
        i == 1 || print(io,',')
        json(io,x)
    end
    print(io,']')
end
json(io,a::AbstractMatrix) = json(io,eachrow(a))
function json(io,fields::NamedTuple)
    print(io,'{')
    for (i,(key,x)) in enumerate(pairs(fields))
        i == 1 || print(io,',')
        print(io,'"',key,"\":")
        json(io,x)
    end
    print(io,'}')
end

function publish(path,contents)
    tmp = path*".tmp"
    write(tmp,contents)
    read(tmp) == contents || error("output verification")
    mv(tmp,path)
end

# Synthetic matrices only. No target basis, operators or trial states.
function selftest()
    q = [3 -4;4 3]/5
    e = [-0.5,0.75]
    H = Matrix(Diagonal([e;0.25]))
    L2 = Matrix(Diagonal([0.0,0.0,2.0]))
    v = [q; zeros(1,2)]
    a = (; H,L2,v,dims=(plus=3,scalar=2))
    s = diagonalize(a)
    rows = projections(a,s,BETAS)
    direct_check(H,v,rows)
    for r in rows
        norm([r.E0,r.E1]-e) <= 1e-10 || error("synthetic spectrum")
    end
    io = IOBuffer()
    json(io,(; rows,s.diagnostics))
    position(io) > 0 || error("empty output")
    publish(joinpath(OUT,"selftest.ok"),collect(codeunits("ok\n")))
end

function measure(setup_s)
    # Same code, same input twice in a fresh process. The first full solve
    # includes its JIT cost. Report the second full solve and all its stages.
    t = time_ns()
    first = Base.invokelatest(solve,N,target,BETAS)
    warmup_s = seconds_since(t)
    t = time_ns()
    second = Base.invokelatest(solve,N,target,BETAS)
    solve_s = seconds_since(t)
    first.result == second.result || error("repeat disagrees")
    timing = (; setup_s,warmup_s,second.build_s,second.eigensolver_s,
                second.project_s,second.verify_s,solve_s)
    io = IOBuffer()
    json(io,merge(second.result,(; timing)))
    println(io)
    publish(joinpath(OUT,"reference.json"),take!(io))
end

VERSION == v"1.11.7" || error("Julia version")
Base.pkgversion(FuzzifiED) == v"2.0.1" || error("FuzzifiED version")
FuzzifiED.SilentStd = true
BLAS.set_num_threads(1)
Threads.nthreads() == BLAS.get_num_threads() == 1 || error("thread count")
MODE == "selftest" ? selftest() : measure(seconds_since(started))
