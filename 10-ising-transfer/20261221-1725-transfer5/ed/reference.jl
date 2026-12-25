# Two-flavor Ising, Ne=N, X=+1, L=0. Entry point and sealed I/O in run.jl.
# Matrix rows and columns use [D,D2]. The pair state P in trials() is D2.
# Top-level E0,E1 are exact-sector roots. The two-dimensional transfer
# problem in gevp is separate and need not reproduce these roots.
include("sector.jl")
const BETAS = [0.008,0.020,0.032]
const STEP = 0.012
const DIAGNOSTIC_TIMES = [BETAS[1], BETAS[2], 0.20, 0.40]

seconds_since(t) = (time_ns()-t)*1e-9

# L² selects the entire scalar subspace at M=0. Retain every eigenvector
# of the restriction of H. Residuals below refer to the larger M=0 space.
function diagonalize(a)
    angular_s = @elapsed begin
        l,q = eigen(Symmetric(a.L2))
        minimum(l) >= -1e-9 || error("negative L²")
        z = q[:,abs.(l) .<= 1e-9]
        size(z,2) == a.dims.scalar || error("scalar dimension")
        block = Symmetric(z'*a.H*z)
    end
    h_diag_s = @elapsed begin
        e,b = eigen(block)
    end
    u = z*b
    angular_residual = norm(a.L2*u)
    eigen_residual = norm(a.H*u-u*Diagonal(e))
    orthogonality = norm(u'*u-I)
    max(angular_residual,eigen_residual) <= 1e-9 &&
        orthogonality <= 1e-10 || error("scalar eigensystem")
    diagnostics = (; dim_M0_plus=a.dims.plus, dim_scalar=a.dims.scalar,
                    angular_residual,eigen_residual,orthogonality)
    (; e,u,diagnostics,angular_s,h_diag_s)
end

function transfer(e,z,t)
    c = z'*(exp.(-t .* e) .* z)
    norm(c-c') <= 1e-12*max(1,norm(c)) || error("asymmetric transfer matrix")
    C = (c+c')/2
    isposdef(Symmetric(C)) || error("transfer rank")
    (; t,C)
end

function roots(x)
    E0,E1 = x
    E0 <= E1 || error("root order")
    (; E0,E1,gap=E1-E0)
end

function finite_pair(a,b)
    t0,t1 = a.t,b.t
    abs(t1-t0-STEP) < 1e-15 || error("transfer interval")
    λ,v = eigen(Symmetric(b.C),Symmetric(a.C))
    minimum(λ) > 0 || error("GEVP positivity")
    norm(b.C*v-a.C*v*Diagonal(λ)) <= 1e-10 || error("GEVP residual")
    (; t0,t1,roots(-log.(reverse(λ))/(t1-t0))...)
end

function projections(a,s,betas)
    z = s.u' * a.v
    norm(s.u*z-a.v) < 1e-10 || error("trial support")
    rows = [transfer(s.e,z,t) for t in betas]
    gevp = [finite_pair(rows[i],rows[i+1]) for i in 1:length(rows)-1]
    (; rows,gevp,z)
end

# Separate noiseless diagnostic. W'W = G and W'HW = K. The thin SVD
# W = Q Σ V' whitens both pencils, including the long-time controls,
# without constructing G^(-1). All sector eigenstates contribute.
function same_time(e,z,t0)
    w = exp.((-t0/2) .* e) .* z
    f = svd(w)
    f.S[2] > 1e-12*norm(w) || error("projected trial rank")
    cond_G = (f.S[1]/f.S[2])^2
    q = f.U
    gk = roots(eigvals(Symmetric(q'*(e .* q))))
    λ = eigvals(Symmetric(q'*(exp.(-STEP .* e) .* q)))
    minimum(λ) > 0 || error("whitened positivity")
    tm = roots(-log.(reverse(λ))/STEP)
    (; t0,s=STEP,cond_G,gk,transfer=tm)
end

function compare_pairs(gevp,diagnostic)
    worst = 0.0
    for (i,r) in enumerate(gevp)
        d = diagnostic[i]
        d.t0 == r.t0 || error("time order")
        worst = max(worst,abs(r.E0-d.transfer.E0),abs(r.E1-d.transfer.E1))
    end
    worst <= 1e-9 || error("GEVP cross-check")
    worst
end

function direct_check(H,v,rows)
    worst=maximum(norm(r.C-v'*exp(-r.t*H)*v) for r in rows)
    worst < 1e-10 || error("direct exp")
    worst
end

function validate(a,proj,diagnostic,n,p)
    commutator = norm(a.H*a.L2-a.L2*a.H)
    commutator <= 1e-9 || error("orbital symmetry")
    # Analytic first moment for the symmetric trial spin states, including
    # the unlike-flavor projector (1-Z_i Z_j)/2 and the field energy.
    off = -1/sqrt(binomial(n,2))
    pp = 1 - 4*(n-2)/(n*(n-1))
    k0 = (2n-3)*p.V1/2 * [1 off; off pp] - p.h*Diagonal([n,n-4])
    k0_residual = norm(a.v'*a.H*a.v-k0)
    k0_residual <= 1e-10 || error("trial moment")
    direct_residual = direct_check(a.H,a.v,proj.rows)
    gevp_residual = compare_pairs(proj.gevp,diagnostic)
    (; commutator,k0_residual,direct_residual,gevp_residual)
end

function solve(n,p,betas)
    build_s = @elapsed begin
        ed_build_s = @elapsed basis = assemble(n,p)
        trial_s = @elapsed v = trials(basis.bs,n)
        a = (; basis.H,basis.L2,basis.dims,v)
    end
    eigensolver_s = @elapsed s = diagonalize(a)
    project_s = @elapsed proj = projections(a,s,betas)
    diagnostic_s = @elapsed diagnostic = [same_time(s.e,proj.z,t) for t in DIAGNOSTIC_TIMES]
    verify_s = @elapsed checks = validate(a,proj,diagnostic,n,p)
    diagnostics = merge(s.diagnostics,checks)
    result = (; N=n,Ne=n,p...,roots(s.e[1:2])...,spectrum=s.e,
              proj.rows,proj.gevp,diagnostics,diagnostic)
    stages = (; build_s,ed_build_s,trial_s,eigensolver_s,s.angular_s,s.h_diag_s,
              project_s,diagnostic_s,verify_s)
    (; result,stages)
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
    e = [-0.5,0.75,1.5]
    H = Matrix(Diagonal([e;0.25]))
    L2 = Matrix(Diagonal([0.0,0.0,0.0,2.0]))
    # One channel mixes two scalar energies, the other is pure. Rotate
    # the trial columns so that the matrix has nonzero cross terms.
    v = [sqrt(3)/2 0; 0 1; 0.5 0; 0 0]*q
    a = (; H,L2,v,dims=(plus=4,scalar=3))
    s = diagonalize(a)
    norm(s.e-e) <= 1e-12 || error("synthetic spectrum")
    proj = projections(a,s,BETAS)
    direct_check(H,v,proj.rows)
    diagnostic = [same_time(s.e,proj.z,t) for t in DIAGNOSTIC_TIMES]
    compare_pairs(proj.gevp,diagnostic)
    weight(t) = (3*exp(-t*e[1])+exp(-t*e[3]))/4
    for r in diagnostic
        t = r.t0
        g = weight(t)
        k = (3*e[1]*exp(-t*e[1])+e[3]*exp(-t*e[3]))/4
        tm = -log(weight(t+STEP)/g)/STEP
        maximum(abs.([r.gk.E0-k/g,r.transfer.E0-tm,r.gk.E1-e[2],
                      r.transfer.E1-e[2],r.cond_G-g/exp(-t*e[2])])) <= 1e-10 ||
            error("synthetic finite-time roots")
    end
    io = IOBuffer()
    json(io,(; proj.rows,proj.gevp,s.diagnostics,diagnostic))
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
    # Keep the old flat warm timing fields. The ED-only components are
    # ed_build_s (basis,H,L²), angular_s (L² eigenbasis and H restriction)
    # and h_diag_s (H block eigensolve alone). These are nested stage times,
    # not costs to add to build_s or eigensolver_s. warmup_s includes JIT
    # outside the individually instrumented stages.
    timing = (; setup_s,warmup_s,second.stages...,solve_s,cold=first.stages)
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
