# Two-flavor Ising, Ne=N, X=+1, L=0. Entry point and sealed I/O in run.jl.
# Matrix rows and columns use [D,D2,D4,Bperp]. The p-dimensional
# transfer problem always uses the first p columns at both times.
include("sector.jl")
const BETAS = [0.008,0.020,0.032]
const STEP = 0.012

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

function finite_pair(a,b,p)
    t0,t1 = a.t,b.t
    abs(t1-t0-STEP) < 1e-15 || error("transfer interval")
    G,K = Symmetric(a.C[1:p,1:p]),Symmetric(b.C[1:p,1:p])
    g = eigvals(G)
    minimum(g) > 0 || error("GEVP metric")
    cond_G = maximum(g)/minimum(g)
    λ,v = eigen(K,G)
    minimum(λ) > 0 || error("GEVP positivity")
    max(norm(K*v-G*v*Diagonal(λ)),norm(v'*G*v-I)) <= 1e-10 || error("GEVP residual")
    energies = sort(-log.(λ)/(t1-t0))
    (; p,t0,t1,energies,cond_G)
end

function projections(a,s,betas)
    z = s.u' * a.v
    norm(s.u*z-a.v) < 1e-10 || error("trial support")
    rows = [transfer(s.e,z,t) for t in betas]
    gevp = [finite_pair(rows[i],rows[i+1],p) for p in 2:4 for i in 1:2]
    (; rows,gevp,z)
end

# W'W = G. The thin SVD W = Q Σ V' gives a second route to the
# generalized eigenvalues using Q' exp(-(t1-t0) H) Q in the energy basis.
function check_pencils(e,proj)
    gevp_residual = condition_residual = 0.0
    for r in proj.gevp
        w = exp.((-r.t0/2) .* e) .* proj.z[:,1:r.p]
        f = svd(w)
        f.S[end] > 1e-12*norm(w) || error("projected trial rank")
        ratio = (f.S[1]/f.S[end])^2
        condition_residual = max(condition_residual,abs(ratio/r.cond_G-1))
        q = f.U
        λ = eigvals(Symmetric(q'*(exp.(-STEP .* e) .* q)))
        minimum(λ) > 0 || error("whitened positivity")
        energies = -log.(reverse(λ))/STEP
        gevp_residual = max(gevp_residual,maximum(abs.(r.energies-energies)))
    end
    gevp_residual <= 1e-9 && condition_residual <= 1e-10 || error("GEVP cross-check")
    (; gevp_residual,condition_residual)
end

function direct_check(H,v,rows)
    worst=maximum(norm(r.C-v'*exp(-r.t*H)*v) for r in rows)
    worst < 1e-10 || error("direct exp")
    worst
end

function validate(a,proj,n,p)
    commutator = norm(a.H*a.L2-a.L2*a.H)
    commutator <= 1e-9 || error("orbital symmetry")
    # Analytic first moment for the symmetric trial spin states, including
    # the unlike-flavor projector (1-Z_i Z_j)/2 and the field energy.
    # In the Dicke states D_k, Z_i Z_j flips two x spins. Count the
    # subsets where the flipped pair has one minus, or has two pluses.
    ks = [0,2,4]
    zz = zeros(3,3)
    for (i,k) in enumerate(ks)
        zz[i,i] = 2*k*(n-k)/(n*(n-1))
        if i < length(ks)
            zz[i,i+1] = zz[i+1,i] = binomial(n-2,k)/sqrt(binomial(n,k)*binomial(n,k+2))
        end
    end
    k0 = (2n-3)*p.V1/2 * (I-zz) - p.h*Diagonal(n .- 2 .* ks)
    v = a.v[:,1:3]
    k0_residual = norm(v'*a.H*v-k0)
    k0_residual <= 1e-10 || error("trial moment")
    direct_residual = direct_check(a.H,a.v,proj.rows)
    (; commutator,k0_residual,direct_residual)
end

function solve(n,p,betas)
    build_s = @elapsed begin
        ed_build_s = @elapsed basis = assemble(n,p)
        trial_s = @elapsed v = trials(basis.bs,n)
        a = (; basis.H,basis.L2,basis.dims,v)
    end
    eigensolver_s = @elapsed s = diagonalize(a)
    project_s = @elapsed proj = projections(a,s,betas)
    diagnostic_s = @elapsed diagnostic = check_pencils(s.e,proj)
    verify_s = @elapsed checks = validate(a,proj,n,p)
    diagnostics = merge(s.diagnostics,checks,diagnostic)
    result = (; N=n,Ne=n,p...,spectrum=s.e,proj.rows,proj.gevp,diagnostics)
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
    # Four-orbital toy. The artificial operator has a single nonzero
    # transfer coefficient. Both destination orbitals must be filled.
    pairs = orbital_pairs(4)
    P = zeros(6,6)
    P[findfirst(==((1,4)),pairs),findfirst(==((2,3)),pairs)] = 1
    psi = onsite(4,0)
    expect = zero(psi)
    expect[1+(3 | (3<<6))] = -1
    norm(pair_transfer(psi,pairs,P)-expect) < 1e-12 || error("toy pair sign")
    norm(pair_transfer(psi,pairs,Matrix{Float64}(I,6,6))/sqrt(6)-onsite(4,2)) < 1e-12 ||
        error("toy pair normalization")
    # Synthetic diagonal Hamiltonian. The first channel mixes two
    # scalar energies. Rotate columns 1 and 2 to produce cross terms.
    e = [-0.5,0.75,1.25,1.5,2.0]
    H = Matrix(Diagonal([e;0.25]))
    L2 = Matrix(Diagonal([0.0,0.0,0.0,0.0,0.0,2.0]))
    v = Matrix{Float64}(I,6,4)
    v[1,1],v[5,1] = sqrt(3)/2,0.5
    v[:,1:2] = v[:,1:2]*([3 -4;4 3]/5)
    a = (; H,L2,v,dims=(plus=6,scalar=5))
    s = diagonalize(a)
    norm(s.e-e) <= 1e-12 || error("synthetic spectrum")
    proj = projections(a,s,BETAS)
    direct_check(H,v,proj.rows)
    check_pencils(s.e,proj)
    weight(t) = (3*exp(-t*e[1])+exp(-t*e[5]))/4
    length(proj.gevp) == 6 || error("synthetic pencil count")
    for (idx,r) in enumerate(proj.gevp)
        p,i = 2+(idx-1)÷2,1+mod(idx-1,2)
        (r.p,r.t0,r.t1) == (p,BETAS[i],BETAS[i+1]) || error("synthetic order")
        g = weight(r.t0)
        mixed = -log(weight(r.t1)/g)/STEP
        norm(r.energies-[mixed;e[2:p]]) <= 1e-10 || error("synthetic roots")
        abs(r.cond_G-g/exp(-r.t0*e[p])) <= 1e-10 || error("synthetic metric")
    end
    sprint(json,[1 2 3;4 5 6]) == "[[1,2,3],[4,5,6]]" || error("matrix order")
    io = IOBuffer()
    json(io,(; proj.rows,proj.gevp,s.diagnostics))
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
