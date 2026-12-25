# Two-flavor Ising, Ne=N, X=+1, L=0. Entry point and sealed I/O in run.jl.
# Matrix rows and columns use [D,D2]. The pair state P in trials() is D2.
# Top-level E0,E1 are exact-sector roots. Each row holds the independent transfer matrix.
include("sector.jl")
const BETAS = [0.008,0.020,0.032]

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

function projections(a,s,betas)
    z = s.u' * a.v
    norm(s.u*z-a.v) < 1e-10 || error("trial support")
    [(; t, C=z'*(exp.(-t .* s.e) .* z)) for t in betas]
end

function check_pair(rows, energies)
    a,b = rows[1:2]
    values = eigen(Symmetric(b.C),Symmetric(a.C)).values
    norm(-log.(reverse(values))/(b.t-a.t)-energies[1:2]) < 1e-9 || error("GEVP")
end

function direct_check(H,v,rows)
    worst=maximum(norm(r.C-v'*exp(-r.t*H)*v) for r in rows)
    worst < 1e-10 || error("direct exp")
    worst
end

function validate(a,rows,n,p)
    commutator=norm(a.H*a.L2-a.L2*a.H)
    commutator<1e-9 && a.dims.scalar==2 && n==3 || error("invariants")
    direct_residual=direct_check(a.H,a.v,rows)
    check_pair(rows,diagonalize(a).e)
    (; commutator,direct_residual)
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
    check_pair(rows, e)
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
