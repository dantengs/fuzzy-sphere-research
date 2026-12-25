# julia --compiled-modules=no --threads=1 run.jl MODE N BETAS OUT SOURCE
# MODE = selftest | once | warm. BETAS is comma-separated. OUT must be new.
include("sector.jl")

function selftest(n, betas, out)
    # Analytic checks at synthetic couplings only. The two ordered-pair
    # projectors at fixed i+j have binomial and antisymmetric amplitudes.
    p = (h=0.25, V0=1.25, V1=0.75)
    u = GetIntMatrix(n,[p.V0,p.V1])
    for q in 0:2n-2
        a = collect(max(0,q-n+1):min(q,n-1))
        y = [sqrt(binomial(n-1,i)*binomial(n-1,q-i)) for i in a]
        z = (2 .* a .- q) .* y
        expected = p.V0*(y*y')/dot(y,y)
        if !iszero(norm(z))
            expected += p.V1*(z*z')/dot(z,z)
        end
        actual = [u[b+1,q-b+1,q-i+1] for b in a, i in a]
        norm(actual-expected) <= 1e-10 || error("pair kernel")
    end
    a = assemble(n,p)
    v = trials(a.bs,n)
    norm(a.H*a.L2-a.L2*a.H) <= 1e-9 || error("orbital symmetry")
    norm(a.L2*v) <= 1e-10 || error("trial L")
    pol = dense(a.bs,polarization(n))
    norm(pol*v-v*Diagonal([n,n-4])) <= 1e-10 || error("trial field eigenvalues")

    # Both spin wavefunctions are symmetric. The antisymmetric orbital
    # determinant has 2N-3 pairs in the V1 channel and none in V0. Each
    # pair contributes (1-Z_i Z_j)/2 in spin space.
    off = -1/sqrt(binomial(n,2))
    pp = 1 - 4*(n-2)/(n*(n-1))
    k0 = (2n-3)*p.V1/2 * [1 off; off pp] - p.h*Diagonal([n,n-4])
    norm(v'*a.H*v-k0) <= 1e-10 || error("zero-time absolute energy")

    # Non-diagonal synthetic pencil with an exact pure-field solution.
    e = -p.h .* [n,n-4]
    q = [3 -4;4 3]/5
    for beta in betas
        row = finite(e,q,[[1],[2]],beta)
        w = exp.(-beta .* e)
        g = q'*Diagonal(w)*q
        k = q'*Diagonal(e .* w)*q
        max(norm(row.G_absolute-g),norm(row.K_absolute-k)) <= 1e-10*max(1,norm(g),norm(k)) ||
            error("pure field projection")
        max(norm(row.values-e),norm(row.weights .- 1)) <= 1e-10 || error("pure field GEVP")
    end
    cluster([0.0,1.0,1.0],2,0.0,0.0) == [2,3] || error("multiplicity")

    # Run the whole pipeline with the same synthetic couplings, checking
    # absolute projected matrices against exp(H) in the larger M=0,X=+ basis.
    synthetic = merge(solve(n,betas,p).result,global_check(n,p))
    synthetic.global_ground <= synthetic.energies[1]+1e-9 || error("global minimum")
    for (j,beta) in enumerate(betas)
        z = exp(-beta*a.H)*v
        g,k = v'*z, v'*(a.H*z)
        max(norm(synthetic.G_absolute[j]-g),norm(synthetic.K_absolute[j]-k)) <=
            1e-9*max(1,norm(g),norm(k)) || error("direct projection check")
    end
    publish(joinpath(out,"selftest.synthetic.json"),synthetic)
end

# Fixed ASCII field names and finite numeric/Boolean values only.
function json(io, x::Real)
    isfinite(x) || error("non-finite output")
    print(io,x)
end
function json(io, a::AbstractVector)
    print(io,'[')
    for (i,x) in enumerate(a)
        i == 1 || print(io,',')
        json(io,x)
    end
    print(io,']')
end
json(io, a::AbstractMatrix) = json(io,eachrow(a))
function json(io, fields::NamedTuple)
    print(io,'{')
    for (i,(key,x)) in enumerate(pairs(fields))
        i == 1 || print(io,',')
        print(io,'"',key,"\":")
        json(io,x)
    end
    print(io,'}')
end

function publish(path, data)
    io = IOBuffer()
    json(io,data)
    println(io)
    contents = take!(io)
    tmp = path*".tmp"
    write(tmp,contents)
    read(tmp) == contents || error("output verification")
    mv(tmp,path)
end

function main(mode, nstr, betastr, out, source)
    mode in ("selftest","once","warm") || error("unknown mode")
    n = parse(Int,nstr)
    2 <= n <= 31 || error("requires two orbitals and signed 64-bit masks")
    betas = parse.(Float64,split(betastr,','))
    all(b -> isfinite(b) && b > 0,betas) && all(diff(betas) .> 0) || error("beta list")
    VERSION == v"1.11.7" || error("Julia version")
    Base.pkgversion(FuzzifiED) == v"2.0.1" || error("FuzzifiED version")
    FuzzifiED.SilentStd = true
    BLAS.set_num_threads(1)
    Threads.nthreads() == BLAS.get_num_threads() == 1 || error("thread count")
    mkdir(out)
    open(joinpath(out,"settings.txt"),"w") do io
        println(io,"source=$source mode=$mode Julia=$VERSION FuzzifiED=2.0.1")
        println(io,"N=$n Ne=$n M=0 X=+ L=0 beta=$betas")
        println(io,"Float64 JuliaThreads=1 BLAS=1 $(BLAS.get_config())")
        mode == "selftest" || println(io,"h=$(target.h) V0=$(target.V0) V1=$(target.V1)")
    end
    if mode == "selftest"
        selftest(n,betas,out)
        write(joinpath(out,"selftest.ok"),"ok\n")
        return
    end
    warm = mode == "warm" ? solve(n,betas,target) : nothing
    actual = solve(n,betas,target)
    if warm !== nothing
        warm.result == actual.result || error("repeat disagrees")
    end
    start = time_ns()
    check = global_check(n,target)
    global_s = (time_ns()-start)*1e-9
    open(joinpath(out,"timing.tsv"),"w") do io
        println(io,"mode\twarmup_s\tsolve_s\tspectrum_s\tglobal_s")
        println(io,join((mode, warm === nothing ? 0.0 : warm.solve_s,
                         actual.solve_s,actual.spectrum_s,global_s),'\t'))
    end
    publish(joinpath(out,"reference.json"),merge(actual.result,check))
end

main(ARGS...)
