# Two-flavor Ising. run.jl handles one fresh output directory and sealed I/O.
include("sector.jl")

const THETA = 0.010
const STEP = 0.020
const E_STAR = 0.0
const ED_REPEATS = 9

seconds_since(t) = (time_ns()-t)*1e-9

# Linux reports the process high-water mark in KiB, including Julia and
# loaded libraries. Later snapshots include all earlier phases.
function peak_rss_kib()
    open("/proc/self/status","r") do io
        for line in eachline(io)
            startswith(line,"VmHWM:") || continue
            fields = split(line)
            length(fields)==3 && fields[3]=="kB" || error("VmHWM units")
            return parse(Int,fields[2])
        end
        error("missing VmHWM")
    end
end

# Matrices have explicit row-major JSON axes. Only finite numbers, null,
# lists and records with fixed ASCII field names occur in this schema.
function json(io,x::Real)
    isfinite(x) || error("non-finite output")
    print(io,x)
end
json(io,::Nothing) = print(io,"null")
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

function moments(z,t)
    blocks = [z'*((t.^k) .* z) for k in 0:4]
    maximum(norm(b-b')/max(1,norm(b)) for b in blocks) < 1e-13 ||
        error("asymmetric moments")
    [(b+b')/2 for b in blocks]
end

function hankel(blocks,m,k)
    H = zeros(2m,2m)
    for i in 0:m-1, j in 0:m-1
        H[(2i+1):(2i+2),(2j+1):(2j+2)] .= blocks[1+i+j+k]
    end
    H
end

# Work in the complete energy representation. W contains V, TV, ... .
# The thin SVD produces a stable orthonormal basis without taking the
# inverse square root of a noise-sensitive Gram matrix. No mode is
# discarded above the numerical rank tolerance. Conditions refer to
# G, A and B themselves, using the singular values of their factors.
function ritz(e,t,z,blocks,m,a,E_star)
    W = hcat([t.^i .* z for i in 0:m-1]...)
    dim = size(W,2)
    G,A,B = (hankel(blocks,m,k) for k in 0:2)
    err = maximum(norm(H-W'*(t.^k .* W))/max(1,norm(H))
                  for (k,H) in ((0,G),(1,A),(2,B)))
    err <= 1e-12 || error("Hankel representation")
    f = svd(W)
    rank_tol = 64*eps(Float64)*max(size(W)...)*f.S[1]
    rank = count(>(rank_tol),f.S)
    rank > 0 || error("empty Krylov space")
    function condition(s)
        rank == dim && s[end] > 0 ? (s[1]/s[end])^2 : nothing
    end
    condition_G = condition(f.S)
    condition_A = condition(svdvals(sqrt.(t) .* W))
    condition_B = condition(svdvals(t .* W))
    Q = f.U[:,1:rank]
    transform = f.V[:,1:rank]*Diagonal(1 ./ f.S[1:rank])
    vals,rot = eigen(Symmetric(Q'*(t .* Q)))
    lambda = reverse(vals)
    minimum(lambda) > 0 || error("nonpositive transfer")
    Y = reverse(rot,dims=2)
    # The columns of psi are normalized Ritz states; U are their
    # coefficients in W. Evaluate physical residuals directly on psi.
    psi = Q*Y
    U = transform*Y
    E = E_star .- log.(lambda)./a
    orthogonality = norm(psi'*psi-I)
    coefficient_error = norm(W*U-psi)
    backward = norm(A*U-G*U*Diagonal(lambda)) /
        max(1,norm(U)*(norm(A)+maximum(lambda)*norm(G)))
    max(orthogonality,backward) < 1e-10 || error("Ritz eigensystem")
    coefficient_error <= 1e-12+256*eps(Float64)*norm(W)*norm(U) ||
        error("Ritz coefficients")
    levels = map(1:rank) do i
        x = psi[:,i]
        v = U[:,i]
        l = lambda[i]
        r2 = sum(abs2,(t .- l) .* x)/sum(abs2,x)
        residual_H = norm((e .- E[i]) .* x)/norm(x)
        # Rounded moment contraction is saved separately. It can have
        # either sign near the cancellation floor. Never clip it into r2.
        metric_norm2 = dot(v,G*v)
        r2_hankel = metric_norm2 > 64*eps(Float64)*norm(G)*sum(abs2,v) ?
            dot(v,(B-2*l*A+l^2*G)*v)/metric_norm2 : nothing
        (; j=i-1,lambda=l,E=E[i],gap=E[i]-E[1],r2,r=sqrt(r2),
            residual_H,metric_norm2,r2_hankel,weights=abs2.(x)./sum(abs2,x))
    end
    (; m,dim,rank,rank_tol,condition_G,condition_A,condition_B,
       W,G,A,B,U,levels,singular_values=f.S,hankel_error=err,
       orthogonality,coefficient_error,backward)
end

# Normalize once by ||exp(-theta H)D||, common to all k and both
# operators. Cross-check all blocks by dense matrix exponentiation in
# the wider M=0,X=+1 representation, without the L² eigensystem.
function projected(e,trial,theta,a,E_star)
    H,u,d,O = trial.H,trial.u,trial.d,trial.O
    phi = u*(exp.(-theta .* e) .* (u'*d))
    norm2 = dot(phi,phi)
    V = hcat(phi,O*phi)/sqrt(norm2)
    z = u'*V
    trial_support = norm(V-u*z)
    t = exp.(-a .* (e .- E_star))
    blocks = moments(z,t)
    direct = exp(-theta*H)*d
    F = hcat(direct,O*direct)/norm(direct)
    direct_err = maximum(norm(blocks[k+1]-F'*exp(-k*a*(H-E_star*I))*F) /
                         max(1,norm(blocks[k+1])) for k in 0:4)
    max(trial_support,direct_err,abs(blocks[1][1,1]-1)) <= 1e-10 ||
        error("normalized transfer audit")
    C = [[x[1,1],x[1,2],x[2,2]] for x in blocks]
    orders = [ritz(e,t,z,blocks,m,a,E_star) for m in 1:2]
    (; C,orders,norm2,trial_support,direct_err)
end

# Only fabricated toy levels, vectors and fermion masks. No target basis,
# target operators, physical eigenvalues or historical outputs are read.
function selftest()
    act(5,-1,-3,4,2) == (10,1) || error("toy occupation")
    act(5,-3,-1,4,2) == (10,-1) || error("toy parity")
    act(5,-2) == (0,0) || error("toy vacancy")
    t = [1.25,1.10,0.75,0.50,0.30]
    a,E_star = 0.25,0.4
    e = E_star .- log.(t)./a
    H = Matrix(Diagonal([e;0.125]))
    L2 = Matrix(Diagonal([zeros(5);2.0]))
    s = diagonalize((; H,L2,dims=(scalar=5,)))
    norm(s.e-e) < 1e-12 || error("toy spectrum")
    z = [1 0;0 1;1 0;0 1;0 0]/sqrt(2) * ([3 -4;4 3]/5)
    blocks = moments(z,t)
    r1,r2 = [ritz(e,t,z,blocks,m,a,E_star) for m in 1:2]
    norm([x.lambda for x in r1.levels]-[1.0,0.8]) < 1e-12 ||
        error("toy first roots")
    norm([x.r2 for x in r1.levels]-[0.25^2,0.30^2]) < 1e-12 ||
        error("toy first residuals")
    norm([x.E for x in r2.levels]-e[1:4]) < 1e-11 &&
        maximum(x.r2 for x in r2.levels) < 1e-22 || error("toy second roots")
    abs(r2.condition_G/cond(r2.G)-1) < 1e-10 || error("toy metric")
    z0 = Matrix{Float64}(I,5,2)
    r0 = ritz(e,t,z0,moments(z0,t),2,a,E_star)
    r0.rank == 2 && isnothing(r0.condition_G) || error("toy null columns")
    d = [1.0,0.0,1.0,0.0,0.0,0.0]/sqrt(2)
    O = zeros(6,6)
    O[1,2] = O[2,1] = O[3,4] = O[4,3] = 1
    trial = (; H,d,O,u=s.z*s.u)
    p = projected(e,trial,0.05,a,E_star)
    norm([x.E for x in p.orders[2].levels]-e[1:4]) < 1e-11 ||
        error("toy projected roots")
    sprint(json,[1 2 3;4 5 6]) == "[[1,2,3],[4,5,6]]" || error("matrix order")
    isempty(sprint(json,(; r0,p))) && error("empty JSON")
    publish(joinpath(OUT,"selftest.ok"),collect(codeunits("ok\n")))
end

function measure(setup_s)
    # First invocation pays JIT. Every timed sample creates a fresh
    # FuzzifiED basis, H, L² and eigensystem. Keep all nine raw samples.
    t = time_ns()
    cold = Base.invokelatest(pure_ed,N,target)
    ed_warmup_s = seconds_since(t)
    cold_process_s = seconds_since(started)
    cold_rss_kib = peak_rss_kib()
    ed_samples_s = Float64[]
    sample_stages = NamedTuple[]
    repeat_error = 0.0
    for rep in 1:ED_REPEATS
        t = time_ns()
        hot = Base.invokelatest(pure_ed,N,target)
        push!(ed_samples_s,seconds_since(t))
        push!(sample_stages,hot.stages)
        repeat_error = max(repeat_error,norm(cold.s.e-hot.s.e))
    end
    hot_rss_kib = peak_rss_kib()
    repeat_error <= 1e-11 || error("ED repeat")
    med = sortperm(ed_samples_s)[(ED_REPEATS+1)÷2]
    t = time_ns()
    trial = Base.invokelatest(audit_and_trial,cold.b,cold.s,N,target)
    audit_s = seconds_since(t)
    t = time_ns()
    energies = cold.s.e
    proj = Base.invokelatest(projected,energies,trial,THETA,STEP,E_STAR)
    projection_s = seconds_since(t)
    diagnostics = (; trial.diagnostics...,repeat_error,
                     proj.trial_support,proj.direct_err)
    timing = (; setup_s,ed_warmup_s,cold_process_s,cold_rss_kib,hot_rss_kib,
                ed_samples_s,ed_median_s=ed_samples_s[med],
                ed_median_index=med-1,sample_stages,cold_stages=cold.stages,
                audit_s,projection_s,before_write_s=seconds_since(started))
    result = (; n=N,Ne=N,target...,theta=THETA,a=STEP,E_star=E_STAR,
                energies,gaps=energies .- energies[1],proj.C,proj.orders,
                proj.norm2,diagnostics,timing)
    io = IOBuffer()
    json(io,result)
    println(io)
    publish(joinpath(OUT,"reference.json"),take!(io))
end

VERSION == v"1.11.7" || error("Julia version")
Base.pkgversion(FuzzifiED) == v"2.0.1" || error("FuzzifiED version")
FuzzifiED.SilentStd = true
BLAS.set_num_threads(1)
Threads.nthreads() == BLAS.get_num_threads() == 1 || error("thread count")
MODE == "selftest" ? selftest() : measure(seconds_since(started))
