using FuzzifiED, FuzzifiED.SO3lver, KrylovKit
using LinearAlgebra, Random, TOML, SHA

const ROOT = @__DIR__
const PUBLIC = normpath(joinpath(ROOT, "..", "paper_2609_35960_readonly_20260930", "public_FuzzifiED"))
FuzzifiED.ElementType = Float64
FuzzifiED.SilentStd = true
FuzzifiED.NumThreads = Threads.nthreads()
BLAS.set_num_threads(1)

function save_result(name, data)
    open(joinpath(ROOT, "results", name * ".toml"), "w") do io
        TOML.print(io, data; sorted=true)
    end
    println("RESULT ", name, " ", get(data, "status", "recorded")); flush(stdout)
end

function prefix_module(file, stop, changes)
    source = read(joinpath(PUBLIC, "examples", "so3lver", file), String)
    prefix = source[1:first(findfirst(stop, source))-1]
    for (a,b) in changes
        occursin(a, prefix) || error("Missing explicit example substitution: $a")
        prefix = replace(prefix, a=>b)
    end
    m = Module(gensym(:PublicExample))
    Base.include_string(m, prefix, file * "_smalltest_prefix")
    m
end

function measure_solver(op, dense, ref, x0, k, active, name)
    alg = name == "locked" ? LockedLanczos(krylovdim=active, maxiter=1000,
          tol=1e-10, tol_lock=1e-13, verbosity=3) :
          Lanczos(krylovdim=active, maxiter=1000, tol=1e-10, verbosity=3)
    # Same start and same matrix-free action. Timings include possible first-use JIT.
    run = @timed eigsolve(x -> op*x, copy(x0), k, :SR, alg)
    values, vectors, info = run.value
    V = hcat(vectors...)
    residuals = [norm(op*V[:,i]-values[i]*V[:,i]) for i in eachindex(values)]
    count = length(values)
    exact = ref.vectors[:,1:count]
    capture = norm(V-exact*(exact'*V))/sqrt(count)
    result = Dict{String,Any}(
        "solver"=>name, "requested"=>k, "returned"=>count,
        "active_krylov_dimension"=>active, "reported_converged"=>info.converged,
        "numops"=>info.numops, "numiter"=>info.numiter,
        "seconds_including_jit"=>run.time, "allocated_bytes_including_jit"=>run.bytes,
        "energy_max_abs_error"=>maximum(abs.(values-ref.values[1:count])),
        "original_H_residual_max"=>maximum(residuals),
        "orthogonality_frobenius"=>norm(V'*V-I), "subspace_error"=>capture,
        "energies"=>real.(values), "reported_residuals"=>info.normres,
        "original_H_residuals"=>residuals)
    result["status"] = count>=k && info.converged>=k &&
        result["energy_max_abs_error"]<1e-8 && maximum(residuals)<1e-8 &&
        result["orthogonality_frobenius"]<1e-8 && capture<1e-6 ? "PASS" : "FAIL"
    result
end

function ising_test(n, l, point)
    u0,h = point == "example" ? (4.75,3.16) : (4.825,3.158)
    println("BEGIN Ising N=$n L=$l point=$point"); flush(stdout)
    m = prefix_module("ising_generator.jl", "cpsp0 =", [
        "nm = 12"=>"nm = $n", "[4.75, 1.0]"=>"[$u0, 1.0]",
        "3.16 * cpd_nx"=>"$h * cpd_nx"])
    space = BuildCompSpace([m.sgsp,m.sgsp],m.sec_tot,2l)
    space.dim <= 2000 || error("Small-test dense reference cap exceeded")
    op = BuildCompOperator(space,m.cpd_hmt,m.sgop_hmt)
    dense = Matrix(op)
    herm = norm(dense-dense')/max(norm(dense),eps())
    ref = eigen(Hermitian(dense))
    rng = MersenneTwister(261001+n*10+l)
    x0 = normalize(randn(rng,space.dim))
    action_error=norm(op*x0-dense*x0)/max(norm(dense*x0),eps())
    k = min(24,space.dim-2)
    while k>3 && ref.values[k+1]-ref.values[k]<1e-7
        k-=1
    end
    active = max(3,min(12,k-1))
    ordinary = min(space.dim,max(2k+8,20))
    a = measure_solver(op,dense,ref,x0,k,ordinary,"ordinary")
    b = measure_solver(op,dense,ref,x0,k,active,"locked")
    data=Dict{String,Any}("model"=>"Ising public generator-example Hamiltonian",
        "N"=>n,"L"=>l,"U0"=>u0,"U1"=>1.0,"h"=>h,"point"=>point,
        "dimension"=>space.dim,"symmetry_scope"=>"exact L, both Ising parities; no particle-hole projection",
        "hermiticity_relative"=>herm,"matrix_free_vs_dense_action"=>action_error,
        "requested_boundary_gap"=>ref.values[k+1]-ref.values[k],
        "ordinary"=>a,"locked"=>b,"full_dense_energies"=>ref.values,
        "status"=>a["status"]==b["status"]=="PASS" && herm<1e-12 && action_error<1e-12 ? "PASS" : "FAIL")
    save_result("ising_N$(n)_L$(l)_$(point)",data)
end

function so5_test(n)
    println("BEGIN SO5 N=$n original public C2"); flush(stdout)
    m=prefix_module("so5_dqcp_spectrum.jl","s_rng =",["nm = 7"=>"nm = $n"])
    sg = BuildSegSpaces(n*2,m.sec_pt,m.qnd_pt,m.tms_lzlp_pt,m.tms_c2,[Float64[0.0]])[1]
    ho=BuildSegOperators([sg,sg],m.cpd_hmt)
    co=BuildSegOperators([sg,sg],m.cpd_c2)
    rows=Dict{String,Any}[]
    for l in 0:2
        space=BuildCompSpace([sg,sg],m.sec_tot,2l)
        space.dim==0 && continue
        h=Matrix(BuildCompOperator(space,m.cpd_hmt,ho))
        c=Matrix(BuildCompOperator(space,m.cpd_c2,co))
        ref=eigen(Hermitian(h)); v=ref.vectors[:,1]; cval=dot(v,c*v)
        comm=norm(h*c-c*h)/max(norm(h)*norm(c),eps())
        cr=norm(c*v-cval*v)
        push!(rows,Dict("L"=>l,"dimension"=>space.dim,"ground_energy"=>ref.values[1],
            "ground_C2"=>cval,"ground_C2_residual"=>cr,"relative_commutator"=>comm,
            "H_hermiticity_relative"=>norm(h-h')/max(norm(h),eps()),
            "C2_hermiticity_relative"=>norm(c-c')/max(norm(c),eps()),
            "status"=>comm<1e-10 && cr<1e-8 ? "PASS" : "FAIL"))
    end
    save_result("so5_N$(n)_original",Dict("N"=>n,"g"=>0.9,
        "scope"=>"sA=sB=0,L=0:2; public example unchanged except N; original -0.5 C2 coefficient",
        "blocks"=>rows,"status"=>all(r["status"]=="PASS" for r in rows) ? "PASS" : "FAIL"))
end

save_result("runtime",Dict("julia"=>string(VERSION),"threads"=>Threads.nthreads(),
    "blas_threads"=>BLAS.get_num_threads(),"blas"=>string(BLAS.get_config()),
    "fuzzified_source"=>pathof(FuzzifiED),"krylov_source"=>pathof(KrylovKit),
    "fuzzified_comp_sha256"=>bytes2hex(sha256(read(joinpath(PUBLIC,"src/so3lver/core/comp_operator.jl")))),
    "timing_scope"=>"functional small-test timings, includes JIT, not a performance benchmark"))
for (n,l,p) in [(8,0,"example"),(10,0,"example"),(10,1,"example"),(10,0,"paper")]
    ising_test(n,l,p)
end
for n in (3,4,5)
    so5_test(n)
end
println("ALL_CASES_RECORDED"); flush(stdout)
