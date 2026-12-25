# Fresh N4/N6 comparison: no cached operators are loaded.
using LinearAlgebra, Random, TOML
const CODE=normpath(joinpath(@__DIR__,"../.."))
pushfirst!(LOAD_PATH,joinpath(CODE,"models"));pushfirst!(LOAD_PATH,joinpath(CODE,"packages"))
using FuzzySphereCore, SO5DQCP
include(joinpath(@__DIR__,"../so5_solver_adapter_20260921/adapter.jl"))
include("action.jl")
using .SO5SingletAdapter, .ExactLReducedAction
BLAS.set_num_threads(parse(Int,get(ENV,"ACTION_BLAS_THREADS","4")))

function warm_benchmark(A,x; repeats=200)
    y=similar(x)
    for _ in 1:5;mul!(y,A,x);end
    # Repeated batches reduce timer overhead; measured workload is one warmed Hv.
    samples=Float64[]
    for _ in 1:7
        seconds=@elapsed for _ in 1:repeats;mul!(y,A,x);end
        push!(samples,seconds/repeats)
    end
    bytes=@allocated mul!(y,A,x)
    Dict("repeats_per_sample"=>repeats,"samples"=>length(samples),
         "median_seconds"=>sort(samples)[4],"min_seconds"=>minimum(samples),
         "max_seconds"=>maximum(samples),"allocated_bytes_per_Hv"=>bytes)
end

function verify_action(N)
    t=@elapsed built=build_singlet(N)
    s=built.source;W=built.W;op=built.operator;d=size(W,2);rng=MersenneTwister(20260921+N)
    x=randn(rng,d);x./=norm(x)
    checks=Dict{String,Float64}();spectra=Dict{String,Any}()
    # Independent SO(5) Casimir decomposition of the existing compact space.
    Ccompact=Hermitian(built.Umat'*apply(SO5DQCP.so5_casimir(s),built.Umat))
    ce=eigen(Ccompact);Z=ce.vectors[:,findall(v->abs(v)<1e-8,ce.values)]
    size(Z,2)==d || error("independent singlet count mismatch")
    checks["casimir_projector_error"]=norm(W*W'-Z*Z')
    checks["orthogonality"]=norm(W'*W-I)
    for (name,coef,h) in (("density",(1.0,0.0),op.density),("pair",(0.0,1.0),op.pair))
        raw=SO5DQCP.BlockAction(s,coef...)
        compact=SO5DQCP.CompactAction(raw,built.isometry)
        HW=apply(compact,W)
        checks[name*"_projected_matrix"]=norm(W'*HW-h)
        checks[name*"_invariance"]=norm(HW-W*h)
    end
    A=ReducedAction(op,-0.9437)
    for g in (-0.9437,-0.8904,0.0,0.31)
        small=at_coupling(A,g)
        compact=SO5DQCP.hamiltonian(s,g;compact=true,isometry=built.isometry)
        y=small*x;large=compact*(W*x)
        checks["Hv_lift_$(g)"]=norm(W*y-large)
        checks["Hv_restriction_$(g)"]=norm(y-W'*large)
        Hcompact=apply(compact,Matrix{Float64}(I,size(W,1),size(W,1)))
        reference=eigvals(Hermitian(Z'*Hcompact*Z))
        small_eigen=eigen(Hermitian(dense_matrix(small)))
        checks["spectrum_$(g)"]=maximum(abs.(small_eigen.values-reference))
        checks["eigenvector_back_residual_$(g)"]=norm(apply(compact,W*small_eigen.vectors)-W*small_eigen.vectors*Diagonal(small_eigen.values))
        spectra[string(g)]=small_eigen.values
        ya=copy(x);mul!(ya,small,ya);checks["alias_$(g)"]=norm(ya-y)
        old=randn(rng,d);ya=copy(old);mul!(ya,small,x,0.37,-0.2)
        checks["alpha_beta_$(g)"]=norm(ya-(0.37*y-0.2*old))
        yc=small*(x+im*x);checks["complex_$(g)"]=norm(yc-(1+im)*y)
    end
    maximum(values(checks))<2e-8 || error("small action validation failed: $checks")
    compact=SO5DQCP.hamiltonian(s,-0.9437;compact=true,isometry=built.isometry)
    xb=W*x
    result=Dict("N"=>N,"status"=>"PASS_FRESH_N4_N6_ACTION_ONLY","build_seconds"=>t,"build_phase_seconds"=>built.timing,
        "julia_threads"=>Threads.nthreads(),"blas_threads"=>BLAS.get_num_threads(),
        "source_raw_dimension"=>s.dim,"source_compact_dimension"=>size(W,1),"target_dimension"=>d,
        "operator"=>action_metrics(A),"small_warm_Hv"=>warm_benchmark(A,x),
        "compact_warm_Hv"=>warm_benchmark(compact,xb;repeats=50),
        "compact_action_summarysize_bytes"=>Base.summarysize(compact),
        "basis_W_summarysize_bytes_not_retained_by_action"=>Base.summarysize(W),
        "checks"=>checks,"spectra"=>spectra,
        "scope"=>"Same physical singlet input; warm small-vs-compact Hv is not end-to-end speedup. No N8 acceptance, no process peak RSS measurement.")
    println("ACTION N=$N dimension=$d maximum_error=$(maximum(values(checks))) small_Hv=",result["small_warm_Hv"])
    result
end

function main()
    Ns=isempty(ARGS) ? [4,6] : parse.(Int,ARGS)
    results=Dict("N$(N)"=>verify_action(N) for N in Ns)
    TOML.print(stdout,results)
end
abspath(PROGRAM_FILE)==(@__FILE__) && main()
