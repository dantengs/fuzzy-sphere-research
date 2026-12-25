using LinearAlgebra,TOML,SHA
const CODE=normpath(joinpath(@__DIR__,"../.."))
pushfirst!(LOAD_PATH,joinpath(CODE,"models"));pushfirst!(LOAD_PATH,joinpath(CODE,"packages"))
using FuzzySphereCore,SO5DQCP
include("adapter.jl");using .SO5SingletAdapter
BLAS.set_num_threads(min(4,Threads.nthreads()))
const D=SO5DQCP

function verify(N,out)
    mkpath(out)
    elapsed=@elapsed p=build_singlet(N)
    s=p.source; B=p.B; op=p.operator
    checks=Dict{String,Float64}("orthogonality"=>norm(B'*B-I),"root_annihilation"=>norm(p.stacked*p.W))
    validation=@elapsed begin
        cc=Hermitian(p.Umat'*apply(D.so5_casimir(s),p.Umat)); ce=eigen(cc)
        Z=ce.vectors[:,findall(x->abs(x)<1e-8,ce.values)]
        @assert size(Z,2)==size(B,2)
        checks["independent_casimir_projector"]=norm(p.W*p.W'-Z*Z')
        checks["casimir_residual"]=norm(apply(D.so5_casimir(s),B))
        for (name,A,h) in (("density",D.BlockAction(s,1.0,0.0),op.density),("pair",D.BlockAction(s,0.0,1.0),op.pair))
            AB=apply(A,B)
            checks[name*"_matrix"]=norm(B'*AB-h)
            checks[name*"_invariance"]=norm(AB-B*h)
        end
        for coupling in (-0.9437,-0.8904,0.0,0.31)
            ev=solve_reduced(op,coupling)
            A=D.hamiltonian(s,coupling)
            ref=eigvals(Hermitian(Z'*(p.Umat'*apply(A,p.Umat))*Z))
            checks["spectrum_$(coupling)"]=maximum(abs.(ev.values-ref);init=0.0)
            checks["H_residual_$(coupling)"]=norm(apply(A,B*ev.vectors)-B*ev.vectors*Diagonal(ev.values))
        end
    end
    @assert maximum(values(checks))<2e-8
    path=joinpath(out,"operator_N$(N).jls"); save_operator(path,op)
    loadseconds=@elapsed loaded=load_operator(path)
    @assert loaded.density==op.density && loaded.pair==op.pair
    # Warmed timings isolate reusable solve costs; compilation/build time is separate.
    solve_reduced(loaded,-0.8904)
    sweeptime=@elapsed spectra=[solve_reduced(loaded,g).values for g in range(-1,0;length=101)]
    result=Dict("status"=>"PASS_OPT_IN_SMALL_N_ADAPTER","N"=>N,"L"=>2,"C"=>1,
      "raw_dimension"=>s.dim,"compact_dimension"=>size(p.Umat,2),"singlet_dimension"=>size(B,2),
      "build_seconds"=>elapsed,"validation_seconds"=>validation,"phase_seconds"=>p.timing,
      "cache_load_seconds"=>loadseconds,"warm_101_coupling_sweep_seconds"=>sweeptime,
      "operator_bytes"=>Base.summarysize(op),"embedding_bytes_not_cached"=>Base.summarysize(B),
      "avoided_raw_identity_bytes"=>8s.dim^2,"root_input_columns"=>size(p.Umat,2),
      "checks"=>checks,"energies_V0_minus08904"=>solve_reduced(op,-0.8904).values,
      "operator_sha256"=>bytes2hex(sha256(read(path))),
      "scope"=>"N<=6 explicit opt-in exact-L to SO5 singlet adapter; not direct pair recursion or N8 acceptance")
    open(joinpath(out,"validation_N$(N).toml"),"w") do io;TOML.print(io,result);end
    println(result)
end

if ARGS[1]=="build-verify"
    verify(parse(Int,ARGS[2]),ARGS[3])
elseif ARGS[1]=="solve"
    loaded=load_operator(ARGS[2])
    result=Dict("N"=>loaded.N,"L"=>loaded.L,"C"=>loaded.C,"dimension"=>size(loaded.density,1),
      "spectra"=>[Dict("coupling"=>parse(Float64,g),"energies"=>solve_reduced(loaded,parse(Float64,g)).values) for g in ARGS[3:end]])
    TOML.print(stdout,result)
else
    error("Use build-verify N OUT or solve CACHE COUPLING...")
end
