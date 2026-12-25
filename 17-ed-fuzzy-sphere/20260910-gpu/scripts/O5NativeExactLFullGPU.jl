module O5NativeExactLFullGPU

"""Native exact-L full O(5) CUDA solver, with no M-scheme construction.

This extends the audited Gate-B tensor/RME implementation to N>=6 without
ever allocating a `dim × dim` working matrix: native channels are accumulated
as sparse triplets and only then uploaded as a resident FP64 CUSPARSE CSC.
"""

using CUDA
using KrylovKit
using LinearAlgebra
using SparseArrays
using Random
using Dates

include(joinpath(@__DIR__, "O5NativeExactLFullCPU.jl"))
include(joinpath(@__DIR__, "O5NativeExactLRecoupled.jl"))
include(joinpath(@__DIR__, "Phase0Common.jl"))
using .O5NativeExactLFullCPU
using .O5NativeExactLRecoupled
using .Phase0Common
const C = O5NativeExactLFullCPU
const R = O5NativeExactLRecoupled
const J = C.J
const NF = C.NFLAVOURS
const N6_OLD_EXACT_L = Float64[0.2441643761187256, 0.3131142225082178,
    0.31311422250821835, 0.33166038682115584, 0.41850067524949403,
    0.4185006752494963, 0.41850067524949663, 0.42875385610397143]

"""Install the CUDA.jl 5.11 Windows ptxas capture workaround before GPU JIT.

CUDA's stock helper opens a Julia `Pipe()` for ptxas output.  In redirected
Windows child processes that can inherit an invalid descriptor (`EBADF`).
The established physical-fast path replaces only that capture mechanism with
a temporary file while preserving the exact compiler command and exit status.
"""
function _install_windows_cuda_compiler_capture!()
    Sys.iswindows() || return false
    @eval CUDA begin
        function run_and_collect(cmd)
            path, initial = mktemp()
            close(initial)
            try
                proc = open(path, "w") do stream
                    run(pipeline(ignorestatus(cmd); stdout=stream, stderr=stream), wait=true)
                end
                return proc, strip(read(path, String))
            finally
                rm(path; force=true)
            end
        end
    end
    return true
end

# Must run at module initialization: defining it inside the solver leaves
# already-compiled CUDA call sites in the pre-workaround method world.
const WINDOWS_CUDA_COMPILER_CAPTURE_INSTALLED =
    _install_windows_cuda_compiler_capture!()

export build_native_exact_l_full_gpu, write_native_exact_l_full_gpu,
       cuda_available

cuda_available() = CUDA.functional()

@inline function _add!(d::Dict{Tuple{Int,Int},Float64}, i::Int, j::Int, v::Float64)
    v == 0.0 || (d[(i, j)] = get(d, (i, j), 0.0) + v)
    return nothing
end

function _basis(N::Int, sector::AbstractString, ell::Int)
    N >= 4 || error("N must be at least four")
    sector == "00p" || error("native CUDA full path currently supports 00p")
    ell == 0 || error("native CUDA full path currently supports L=0")
    orb = J.orbit(N)
    towers = [J.multiplets(orb, n) for n in 0:N]
    states = C.NativeBasisState[]
    for occ in C._occupations_00p(N)
        lists = ntuple(f -> sort!(collect(keys(towers[occ[f] + 1]))), NF)
        for js0 in Iterators.product(lists...)
            js = ntuple(f -> Int(js0[f]), NF)
            for j12 in C._triangle_values(js[1], js[2]),
                j34 in C._triangle_values(js[3], js[4]),
                j1234 in C._triangle_values(j12, j34),
                j56 in C._triangle_values(js[5], js[6])
                0 in C._triangle_values(j1234, j56) || continue
                ar = ntuple(f -> 1:towers[occ[f] + 1][js[f]], NF)
                for a0 in Iterators.product(ar...)
                    push!(states, C.NativeBasisState(occ, js, (j12,j34,j1234,j56),
                        ntuple(f -> Int(a0[f]), NF)))
                end
            end
        end
    end
    return C.NativeExactLBasis(N, String(sector), ell,
        "[[(J1,J2)J12,(J3,J4)J34]J1234,(J5,J6)J56]L", states, length(states))
end

"""Coefficient projection duplicated only at its public boundary.

The tensor targets, fits, residual gate and RME convention are all Gate-B
functions.  This wrapper removes Gate-B's deliberately conservative N=4/6
scope guard while retaining every fail-closed projection check.
"""
function _coefficients(N::Int)
    raw = C._fuzzified_terms(N)
    density, gradient, field = C._decoded_terms(raw.density), C._decoded_terms(raw.gradient), C._decoded_terms(raw.field)
    coverage = C._channel_coverage(density, gradient, field)
    d1, rd, rdf = C._onebody_projection(density,N,"density")
    g1, rg, rgf = C._onebody_projection(gradient,N,"gradient")
    f1, rf, rff = C._onebody_projection(field,N,"field")
    dc, gc = Dict{Tuple{Int,Int},Dict{Int,Float64}}(), Dict{Tuple{Int,Int},Dict{Int,Float64}}()
    residuals = Float64[rd,rg,rf]
    for f in 1:NF-1, g in f+1:NF
        x,r,_ = C._cross_projection(density,N,f,g,"density"); dc[(f,g)] = x; push!(residuals,r)
    end
    for f in 1:5
        x,r,_ = C._cross_projection(gradient,N,f,6,"gradient"); gc[(f,6)] = x; push!(residuals,r)
    end
    tr = Dict{Tuple{Int,Int},Dict{Int,Float64}}()
    for pair in ((1,2),(3,4))
        f,g = pair; x,r,_ = C._transfer_distinct_projection(gradient,N,f,g,6,:forward,"gradient")
        forward = C._transfer_distinct_target(gradient,N,f,g,6,:forward)
        reverse = C._transfer_distinct_target(gradient,N,f,g,6,:reverse)
        maximum(abs,forward .- reverse) < C.PROJECTION_TOL || error("transfer adjoint gate failed for $pair")
        tr[pair]=x; push!(residuals,r)
    end
    x,r,_ = C._transfer_same_projection(gradient,N,5,6,:forward,"gradient")
    forward = C._transfer_same_target(gradient,N,5,6,:forward)
    reverse = C._transfer_same_target(gradient,N,5,6,:reverse)
    maximum(abs,forward .- reverse) < C.PROJECTION_TOL || error("transfer adjoint gate failed for (5,5)")
    tr[(5,5)]=x; push!(residuals,r)
    expected = 2(N-2)
    all(collect(keys(v)) == [expected] for v in values(tr)) || error("unexpected transfer ranks")
    maximum(residuals) < C.PROJECTION_TOL || error("coefficient projection residual exceeds Gate-B tolerance")
    return (density_one=d1, gradient_one=g1, field_one=f1, density_cross=dc,
        gradient_cross=gc, transfer=tr, report=Dict{String,Any}(
            "passed"=>true,"maximum_residual"=>maximum(residuals),
            "channel_coverage"=>coverage,"transfer_two_K"=>expected,
            "method"=>"Gate-B projected paper JScheme tensor primitives"))
end

function _cross!(out, basis, groups, amps, orb, pair, coeffs)
    f,g = pair; active=(f,g)
    tabs=Dict(k=>C._components_cross(f,g,k) for k in keys(coeffs))
    for inds in values(groups), ii in inds, oo in inds
        input, bra = basis.states[ii], basis.states[oo]
        C._spectators_match(bra,input,active) || continue
        for (k,c) in coeffs
            abs(bra.two_j[f]-input.two_j[f]) <= k <= bra.two_j[f]+input.two_j[f] || continue
            abs(bra.two_j[g]-input.two_j[g]) <= k <= bra.two_j[g]+input.two_j[g] || continue
            a=C._rme_entry(J.rme_t(orb,input.occupation[f],k,bra.two_j[f],input.two_j[f]),bra.alpha[f],input.alpha[f])
            b=C._rme_entry(J.rme_t(orb,input.occupation[g],k,bra.two_j[g],input.two_j[g]),bra.alpha[g],input.alpha[g])
            (a==0.0 || b==0.0) && continue
            q=C._angular_factor(bra,input,active,(k,k),tabs[k],amps[oo],amps[ii])
            _add!(out,oo,ii,c*q*a*b)
        end
    end
end

function _transfer_distinct!(out,basis,groups,amps,orb,pair,coeffs)
    f,g=pair; active=(f,g,6); tabs=Dict(k=>C._components_transfer_distinct(f,g,6,basis.N,k) for k in keys(coeffs))
    for (occ,sources) in groups
        occ[6]>=2 || continue
        dest=ntuple(x->x==f || x==g ? occ[x]+1 : x==6 ? occ[x]-2 : occ[x],NF)
        for ii in sources, oo in get(groups,dest,Int[])
            input,bra=basis.states[ii],basis.states[oo]; C._spectators_match(bra,input,active)||continue
            for (k,c) in coeffs
                a=C._rme_entry(J.rme_create1(orb,input.occupation[f],bra.two_j[f],input.two_j[f]),bra.alpha[f],input.alpha[f])
                b=C._rme_entry(J.rme_create1(orb,input.occupation[g],bra.two_j[g],input.two_j[g]),bra.alpha[g],input.alpha[g])
                z=C._rme_entry(J.rme_y(orb,input.occupation[6],k,bra.two_j[6],input.two_j[6]),bra.alpha[6],input.alpha[6])
                (a==0.0 || b==0.0 || z==0.0) && continue
                q=C._angular_factor(bra,input,active,(basis.N-1,basis.N-1,k),tabs[k],amps[oo],amps[ii])
                v=c*C._phase(occ[f])*q*a*b*z; _add!(out,oo,ii,v); _add!(out,ii,oo,v)
            end
        end
    end
end

function _transfer_same!(out,basis,groups,amps,orb,coeffs)
    active=(5,6); tabs=Dict(k=>C._components_transfer_same(5,6,k) for k in keys(coeffs))
    for (occ,sources) in groups
        occ[6]>=2 || continue
        dest=ntuple(x->x==5 ? occ[x]+2 : x==6 ? occ[x]-2 : occ[x],NF)
        for ii in sources, oo in get(groups,dest,Int[])
            input,bra=basis.states[ii],basis.states[oo]; C._spectators_match(bra,input,active)||continue
            for (k,c) in coeffs
                a=C._rme_entry(J.rme_pair(orb,bra.occupation[5],k,bra.two_j[5],input.two_j[5]),bra.alpha[5],input.alpha[5])
                b=C._rme_entry(J.rme_y(orb,input.occupation[6],k,bra.two_j[6],input.two_j[6]),bra.alpha[6],input.alpha[6])
                (a==0.0 || b==0.0) && continue
                q=C._angular_factor(bra,input,active,(k,k),tabs[k],amps[oo],amps[ii]); v=c*q*a*b
                _add!(out,oo,ii,v); _add!(out,ii,oo,v)
            end
        end
    end
end

function _sparse(d::Dict{Tuple{Int,Int},Float64}, n::Int)
    I=Int[]; Jj=Int[]; V=Float64[]
    for ((i,j),v) in d
        abs(v) >= 1e-14 || continue
        push!(I,i); push!(Jj,j); push!(V,v)
    end
    return sparse(I,Jj,V,n,n)
end

function _assemble(N,sector,ell)
    t=time_ns(); basis=_basis(N,sector,ell); basis_s=(time_ns()-t)/1e9
    t=time_ns(); coeff=_coefficients(N); coeff_s=(time_ns()-t)/1e9
    t=time_ns(); groups=Dict{NTuple{NF,Int},Vector{Int}}()
    for (i,s) in enumerate(basis.states); push!(get!(()->Int[],groups,s.occupation),i); end
    amps=[C._coupled_amplitudes(s,2ell) for s in basis.states]; orb=J.orbit(N)
    d=Dict{Tuple{Int,Int},Float64}(); g=Dict{Tuple{Int,Int},Float64}(); f=Dict{Tuple{Int,Int},Float64}()
    for (i,s) in enumerate(basis.states)
        _add!(d,i,i,sum(coeff.density_one[x]*s.occupation[x] for x in 1:NF))
        _add!(g,i,i,sum(coeff.gradient_one[x]*s.occupation[x] for x in 1:NF))
        _add!(f,i,i,sum(coeff.field_one[x]*s.occupation[x] for x in 1:NF))
    end
    for (p,c) in coeff.density_cross; _cross!(d,basis,groups,amps,orb,p,c); end
    for (p,c) in coeff.gradient_cross; _cross!(g,basis,groups,amps,orb,p,c); end
    _transfer_distinct!(g,basis,groups,amps,orb,(1,2),coeff.transfer[(1,2)])
    _transfer_distinct!(g,basis,groups,amps,orb,(3,4),coeff.transfer[(3,4)])
    _transfer_same!(g,basis,groups,amps,orb,coeff.transfer[(5,5)])
    D,G,F=_sparse(d,basis.dim),_sparse(g,basis.dim),_sparse(f,basis.dim)
    H=sparse(C.DENSITY_COEFFICIENT*D+C.GRADIENT_COEFFICIENT*G+C.FIELD_COEFFICIENT*F)
    defect=norm(H-H')/max(norm(H),1.0); defect < 2e-10 || error("native H hermiticity gate failed: $defect")
    return (;basis,coeff,D,G,F,H,basis_s,coeff_s,operator_s=(time_ns()-t)/1e9,defect)
end

"""Production assembly: paper-style recursive 9j contraction, full H only."""
function _assemble_recoupled(N, sector, ell)
    result = R.build_native_exact_l_recoupled(N; sector=sector, ell=ell,
        clear_caches=true, full_only=true)
    timing = result.timings
    defect = result.projection_report["assembly_hermiticity_defects"]["full"]
    return (; basis=result.basis,
        coeff=result.projected_coefficients,
        D=nothing, G=nothing, F=nothing, H=result.full,
        basis_s=timing["basis"], coeff_s=timing["coefficient_projection"],
        operator_s=timing["operator"], defect,
        assembly_report=result.projection_report)
end

function _pool(;reset=false)
    pool=CUDA.pool_create(CUDA.device())
    if reset
        CUDA.attribute!(pool,CUDA.MEMPOOL_ATTR_USED_MEM_HIGH,UInt64(0)); CUDA.attribute!(pool,CUDA.MEMPOOL_ATTR_RESERVED_MEM_HIGH,UInt64(0))
    end
    return Dict("used_high_bytes"=>Int(CUDA.attribute(UInt64,pool,CUDA.MEMPOOL_ATTR_USED_MEM_HIGH)),
        "reserved_high_bytes"=>Int(CUDA.attribute(UInt64,pool,CUDA.MEMPOOL_ATTR_RESERVED_MEM_HIGH)),
        "used_current_bytes"=>Int(CUDA.used_memory()),"reserved_current_bytes"=>Int(CUDA.cached_memory()))
end

"""Orthonormalize the returned invariant subspace and redo Rayleigh--Ritz.

Degenerate low-energy clusters can make individually converged Arnoldi
vectors lose mutual orthogonality.  This changes only the returned subspace;
the subsequent full-space residual checks remain authoritative.
"""
function _rayleigh_ritz_subspace(operator, input_values, input_vectors)
    values = Vector{Float64}(input_values)
    vectors = Matrix{Float64}(input_vectors)
    all(isfinite, values) && all(isfinite, vectors) ||
        error("nonfinite eigensystem before Rayleigh--Ritz")
    norms = [norm(view(vectors, :, j)) for j in axes(vectors, 2)]
    all(x -> isfinite(x) && x > 0, norms) ||
        error("zero/nonfinite vector before Rayleigh--Ritz")
    vectors ./= reshape(norms, 1, :)
    input_gram = opnorm(vectors' * vectors - I, 2)
    decomposition = svd(vectors; full=false)
    rank_tolerance = max(size(vectors)...) * eps(Float64) *
        maximum(decomposition.S)
    minimum(decomposition.S) > rank_tolerance ||
        error("rank-deficient returned eigenspace before Rayleigh--Ritz")
    q = decomposition.U
    acted = hcat((operator * Vector(view(q, :, j)) for j in axes(q, 2))...)
    projected = q' * acted
    ritz = eigen(Symmetric((projected + projected') / 2))
    polished = q * ritz.vectors
    output_gram = opnorm(polished' * polished - I, 2)
    output_gram <= 1e-10 ||
        error("Rayleigh--Ritz orthogonality gate failed: $output_gram")
    return Vector{Float64}(ritz.values), Matrix{Float64}(polished),
        Dict{String,Any}(
            "method" => "thin SVD plus full returned-subspace Rayleigh--Ritz",
            "input_gram_operator_norm" => input_gram,
            "minimum_input_singular_value" => minimum(decomposition.S),
            "rank_tolerance" => rank_tolerance,
            "output_gram_operator_norm" => output_gram,
            "maximum_sorted_eigenvalue_correction" => maximum(abs.(
                sort(values) - Vector{Float64}(ritz.values))),
        )
end

function build_native_exact_l_full_gpu(N::Integer; sector::AbstractString="00p", ell::Integer=0,
    nev::Integer=8, solve_states::Integer=16, ncv::Integer=80, eig_tol::Real=1e-8,
    validate_cpu::Bool=true, solve::Bool=true)
    process_start=time_ns(); N=Int(N); ell=Int(ell); N in 6:9 || error("supported benchmark N is 6:9")
    nev==8 || error("protocol fixes nev=8"); solve_states==16 || error("protocol fixes solve_states=16"); ncv==80 || error("protocol fixes ncv=80")
    a=_assemble_recoupled(N,String(sector),ell); dim=a.basis.dim
    report=Dict{String,Any}("schema_version"=>"o5-native-exact-l-full-gpu-v1","status"=>"assembled",
        "N"=>N,"sector"=>String(sector),"target_ell"=>ell,"dimension"=>dim,"native_exact_l_basis"=>true,
        "full_mscheme_constructed"=>false,"assembly_storage"=>a.assembly_report["assembly_storage"],
        "angular_contraction"=>a.assembly_report["angular_contraction"],
        "full_only"=>true,
        "nnz"=>nnz(a.H),"hermiticity_relative_defect"=>a.defect,
        "phase_seconds"=>Dict("basis"=>a.basis_s,"coefficient"=>a.coeff_s,"operator"=>a.operator_s),
        "coefficients"=>Dict("density"=>C.DENSITY_COEFFICIENT,"gradient"=>C.GRADIENT_COEFFICIENT,"field"=>C.FIELD_COEFFICIENT))
    !solve && return (;basis=a.basis,dimension=dim,density=a.D,gradient=a.G,field=a.F,full=a.H,report)
    CUDA.functional() || error("CUDA is not functional; GPU solve is mandatory")
    CUDA.allowscalar(false); _pool(reset=true)
    x=collect(range(1.0,2.0;length=dim)); x ./= norm(x)
    t=time_ns(); GH=CUDA.CUSPARSE.CuSparseMatrixCSC(a.H); gx=CUDA.CuArray(x); CUDA.synchronize(); h2d=(time_ns()-t)/1e9
    # Independent CPU/GPU matvec gate before the eigensolve.
    gy=GH*gx; CUDA.synchronize(); materr=norm(a.H*x-Array(gy))/max(norm(a.H*x),1.0); materr<2e-11 || error("CPU/GPU matvec gate failed: $materr")
    alg=KrylovKit.Arnoldi(krylovdim=min(Int(ncv),dim-1),maxiter=1000,tol=Float64(eig_tol),orth=KrylovKit.ModifiedGramSchmidt2(),eager=false,verbosity=0)
    t=time_ns(); vals, vectors, info=KrylovKit.eigsolve(v->GH*v,gx,Int(solve_states),:SR,alg); CUDA.synchronize(); eig=(time_ns()-t)/1e9
    t=time_ns(); raw_values=Float64.(real.(vals)); raw_vectors=Matrix{Float64}(hcat(Array.(vectors)...)); d2h=(time_ns()-t)/1e9
    order=sortperm(raw_values)
    values, X, subspace_refinement = _rayleigh_ritz_subspace(
        a.H, raw_values[order], raw_vectors[:, order])
    residuals=[norm(a.H*view(X,:,i)-values[i]*view(X,:,i))/max(norm(a.H*view(X,:,i)),1.0) for i in eachindex(values)]
    ortho=opnorm(X'*X-I,2); all(isfinite,values)&&all(isfinite,X)||error("nonfinite eigensystem")
    maximum(residuals) < 2e-7 || error("residual gate failed"); ortho < 2e-7 || error("orthogonality gate failed")
    cpuerr=nothing
    if validate_cpu && dim <= 2000
        cpu=eigvals(Symmetric(Matrix(a.H)))
        cpuerr=maximum(abs.(values[1:Int(nev)].-cpu[1:Int(nev)]))
        cpuerr<5e-8 || error("GPU/CPU published-spectrum gate failed: $cpuerr")
    end
    olderr=nothing
    if N == 6
        olderr=maximum(abs.(values[1:Int(nev)] .- N6_OLD_EXACT_L))
        olderr < 5e-8 || error("N6 spectrum does not match the frozen old exact-L result: $olderr")
    end
    post=(time_ns()-process_start)/1e9-a.basis_s-a.coeff_s-a.operator_s-h2d-eig-d2h
    report["status"]="computed"; report["solver"]=Dict("family"=>"KrylovKit.Arnoldi","precision"=>"Float64","reported_states"=>Int(nev),"solve_states"=>Int(solve_states),"ncv"=>Int(ncv),"eig_tol"=>Float64(eig_tol),"converged"=>Int(info.converged),"numiter"=>Int(info.numiter),"numops"=>Int(info.numops))
    report["validation"]=Dict("gpu_cpu_matvec_relative_error"=>materr,"max_residual"=>maximum(residuals),"orthogonality_defect"=>ortho,"gpu_cpu_spectrum_max_error"=>cpuerr,"n6_old_spectrum_max_error"=>olderr,"returned_subspace_rayleigh_ritz"=>subspace_refinement)
    report["phase_seconds"]["h2d"]=h2d; report["phase_seconds"]["gpu_eigensolve"]=eig; report["phase_seconds"]["d2h"]=d2h; report["phase_seconds"]["post_validation"]=post
    report["total_compute_seconds"]=(time_ns()-process_start)/1e9; report["cuda_pool_high_water"]=_pool()
    report["windows_cuda_compiler_capture_installed"] = WINDOWS_CUDA_COMPILER_CAPTURE_INSTALLED
    report["runtime"] = Dict(
        "julia_version" => string(VERSION),
        "julia_threads" => Threads.nthreads(),
        "blas_threads" => BLAS.get_num_threads(),
        "cuda_jl_version" => string(Base.pkgversion(CUDA)),
        "cuda_runtime_version" => string(CUDA.runtime_version()),
        "cuda_driver_version" => string(CUDA.driver_version()),
        "gpu_name" => CUDA.name(CUDA.device()),
    )
    return (;basis=a.basis,dimension=dim,density=a.D,gradient=a.G,field=a.F,full=a.H,values=values[1:Int(nev)],vectors=X[:,1:Int(nev)],report)
end

function write_native_exact_l_full_gpu(result, output::AbstractString)
    mkpath(output)
    for name in ("summary.json", "spectrum.csv")
        ispath(joinpath(output, name)) &&
            error("refusing to overwrite $(joinpath(output, name))")
    end
    Phase0Common.write_json(joinpath(output,"summary.json"),result.report)
    open(joinpath(output,"spectrum.csv"),"w") do io
        println(io,"state,energy"); for (i,v) in enumerate(result.values); println(io,"$i,$v"); end
    end
end

end
