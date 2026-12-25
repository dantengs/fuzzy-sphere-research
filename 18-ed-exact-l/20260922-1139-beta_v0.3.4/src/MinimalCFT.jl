module MinimalCFT
using LinearAlgebra, SparseArrays, Random, Serialization, TOML
include("primitives.jl")
include("arpack.jl")
using .ReducedArpackSolver: lowest_arpack
export solve_window, analyze, run_cft

const SECTORS = ("scalar", "stress", "descendant", "vector")
const SPECS = Dict("scalar"=>(L=0,C2=0.,rank=8270),
                   "stress"=>(L=2,C2=0.,rank=38579),
                   "descendant"=>(L=1,C2=0.,rank=23138),
                   "vector"=>(L=0,C2=2.,rank=22242))

# Solver convergence is checked on the supplied target operator only.
# There is no materialization fallback and no original-space witness.
function solve_lowest(H, nev; tol=1e-10, atol=2e-8, maxiter=1200, ncv=max(80,3nev+8))
    H isa StridedMatrix && error("Full dense target Hamiltonians are not part of beta_v0.3.4")
    if H isa Union{Hermitian,Symmetric}
        parent(H) isa StridedMatrix && error("Full dense target Hamiltonians are not supported")
    end
    lowest_arpack(H;nev,tol,atol,maxiter,ncv)
end

function slice_states(s, ids; info=s.info)
    StateSet(s.E[ids],s.V[:,ids],s.residuals[ids];copy_vectors=false,
             info=merge(info,(absolute_residuals=s.info.absolute_residuals[ids],)))
end

"""Grow only if the requested physical energy window has insufficient guards.
Existing eigenpairs are reused directly when sufficient. No independent repeat
solve, predicted window, prefetch, or expanded-window experiment is performed.
"""
function solve_window(H, cutoff; states=nothing, initial=12, maxstates=160,
                      tol=1e-10, atol=2e-8, maxiter=1200)
    isfinite(cutoff) || error("Nonfinite energy cutoff")
    limit=min(maxstates,size(H,1)-2)
    limit>=3 || error("Target is too small for guarded ARPACK; no full-spectrum fallback")
    s=states
    k=min(initial,limit)
    if s!==nothing
        size(s.V,1)==size(H,1) || throw(DimensionMismatch("cached target states"))
        k=length(s.E)
        maximum(s.residuals)<=tol && maximum(s.info.absolute_residuals)<=atol ||
            error("Cached states do not meet requested residual tolerances")
    end
    while true
        s===nothing && (s=solve_lowest(H,k;tol,atol,maxiter))
        stop=searchsortedlast(s.E,cutoff)
        while 0<stop<length(s.E) && abs(s.E[stop+1]-s.E[stop])<5e-7
            stop+=1
        end
        if length(s.E)-stop>=2
            info=merge(s.info,(window_cutoff=cutoff,window_closed=true,
                guard_states=length(s.E)-stop,solved_states=length(s.E),
                completeness="energy guards only; no independent multiplicity certification"))
            return slice_states(s,1:stop;info)
        end
        k>=limit && error("Physical energy window is not covered at $k states")
        k=min(limit,max(k+2,2k));s=nothing
    end
end

"""Low-energy K² and microscopic OPE, using target-coordinate transitions.
lambda is the physical density+coupling*pair generator already represented in
the same source/target coordinates as the states. No complete basis is needed.
The normalization and strict-lowering convention are inherited from 0.3.3.
"""
function analyze(states, lambda, insertion; threshold=0.25)
    s=states["scalar"];t=states["descendant"];stress=states["stress"];v=states["vector"]
    length(s.E)>=2 && !isempty(t.E) && !isempty(stress.E) && !isempty(v.E) ||
        error("Missing vacuum, scalar, descendant, stress, or vector states")
    size(lambda)==(size(t.V,1),size(s.V,1)) || throw(DimensionMismatch("generator"))
    size(insertion)==(size(v.V,1),size(s.V,1)) || throw(DimensionMismatch("OPE insertion"))
    E0=s.E[1];gap=stress.E[1]-E0;gap>0 || error("Nonpositive stress gap")
    alpha=3/gap;delta_s=alpha*(s.E[2]-E0);delta_s>0 || error("Scalar anchor is degenerate with vacuum")
    descendant=argmin(abs.(alpha.*(t.E.-E0).-(delta_s+1)))
    elements=matrix_elements(lambda,s,t)
    abs(elements[descendant,2])>1e-10 || error("Descendant calibration vanishes")
    elements .*= sqrt(2delta_s)/elements[descendant,2]
    K=lowering_matrix(elements,t.E,s.E)
    K2=k2_operator([K];weights=[3.])
    projected=project_small_k(Diagonal(s.E.-E0),K2;threshold)
    # Rotation acts only on the retained low-energy states, not a full target basis.
    rotation=projected.states.V
    vacuum_weights=abs2.(rotation[1,:]);singlet_weights=abs2.(rotation[2,:])
    iv=argmax(vacuum_weights);singlet_weights[iv]=0;is=argmax(singlet_weights)
    vacuum_weights[iv]>0.5 && singlet_weights[is]>0.5 ||
        error("K projection does not retain identifiable vacuum and scalar")
    phi=slice_states(v,1:1)
    amplitudes=vec(matrix_elements(insertion,s,phi))
    # transpose, not adjoint: amplitudes already contain the bra conjugation.
    projected_amplitudes=vec(transpose(amplitudes)*rotation)
    abs(amplitudes[1])>1e-12 && abs(projected_amplitudes[iv])>1e-12 ||
        error("OPE normalization denominator vanishes")
    summary=Dict{String,Any}(
        "vacuum_energy"=>E0,"alpha"=>alpha,"delta_s"=>delta_s,
        "dimensions"=>Dict(k=>alpha.*(states[k].E.-E0) for k in SECTORS),
        "energies"=>Dict(k=>states[k].E for k in SECTORS),
        "absolute_residuals"=>Dict(k=>states[k].info.absolute_residuals for k in SECTORS),
        "K2_eigenvalues"=>projected.k2_eigenvalues,"K2_threshold"=>threshold,
        "projected_gaps"=>projected.states.E,
        "projection_H_residuals"=>projected.states.info.absolute_residuals,
        "ope_original"=>abs(amplitudes[2]/amplitudes[1]),
        "ope_projected"=>abs(projected_amplitudes[is]/projected_amplitudes[iv]),
        "vacuum_fidelity"=>vacuum_weights[iv],"singlet_fidelity"=>singlet_weights[is],
        "scale_convention"=>"alpha=3/(E_stress-E0)",
        "ope_convention"=>"absolute finite-N microscopic ratio; not a continuum extrapolation",
        "window_evidence"=>"requested cutoffs with two guards; no expanded-window convergence study",
        "scope"=>"supplied SO5 target coordinates; target-operator residuals only")
    (;summary,K,K2=Matrix(K2),low_energy_rotation=rotation)
end

# Only pre-existing direct target operators may enter this runner. It never
# loads 0.3.3 reduced.jls, builds W, assembles dense components, or lifts states.
function load_sector(input,sector,N,theta)
    p=deserialize(joinpath(input,sector*".jls"));m=p.metadata;spec=SPECS[sector]
    m.N==N && m.sector==sector && m.coupling==theta &&
        m.L==spec.L && m.C2==spec.C2 || error("Wrong target sector/coupling")
    !isempty(m.coordinate_id) && !isempty(m.provenance) || error("Missing target coordinate identity")
    m.coordinate_scope=="SO5_irrep" || error("An exact-L-only operator is not a target operator")
    size(p.H,1)==size(p.H,2)==m.rank || throw(DimensionMismatch("target rank"))
    N==10 && m.rank!=spec.rank && error("N10 rank differs from group-theory result")
    p
end

function run_cft(input,out,N,theta;maxstates=160,tol=1e-10,atol=2e-8)
    paths=[joinpath(input,k*".jls") for k in (SECTORS...,"transitions")]
    all(isfile,paths) || error("Direct SO5 target H and transition inputs are missing. No W/dense rebuild or exact-L fallback is allowed.")
    ispath(out) && error("Refuse to overwrite a calculation directory")
    mkpath(out)
    anchor=Dict{String,Any}();ids=Dict{String,String}();states=Dict{String,Any}()
    # These two solves supply the actual CFT energy scale, not test states.
    for sector in ("scalar","stress")
        p=load_sector(input,sector,N,theta);ids[sector]=p.metadata.coordinate_id
        anchor[sector]=solve_lowest(p.H,min(12,maxstates,size(p.H,1)-2);tol,atol)
        p=nothing
    end
    E0=anchor["scalar"].E[1];gap=anchor["stress"].E[1]-E0
    gap>0 || error("Nonpositive stress gap")
    alpha=3/gap;delta_s=alpha*(anchor["scalar"].E[2]-E0)
    for sector in SECTORS
        p=load_sector(input,sector,N,theta)
        get(ids,sector,p.metadata.coordinate_id)==p.metadata.coordinate_id || error("Coordinate identity changed")
        ids[sector]=p.metadata.coordinate_id
        delta=sector=="descendant" ? max(5.5,delta_s+3.5) : 4.5
        s=solve_window(p.H,E0+delta/alpha;states=get(anchor,sector,nothing),maxstates,tol,atol)
        states[sector]=s
        serialize(joinpath(out,sector*".jls"),(states=s,metadata=p.metadata))
        p=nothing
    end
    transitions=deserialize(joinpath(input,"transitions.jls"))
    transitions.N==N && transitions.coupling==theta || error("Transition physical parameters differ")
    transitions.scalar_id==ids["scalar"] && transitions.descendant_id==ids["descendant"] &&
        transitions.vector_id==ids["vector"] || error("Transition/state coordinates differ")
    result=analyze(states,transitions.lambda,transitions.insertion)
    result.summary["N"]=N;result.summary["coupling"]=theta
    result.summary["version"]="beta_v0.3.4"
    open(io->TOML.print(io,result.summary;sorted=true),joinpath(out,"summary.toml"),"w")
    serialize(joinpath(out,"projection.jls"),(K=result.K,K2=result.K2,low_energy_rotation=result.low_energy_rotation))
    result.summary
end
end
