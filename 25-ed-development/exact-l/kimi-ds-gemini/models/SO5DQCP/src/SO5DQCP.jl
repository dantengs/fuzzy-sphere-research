module SO5DQCP
using LinearAlgebra
import FuzzySphereCore
import FuzzySphereCore: at, action_workspace, matrix_elements, solve_nullspace_projected, project_nullspace_subspace, parallel_matrix_inner_product, solve_symmetry_projected, sync_purge_memory!
export build_sector, clear_atomic_caches!, hamiltonian, affine_family, compact_isometry, BlockAction, CompactAction, density_reduced, density_tensor, DensityTensor, tensor_from_blocks, coupled_tensor, solve_dqcp_sector, project_so5_casimir_subspace, solve_penalized_sector
include("angular.jl")
include("tower.jl")
include("channels.jl")
include("transitions.jl")
include("cleanup.jl")

function build_lazy_sector(N::Int; two_L::Int=0,q1::Int=0,q2::Int=0,tower=Tower(N))
    2 <= N <= 15 || throw(ArgumentError("N must be in 2:15 for Int Fock bits"))
    tower.N==N || throw(DimensionMismatch("tower has another N"))
    t=tower; channels,dim=four_channels(t,two_L,q1,q2)
    dim>0 || throw(ArgumentError("empty sector"))
    p,res=pandya_coefficients(N,2(N-1)); pandya=sort(collect(p);by=first)
    lookup=Dict((cluster_key(cluster13(c)),cluster_key(cluster24(c)))=>i for (i,c) in enumerate(channels))
    tables=cluster_transition_tables(t,channels,2(N-1),pandya)
    LazyFourSector(N,q1,q2,two_L,dim,t,channels,lookup,tables,pandya,Dict{Int,Matrix{Float64}}(),res)
end
include("blocks.jl")
include("symmetry.jl")
include("action.jl")
const BUILD_LOCK=ReentrantLock()
include("tensors.jl")
include("observables.jl")
include("admission.jl")
export exact_l_context_memory_model
export bilinear_tensor, flavour_charge, vector_tensor, so5_casimir, observable_sector, generator_candidates
build_sector(N::Int;kwargs...)=lock(() -> build_block_lazy_sector(N;kwargs...),BUILD_LOCK)
"""Select exact-L C=P*Ry and one-dimensional characters of the charge stabilizer.
At M=0, physical particle-hole parity is P=C*(-1)^L. Omit a generator with nothing;
X1/X2 require their respective charge zero, and X requires q1=q2.
"""
function compact_isometry(s::BlockLazySector;C=1,
                          X1=s.q1==0 ? 1 : nothing,X2=s.q2==0 ? 1 : nothing,
                          X=s.q1==s.q2 ? 1 : nothing)
    lock(BUILD_LOCK) do
        g=dqcp_generators(s.N); selected=CompactGenerator[]
        for (name,sign) in ((:C,C),(:X1,X1),(:X2,X2),(:X,X))
            sign===nothing && continue
            sign in (-1,1) || throw(ArgumentError("characters must be +1, -1 or nothing"))
            name==:X1 && s.q1!=0 && throw(ArgumentError("X1 changes nonzero q1"))
            name==:X2 && s.q2!=0 && throw(ArgumentError("X2 changes nonzero q2"))
            name==:X && s.q1!=s.q2 && throw(ArgumentError("X exchanges unequal charges"))
            a=generator_action(s.transition_sector,getproperty(g,name),name)
            push!(selected,CompactGenerator(name,a.dim,
              [ChannelAction(b.out_channel,sign*b.coefficient,b.block) for b in a.actions],a.channels))
        end
        isempty(selected) && throw(ArgumentError("select at least one generator, or use unprojected sector"))
        orbit_isometry(Tuple(selected))
    end
end

const DQCP_SUPPORTED_SOLVER_METHODS = (:streaming_nullspace,)

function _validate_dqcp_solver_method(method::Symbol)
    method in DQCP_SUPPORTED_SOLVER_METHODS || throw(ArgumentError(
        "unsupported DQCP solver method :$method; supported methods are " *
        join(string.(DQCP_SUPPORTED_SOLVER_METHODS), ", ")))
    method
end

function _dqcp_solver_method_info(info, requested_method::Symbol)
    kernel_method = hasproperty(info, :method) ? getproperty(info, :method) : :unknown
    merge(info, (requested_method, actual_method=requested_method, kernel_method))
end

function _dqcp_character(name::Symbol, value)
    value === nothing && return nothing
    value isa Real && value in (-1, 1) ||
        throw(ArgumentError("$name must be +1, -1, or nothing"))
    Int(value)
end

function _lift_compact_columns(U::OrbitIsometry, vectors::AbstractMatrix)
    size(vectors, 1) == U.compact_dimension ||
        throw(DimensionMismatch("compact vectors have $(size(vectors,1)) rows; isometry expects $(U.compact_dimension)"))
    lifted = Matrix{Float64}(undef, U.full_dimension, size(vectors, 2))
    for j in axes(vectors, 2)
        mul!(view(lifted, :, j), U, view(vectors, :, j))
    end
    lifted
end

function _full_casimir_certified(values, residuals, representation_status,
                                 tol_casimir::Real)
    length(values) > 0 || return false
    representation_status === :verified || return false
    isfinite(tol_casimir) && tol_casimir > 0 || return false
    length(residuals) == length(values) || return false
    all(isfinite, residuals) && all(r -> 0 <= r <= tol_casimir, residuals)
end

function _attach_dqcp_info(result, s::BlockLazySector; compact::Bool,
                           compact_dimension::Int, selected_characters,
                           tol_casimir::Real)
    full_casimir_certified = _full_casimir_certified(result.values,
        result.casimir_residuals, result.representation_status, tol_casimir)
    info = merge(result.info, (compact, full_dimension=s.dim, compact_dimension,
        selected_characters, return_basis=:full,
        casimir_projection=compact ? :lift_full_project_restrict : :full_streamed_projection,
        full_casimir_certified))
    merge(result, (info=info,))
end

function _restore_compact_dqcp_basis(result, full_action::BlockAction, U::OrbitIsometry,
                                     s::BlockLazySector, target_casimir::Float64,
                                     tol::Float64, tol_casimir::Float64, parallel::Bool,
                                     selected_characters)
    vectors = _lift_compact_columns(U, result.vectors)
    count = length(result.values)
    residuals = zeros(Float64, count)
    casimir_residuals = zeros(Float64, count)
    c2_dev = zeros(Float64, count)
    hv = zeros(Float64, s.dim)
    cv = similar(hv)
    for j in 1:count
        v = view(vectors, :, j)
        mul!(hv, full_action, v)
        residuals[j] = norm(hv .- result.values[j] .* v)
        apply_so5_casimir_streamed!(cv, s, v; parallel)
        casimir_residuals[j] = norm(cv .- target_casimir .* v)
        c2_dev[j] = abs(real(dot(v, cv)) - target_casimir)
    end
    gram_defect = count == 0 ? 0.0 : norm(vectors' * vectors - I)
    gram_tol = max(100eps(Float64), tol)
    h_ok = all(isfinite, residuals) && all(r -> r <= tol, residuals) &&
           isfinite(gram_defect) && gram_defect <= gram_tol
    c_ok = count > 0 && all(isfinite, casimir_residuals) &&
           all(r -> 0 <= r <= tol_casimir, casimir_residuals)

    status = result.status
    representation_status = result.representation_status
    window_status = result.window_status
    window_complete = result.window_complete
    window_evidence = result.window_evidence
    if count > 0
        representation_status = c_ok ? :verified : :rejected
        if !c_ok
            status = :rejected
            window_status = :unverified
            window_complete = false
            window_evidence = merge(window_evidence, (; grade=:unresolved,
                reason=:full_casimir_residual_failed,
                exhaustive_target_space=false, global_minimum_certified=false))
        elseif !h_ok
            # Preserve a solver budget stop as the primary search outcome.
            # The failed full-basis residual remains explicit in evidence and
            # the caller's numerical checks; it must not be relabeled as a
            # completed or locally closed window.
            status = result.status == :budget_exhausted ? :budget_exhausted : :not_converged
            window_status = status == :budget_exhausted ? :budget_exhausted : :unverified
            window_complete = false
            window_evidence = merge(window_evidence, (; grade=:unresolved,
                reason=result.status == :budget_exhausted ?
                    :budget_exhausted_with_full_hamiltonian_residual_failure :
                    :full_hamiltonian_residual_failed,
                exhaustive_target_space=false, global_minimum_certified=false))
        end
    end
    full_casimir_certified = _full_casimir_certified(result.values,
        casimir_residuals, representation_status, tol_casimir)
    info = merge(result.info, (compact=true, full_dimension=s.dim,
        compact_dimension=U.compact_dimension, selected_characters,
        return_basis=:full, casimir_projection=:lift_full_project_restrict,
        full_casimir_certified,
        full_hamiltonian_residuals_checked=(count > 0),
        full_casimir_residuals_checked=(count > 0)))
    merge(result, (; vectors, residuals, casimir_residuals, c2_dev, gram_defect,
        status, representation_status, window_status, window_complete,
        window_evidence, info))
end

"""
    solve_dqcp_sector(s::BlockLazySector, u1::Real=1.0, v1::Real=-0.8717;
                      method::Symbol=:streaming_nullspace,
                      target_casimir::Real=0.0, nev::Int=6, tol::Real=1e-10,
                      tol_casimir::Real=tol, parallel::Bool=true, compact::Bool=false,
                      particle_hole_parity=nothing, X1=nothing, X2=nothing, X=nothing,
                      m_krylov::Int=72, tol_null::Real=0.05, kwargs...)

Geometry-strict, zero-penalty eigensolver for SO(5) DQCP sectors.
The full streamed C2 action is applied during Krylov expansion and is checked
against `tol_casimir` on returned states. The default `compact=false` solves the
full sector. With `compact=true`, provide at least one physical discrete
character: `particle_hole_parity` (P), `X1`, `X2`, or `X`. At M=0, the compact
isometry uses the derived character `C = P*(-1)^L`; omitted characters are left
unprojected. Incompatible charge/character choices fail with an error.

The compact solver represents states in coordinates of the selected isometry U:
compact coordinates `x` lift as `U*x`, and full vectors restrict as `U'*v`.
Both the C2 projection and its action use lift -> full streamed C2 -> restrict,
and returned eigenvectors are lifted back to the public full-sector basis.
`result.info` records the full/compact dimensions, selected characters, requested
and actual solver route, and the underlying FuzzySphereCore kernel separately.
The only supported `method` is `:streaming_nullspace`; other values fail before
any sector or solver work begins.
"""
function solve_dqcp_sector(s::BlockLazySector, u1::Real=1.0, v1::Real=-0.8717;
                           method::Symbol=:streaming_nullspace,
                           target_casimir::Real=0.0, nev::Int=6, tol::Real=1e-10,
                           tol_casimir::Real=tol, parallel::Bool=true, compact::Bool=false,
                           particle_hole_parity=nothing, X1=nothing, X2=nothing, X=nothing,
                           m_krylov::Int=72, tol_null::Real=0.05,
                           v_initial::Union{Nothing,AbstractVecOrMat}=nothing, kwargs...)
    requested_method = _validate_dqcp_solver_method(method)
    parity = _dqcp_character(:particle_hole_parity, particle_hole_parity)
    x1 = _dqcp_character(:X1, X1)
    x2 = _dqcp_character(:X2, X2)
    x = _dqcp_character(:X, X)
    isodd(s.two_L) && parity !== nothing &&
        throw(ArgumentError("particle_hole_parity conversion requires integer L (even two_L)"))
    cchar = parity === nothing ? nothing : parity * (-1)^(s.two_L ÷ 2)
    selected_characters = (particle_hole_parity=parity, C=cchar, X1=x1, X2=x2, X=x)
    any_selected = any(value -> value !== nothing, (parity, x1, x2, x))
    compact || !any_selected ||
        throw(ArgumentError("discrete characters require compact=true"))
    compact && !any_selected &&
        throw(ArgumentError("compact=true requires at least one explicit character: particle_hole_parity, X1, X2, or X"))

    try
        U = if compact
            compact_isometry(s; C=cchar, X1=x1, X2=x2, X=x)
        else
            nothing
        end
        if U !== nothing
            U.full_dimension == s.dim ||
                throw(DimensionMismatch("compact isometry ambient dimension $(U.full_dimension) != full sector dimension $(s.dim)"))
            U.compact_dimension > 0 ||
                throw(ArgumentError("selected discrete characters have no states in this sector"))
            nev <= U.compact_dimension ||
                throw(ArgumentError("nev=$nev exceeds selected compact dimension $(U.compact_dimension)"))
        end

        full_action = BlockAction(s, Float64(u1), Float64(v1); parallel=parallel)
        A = U === nothing ? full_action : CompactAction(full_action, U)
        # Clear prepare-time 64-shard atomic transition caches to eliminate resident memory leaks.
        clear_atomic_caches!()
        basis_dim = U === nothing ? s.dim : U.compact_dimension
        sync_purge_memory!("Pre-Solve DQCP (N=$(s.N), 2L=$(s.two_L), q1=$(s.q1), q2=$(s.q2), basis=$basis_dim)"; wait_seconds=2.0, verbose=true)

        project_casimir = if U === nothing
            V_act -> project_so5_casimir_subspace(s, V_act; parallel=parallel, cleanup_mode=:deferred)
        else
            V_act -> project_so5_casimir_subspace(s, _lift_compact_columns(U, V_act);
                parallel=parallel, cleanup_mode=:deferred)
        end
        casimir_action! = if U === nothing
            (out, xvec) -> apply_so5_casimir_streamed!(out, s, xvec; parallel=parallel)
        else
            full_input = zeros(Float64, s.dim)
            full_output = similar(full_input)
            (out, xvec) -> begin
                mul!(full_input, U, xvec)
                apply_so5_casimir_streamed!(full_output, s, full_input; parallel=parallel)
                mul!(out, adjoint(U), full_output)
                nothing
            end
        end
        seed = if U === nothing || v_initial === nothing || !(eltype(v_initial) <: Complex)
            v_initial
        elseif v_initial isa AbstractVector
            hcat(real.(v_initial), imag.(v_initial))
        else
            hcat(real.(v_initial), imag.(v_initial))
        end
        solved = FuzzySphereCore.MemoryGovernance.with_workspace_arena() do
            solve_nullspace_projected(A, project_casimir;
                target_casimir=Float64(target_casimir),
                casimir_action! = casimir_action!,
                tol_casimir=Float64(tol_casimir),
                nev=nev, m_krylov=m_krylov, tol=tol,
                tol_null=Float64(tol_null), v_initial=seed, kwargs...)
        end
        solved = merge(solved, (info=_dqcp_solver_method_info(solved.info,
            requested_method),))
        U === nothing ? _attach_dqcp_info(solved, s; compact=false,
            compact_dimension=s.dim, selected_characters, tol_casimir) :
            _restore_compact_dqcp_basis(solved, full_action, U, s,
                Float64(target_casimir), Float64(tol), Float64(tol_casimir),
                parallel, selected_characters)
    finally
        clear_atomic_caches!()
    end
end

# Deprecated legacy wrapper with explicit warning
function solve_penalized_sector(s::BlockLazySector, u1::Real=1.0, v1::Real=-0.8717;
                                target_casimir::Real=0.0, mu::Real=0.0, nev::Int=6, tol::Real=1e-10,
                                parallel::Bool=true, method=:nullspace, kwargs...)
    if mu != 0.0
        @warn "solve_penalized_sector and penalty parameter mu=$mu are deprecated and deactivated! Redirecting to zero-penalty solve_dqcp_sector (Streaming Nullspace Projection)."
    end
    solve_dqcp_sector(s, u1, v1; target_casimir=target_casimir, nev=nev, tol=tol, parallel=parallel, kwargs...)
end
end
