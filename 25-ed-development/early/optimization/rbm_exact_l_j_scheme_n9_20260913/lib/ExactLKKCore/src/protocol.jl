"""Interface implemented by a model package that supplies exact-angular blocks."""
abstract type AbstractExactLAdapter end

"""Capability marker used by adapter support checks."""
abstract type AbstractExactLFeature end

"""Square Hamiltonian-block construction."""
struct HamiltonianFeature <: AbstractExactLFeature end

"""A rectangular tensor component from a source block to a target block."""
struct TensorTransition{L} <: AbstractExactLFeature
    label::L
    two_rank::Int
    two_component::Int
    function TensorTransition(label::L, two_rank::Integer,
                              two_component::Integer=0) where {L}
        rank = Int(two_rank)
        component = Int(two_component)
        rank >= 0 || throw(ArgumentError("two_rank must be non-negative"))
        abs(component) <= rank ||
            throw(ArgumentError("two_component lies outside the tensor rank"))
        iseven(rank - component) ||
            throw(ArgumentError("two_rank and two_component must have equal parity"))
        new{L}(label, rank, component)
    end
end
TensorTransition(; label=:tensor, two_rank::Integer,
                 two_component::Integer=0) =
    TensorTransition(label, two_rank, two_component)

"""A coordinate map between an adapter basis and another representation."""
struct CoordinateLift{L} <: AbstractExactLFeature
    label::L
end
CoordinateLift() = CoordinateLift(:default)

"""Model-owned block key, doubled angular momentum, and Hamiltonian parameters."""
struct BlockSpec{K,P}
    key::K
    two_L::Int
    parameters::P
    function BlockSpec(key::K, two_L::Integer, parameters::P) where {K,P}
        value = Int(two_L)
        value >= 0 || throw(ArgumentError("two_L must be non-negative"))
        new{K,P}(key, value, parameters)
    end
end
BlockSpec(key; two_L::Integer=0, parameters=nothing) =
    BlockSpec(key, two_L, parameters)

"""A target-by-source transition request with an explicit feature marker."""
struct TransitionSpec{S<:BlockSpec,T<:BlockSpec,F<:AbstractExactLFeature}
    source::S
    target::T
    feature::F
end
TransitionSpec(source::BlockSpec, target::BlockSpec;
               feature::AbstractExactLFeature) =
    TransitionSpec(source, target, feature)

struct UnsupportedFeatureError <: Exception
    adapter_type::DataType
    feature
    detail::String
end
function Base.showerror(io::IO, error::UnsupportedFeatureError)
    print(io, "unsupported exact-angular feature ", error.feature,
          " for ", error.adapter_type)
    isempty(error.detail) || print(io, ": ", error.detail)
end

"""Checked square block. `operator` is always finite and Hermitian."""
struct ExactLBlock{S,B,M,F,D}
    spec::S
    basis::B
    operator::M
    fingerprint::F
    metadata::D
end

"""Checked rectangular transition stored in target-by-source orientation."""
struct ExactLTransition{S,SB,TB,M,SF,TF,D}
    spec::S
    source_basis::SB
    target_basis::TB
    operator::M
    source_fingerprint::SF
    target_fingerprint::TF
    metadata::D
end

hamiltonian(block::ExactLBlock) = block.operator

"""Adapters opt in to every feature; the safe default is unsupported."""
supports(::AbstractExactLAdapter, ::AbstractExactLFeature, args...) = false
supports(adapter::AbstractExactLAdapter, ::Type{HamiltonianFeature}, args...) =
    supports(adapter, HamiltonianFeature(), args...)
supports(adapter::AbstractExactLAdapter, ::Type{CoordinateLift}, args...) =
    supports(adapter, CoordinateLift(), args...)
supports(::AbstractExactLAdapter, ::Type{<:AbstractExactLFeature}, args...) = false
supports(adapter::AbstractExactLAdapter, spec::BlockSpec) =
    supports(adapter, HamiltonianFeature(), spec)
supports(adapter::AbstractExactLAdapter, spec::TransitionSpec) =
    supports(adapter, spec.feature, spec)

function build_block(adapter::AbstractExactLAdapter, spec::BlockSpec; kwargs...)
    throw(UnsupportedFeatureError(typeof(adapter), HamiltonianFeature(),
                                  "build_block is not implemented"))
end

function build_transition(adapter::AbstractExactLAdapter,
                          spec::TransitionSpec; kwargs...)
    throw(UnsupportedFeatureError(typeof(adapter), spec.feature,
                                  "build_transition is not implemented"))
end

function basis_fingerprint(adapter::AbstractExactLAdapter, basis)
    throw(UnsupportedFeatureError(typeof(adapter), CoordinateLift(:fingerprint),
                                  "basis_fingerprint is not implemented"))
end

@inline _finite_matrix(matrix) = all(isfinite, matrix isa SparseMatrixCSC ?
                                     nonzeros(matrix) : matrix)

function _basis_length(basis, label::AbstractString)
    applicable(length, basis) ||
        throw(ArgumentError("$label basis must implement length"))
    dimension = length(basis)
    dimension >= 1 || throw(ArgumentError("$label basis must be non-empty"))
    return dimension
end

"""Validate dimensions, finite entries, and Hermiticity of a block."""
function check_block(block::ExactLBlock; hermiticity_tol::Real=2.0e-11)
    matrix = block.operator
    size(matrix, 1) == size(matrix, 2) ||
        throw(DimensionMismatch("Hamiltonian must be square"))
    size(matrix, 1) == _basis_length(block.basis, "block") ||
        throw(DimensionMismatch("Hamiltonian dimension does not match its basis"))
    _finite_matrix(matrix) || throw(ArgumentError("Hamiltonian contains non-finite values"))
    isfinite(hermiticity_tol) && hermiticity_tol >= 0 ||
        throw(ArgumentError("hermiticity_tol must be finite and non-negative"))
    defect = norm(matrix - matrix') / max(norm(matrix), 1.0)
    isfinite(defect) && defect <= hermiticity_tol ||
        throw(ArgumentError("Hamiltonian is not Hermitian: relative defect=$defect"))
    block.fingerprint === nothing &&
        throw(ArgumentError("block basis fingerprint must be present"))
    return block
end

"""Validate target-by-source orientation, basis dimensions, and finite entries."""
function check_transition(transition::ExactLTransition)
    matrix = transition.operator
    source_dimension = _basis_length(transition.source_basis, "source")
    target_dimension = _basis_length(transition.target_basis, "target")
    size(matrix) == (target_dimension, source_dimension) ||
        throw(DimensionMismatch("transition must have target×source dimensions " *
                                "($target_dimension, $source_dimension)"))
    _finite_matrix(matrix) ||
        throw(ArgumentError("transition contains non-finite values"))
    transition.source_fingerprint === nothing &&
        throw(ArgumentError("source basis fingerprint must be present"))
    transition.target_fingerprint === nothing &&
        throw(ArgumentError("target basis fingerprint must be present"))
    return transition
end

function checked_block(adapter::AbstractExactLAdapter, spec::BlockSpec,
                       basis, operator; metadata=NamedTuple(),
                       hermiticity_tol::Real=2.0e-11)
    block = ExactLBlock(spec, basis, operator,
                        basis_fingerprint(adapter, basis), metadata)
    return check_block(block; hermiticity_tol=hermiticity_tol)
end

function checked_transition(adapter::AbstractExactLAdapter,
                            spec::TransitionSpec, source_basis, target_basis,
                            operator; metadata=NamedTuple())
    transition = ExactLTransition(
        spec, source_basis, target_basis, operator,
        basis_fingerprint(adapter, source_basis),
        basis_fingerprint(adapter, target_basis), metadata)
    return check_transition(transition)
end
