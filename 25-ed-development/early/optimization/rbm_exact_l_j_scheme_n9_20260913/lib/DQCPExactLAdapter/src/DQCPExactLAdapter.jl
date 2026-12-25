module DQCPExactLAdapter

using ExactLKKCore

import ExactLKKCore: basis_fingerprint, build_block, supports

# This is the only model-physics integration point. Keep the large backend in
# its established location and make the package boundary visible in review.
const FOUR_TOWER_BACKEND_SOURCE = normpath(joinpath(
    @__DIR__, "..", "..", "..", "exact_l_backend", "FourTowerDQCP.jl"))
isfile(FOUR_TOWER_BACKEND_SOURCE) || error(
    "missing four-tower DQCP backend at $FOUR_TOWER_BACKEND_SOURCE")
Base.include_dependency(FOUR_TOWER_BACKEND_SOURCE)
include(FOUR_TOWER_BACKEND_SOURCE)
using .FourTowerDQCP

export DQCPBlockKey, DQCPHamiltonianParameters, DQCPExactLBasis,
       DQCPAdapter, DQCP_ADAPTER, KDagKFeature, OPEFeature,
       DEFAULT_V0, COUPLING_TREE, build_dqcp_block,
       noncore_capabilities, FOUR_TOWER_BACKEND_SOURCE

const DEFAULT_V0 = -0.915
const COUPLING_TREE = "(1,3)|(2,4)"
const FOUR_FLAVOURS = 4
const CERTIFIED_Q1 = 0
const CERTIFIED_Q2 = 0
const CERTIFIED_TWO_L = 0

"""Orbital count and the two explicit four-flavour charge labels."""
struct DQCPBlockKey
    N::Int
    q1::Int
    q2::Int
    function DQCPBlockKey(N::Integer, q1::Integer=0, q2::Integer=0)
        Int(N) >= 1 || throw(ArgumentError("N must be positive"))
        new(Int(N), Int(q1), Int(q2))
    end
end
DQCPBlockKey(N::Integer; q1::Integer=0, q2::Integer=0) =
    DQCPBlockKey(N, q1, q2)

"""The sole model coefficient in `H = Hden + V0 Hpair`."""
struct DQCPHamiltonianParameters
    V0::Float64
    function DQCPHamiltonianParameters(V0::Real)
        value = Float64(V0)
        isfinite(value) || throw(
            ArgumentError("V0 must be finite"))
        new(value)
    end
end
DQCPHamiltonianParameters(; V0::Real=DEFAULT_V0) =
    DQCPHamiltonianParameters(V0)

"""Explicit ordered basis identity for the balanced four-tower tree."""
struct DQCPExactLBasis
    N::Int
    particle_number::Int
    q1::Int
    q2::Int
    two_L::Int
    coupling_tree::String
    channels::Vector{FourTowerDQCP.FourChannel}
    dimension::Int
end
Base.length(basis::DQCPExactLBasis) = basis.dimension

"""Direct K-dagger-K construction is a separate, unsupported capability."""
struct KDagKFeature{L} <: AbstractExactLFeature
    label::L
end
KDagKFeature() = KDagKFeature(:default)

"""OPE construction is a separate, unsupported capability."""
struct OPEFeature{L} <: AbstractExactLFeature
    label::L
end
OPEFeature() = OPEFeature(:default)

struct DQCPAdapter <: AbstractExactLAdapter end
const DQCP_ADAPTER = DQCPAdapter()

function _parameters(parameters)
    parameters === nothing && return DQCPHamiltonianParameters()
    parameters isa DQCPHamiltonianParameters || throw(
        ArgumentError("parameters must be DQCPHamiltonianParameters"))
    return parameters
end

function supports(::DQCPAdapter, ::HamiltonianFeature, spec::BlockSpec)
    spec.key isa DQCPBlockKey || return false
    try
        _parameters(spec.parameters)
    catch
        return false
    end
    key = spec.key
    return key.N == 4 && key.q1 == CERTIFIED_Q1 &&
           key.q2 == CERTIFIED_Q2 && spec.two_L == CERTIFIED_TWO_L
end

@inline function _fnv1a64(value::UInt64, text)
    hash = value
    for byte in codeunits(string(text))
        hash = (hash ⊻ UInt64(byte)) * UInt64(0x00000100000001b3)
    end
    return (hash ⊻ UInt64(0xff)) * UInt64(0x00000100000001b3)
end

function basis_fingerprint(::DQCPAdapter, basis::DQCPExactLBasis)
    hash = UInt64(0xcbf29ce484222325)
    for value in (basis.N, basis.particle_number, basis.q1, basis.q2,
                  basis.two_L, basis.coupling_tree, basis.dimension)
        hash = _fnv1a64(hash, value)
    end
    for channel in basis.channels
        for field in fieldnames(typeof(channel))
            hash = _fnv1a64(hash, getfield(channel, field))
        end
    end
    return "dqcp-four-tower-fnv1a64:" * string(hash; base=16, pad=16)
end

function _basis(sector::FourTowerDQCP.FourSector)
    return DQCPExactLBasis(
        sector.N, 2sector.N, sector.q1, sector.q2, sector.two_L,
        COUPLING_TREE, sector.channels, sector.dim)
end

function build_block(adapter::DQCPAdapter, spec::BlockSpec)
    supports(adapter, HamiltonianFeature(), spec) || throw(
        UnsupportedFeatureError(
            typeof(adapter), HamiltonianFeature(),
            "certified dense blocks require N=4, q1=q2=0, and two_L=0"))
    key = spec.key::DQCPBlockKey
    parameters = _parameters(spec.parameters)
    sector = FourTowerDQCP.build_sector(
        key.N; q1=key.q1, q2=key.q2, two_L=spec.two_L)
    hden = FourTowerDQCP.dense_component(sector, :Hden)
    hpair = FourTowerDQCP.dense_component(sector, :Hpair)
    operator = hden .+ parameters.V0 .* hpair
    basis = _basis(sector)
    metadata = (
        backend_sector=sector,
        components=(Hden=hden, Hpair=hpair),
        adapter="four-flavour-balanced-tree-v1",
        model="four-flavour-half-filled-dqcp",
        flavour_count=FOUR_FLAVOURS,
        particle_number=2key.N,
        charges=(q1=key.q1, q2=key.q2),
        angular_momentum=(convention="doubled", two_L=spec.two_L),
        coupling_tree=COUPLING_TREE,
        hamiltonian="Hden + V0*Hpair",
        V0=parameters.V0,
        certified_dense_scope=true,
        assembly_threads=1,
    )
    return checked_block(
        adapter, spec, basis, operator; metadata=metadata,
        hermiticity_tol=2.0e-11)
end

function build_dqcp_block(
        N::Integer; q1::Integer=0, q2::Integer=0, two_L::Integer=0,
        parameters::DQCPHamiltonianParameters=DQCPHamiltonianParameters())
    spec = BlockSpec(DQCPBlockKey(N, q1, q2), two_L, parameters)
    return build_block(DQCP_ADAPTER, spec)
end

"""Existing backend paths deliberately kept outside the generic protocol."""
function noncore_capabilities(::DQCPAdapter=DQCP_ADAPTER)
    return (
        n6_dense=(
            available=true, protocol_supported=false, dimension=556,
            promotion_requirement="focused test with dense_limit >= 556"),
        n8_matrix_free=(
            available=true, protocol_supported=false,
            backend="PackedFourOperator"),
        n9_matrix_free=(
            available=true, protocol_supported=false,
            backend="BlockLazyOperator"),
    )
end

end # module
