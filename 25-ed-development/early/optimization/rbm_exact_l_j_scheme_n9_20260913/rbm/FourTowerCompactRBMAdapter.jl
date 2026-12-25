module FourTowerCompactRBMAdapter

include(joinpath(@__DIR__, "FourTowerRBMAdapter.jl"))
using .FourTowerRBMAdapter
include(joinpath(@__DIR__, "..", "exact_l_backend", "FourTowerCD8.jl"))

export FourTowerCD8, FourTowerRBMAdapter, build_four_tower_compact_backend

"""Production-shaped C+, W+++ compact exact-L bridge (14,238 states at N=9)."""
function build_four_tower_compact_backend(N::Int=9)
    cd8 = FourTowerCD8
    sector = cd8.FourTowerDQCP.build_block_lazy_sector(
        N; two_L=0, q1=0, q2=0,
    )
    actions = cd8.build_cd8(sector.transition_sector)
    projector = cd8.compact_projector(actions)
    isometry = cd8.orbit_isometry(projector)
    den_full = cd8.FourTowerDQCP.BlockLazyOperator(sector, :Hden)
    pair_full = cd8.FourTowerDQCP.BlockLazyOperator(sector, :Hpair)
    den_compact = cd8.CompactOperator(den_full, isometry)
    pair_compact = cd8.CompactOperator(pair_full, isometry)
    # `actions` and `projector` are construction-only objects.  Retaining them
    # in `backend.native` kept the complete signed-generator blocks alive for
    # every N=9 solve even though the orbit isometry is self-contained.
    native = (
        sector=sector, isometry=isometry,
        hden=den_compact, hpair=pair_compact,
    )
    return build_operator_backend(
        N, den_compact, pair_compact;
        label="CompactCplusWplusplusplus:L=0:q1=q2=0", native=native,
    )
end

end # module
