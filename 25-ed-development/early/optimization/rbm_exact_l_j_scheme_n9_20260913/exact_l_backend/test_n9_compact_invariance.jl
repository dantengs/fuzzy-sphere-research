using LinearAlgebra

include(joinpath(@__DIR__, "FourTowerCD8.jl"))
using .FourTowerCD8

const LIMIT=1e-12
const SOURCE_FILES=(joinpath(@__DIR__, "FourTowerCD8.jl"),
                    joinpath(@__DIR__, "FourTowerDQCP.jl"))
function fnv1a64(bytes)
    value=UInt64(0xcbf29ce484222325)
    for byte in bytes; value=(value ⊻ UInt64(byte))*UInt64(0x100000001b3); end
    string(value;base=16,pad=16)
end
source_hashes=Dict(basename(path)=>fnv1a64(read(path)) for path in SOURCE_FILES)

block_seconds=@elapsed sector=FourTowerCD8.FourTowerDQCP.build_block_lazy_sector(9)
action_seconds=@elapsed actions=build_cd8(sector.transition_sector)
projector=compact_projector(actions)
isometry_seconds=@elapsed U=orbit_isometry(projector)
U.compact_dimension==14238 || error("N9 compact dimension")

hden=FourTowerCD8.FourTowerDQCP.BlockLazyOperator(sector,:Hden)
hpair=FourTowerCD8.FourTowerDQCP.BlockLazyOperator(sector,:Hpair)
probes=Vector{NamedTuple}()
for seed in (0.071,0.137,0.223)
    x=[sin(seed*i)+cos((seed+0.019)*i*i) for i in 1:U.compact_dimension]
    x./=norm(x); full=lift(U,x)
    membership=norm(projector*full-full)
    generator_membership=maximum(norm(g*full-full) for g in (actions.C,actions.X1,actions.X2,actions.X))
    restrict_lift=norm(restrict(U,full)-x)
    lift_norm=abs(dot(full,full)-1.0)
    hden_leak=leakage(hden,U,x)
    hpair_leak=leakage(hpair,U,x)
    values=(seed=seed, membership=membership,
            generator_membership=generator_membership,
            restrict_lift=restrict_lift,lift_norm=lift_norm,
            hden_leakage=hden_leak,hpair_leakage=hpair_leak)
    maximum((membership,generator_membership,restrict_lift,lift_norm,hden_leak,hpair_leak))<=LIMIT ||
        error("N9 compact invariance gate failed: $values")
    push!(probes,values)
end

println((
    gate="n9-compact-invariance/v1", dimension=sector.dim,
    compact_dimension=U.compact_dimension, threshold=LIMIT,
    block_seconds=block_seconds,action_seconds=action_seconds,
    isometry_seconds=isometry_seconds,threads=Threads.nthreads(),
    summarysize=Base.summarysize((sector,actions,U,hden,hpair)),
    peak_memory_bytes=Sys.maxrss(),source_hashes=source_hashes,probes=probes,
    passed=true,
))
