module SO5DQCP
using LinearAlgebra
import FuzzySphereCore: at, action_workspace, apply, apply!
export build_sector, hamiltonian, affine_family, compact_isometry, BlockAction, CompactAction, density_reduced, density_tensor, DensityTensor, tensor_from_blocks, coupled_tensor
include("angular.jl")
include("tower.jl")
include("channels.jl")
include("transitions.jl")

function build_lazy_sector(N::Int; two_L::Int=0,q1::Int=0,q2::Int=0,tower=Tower(N),parallel_assembly=true)
    2 <= N <= 15 || throw(ArgumentError("N must be in 2:15 for Int Fock bits"))
    tower.N==N || throw(DimensionMismatch("tower has another N"))
    t=tower;prepare_highest_weights!(t)
    channels,dim=four_channels(t,two_L,q1,q2;parallel=parallel_assembly && N>=8)
    dim>0 || throw(ArgumentError("empty sector"))
    p,res=pandya_coefficients(N,2(N-1)); pandya=sort(collect(p);by=first)
    lookup=Dict((cluster_key(cluster13(c)),cluster_key(cluster24(c)))=>i for (i,c) in enumerate(channels))
    tables=cluster_transition_tables(t,channels,2(N-1),pandya;parallel=parallel_assembly)
    LazyFourSector(N,q1,q2,two_L,dim,t,channels,lookup,tables,pandya,Dict{Int,Matrix{Float64}}(),res)
end
include("blocks.jl")
include("symmetry.jl")
include("action.jl")
include("tensors.jl")
include("observables.jl")
export bilinear_tensor, flavour_charge, vector_tensor, so5_casimir, observable_sector, generator_candidates
function build_sector(N::Int;tower=Tower(N),cache_recoupling=true,kwargs...)
    lock(tower.build_lock) do
        build=()->build_block_lazy_sector(N;tower,kwargs...)
        cache_recoupling ? with_recoupling_cache(build) : build()
    end
end
"""Select exact-L C=P*Ry and one-dimensional characters of the charge stabilizer.
At M=0, physical particle-hole parity is P=C*(-1)^L. Omit a generator with nothing;
X1/X2 require their respective charge zero, and X requires q1=q2.
"""
function compact_isometry(s::BlockLazySector;C=1,
                          X1=s.q1==0 ? 1 : nothing,X2=s.q2==0 ? 1 : nothing,
                          X=s.q1==s.q2 ? 1 : nothing)
    lock(s.transition_sector.tower.build_lock) do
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
end
