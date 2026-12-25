module SO5DQCP
using LinearAlgebra
import FuzzySphereCore: at, action_workspace
export build_sector, hamiltonian, affine_family, compact_isometry, BlockAction, CompactAction
include("angular.jl")
include("tower.jl")
include("channels.jl")
include("transitions.jl")

function build_lazy_sector(N::Int; two_L::Int=0,q1::Int=0,q2::Int=0)
    2 <= N <= 15 || throw(ArgumentError("N must be in 2:15 for Int Fock bits"))
    t=Tower(N); channels,dim=four_channels(t,two_L,q1,q2)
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
build_sector(N::Int;kwargs...)=lock(() -> build_block_lazy_sector(N;kwargs...),BUILD_LOCK)
function compact_isometry(s::BlockLazySector)
    s.q1==s.q2==0 || throw(ArgumentError("C+ W+++ compact projection requires q1=q2=0"))
    lock(() -> orbit_isometry(compact_projector(build_cd8(s.transition_sector))),BUILD_LOCK)
end
end



