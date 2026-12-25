module SO5DQCP
using LinearAlgebra
import FuzzySphereCore: at, action_workspace, PenaltyAction, solve_penalized_eigenspace, sync_purge_memory!
export build_sector, hamiltonian, affine_family, compact_isometry, BlockAction, CompactAction, density_reduced, density_tensor, DensityTensor, tensor_from_blocks, coupled_tensor, solve_penalized_sector
include("angular.jl")
include("tower.jl")
include("channels.jl")
include("transitions.jl")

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

"""
Solve the lowest physical states of a sector using model-agnostic spectral shift penalty.
Avoids explicit construction or storage of the large isometry projector W.
"""
function solve_penalized_sector(s::BlockLazySector, u1::Real=1.0, v1::Real=-0.8717;
                                target_casimir::Real=0.0, mu::Real=3.0, nev::Int=6, tol::Real=1e-10,
                                parallel::Bool=true, kwargs...)
    # In PRX 14, 021044 (2024), H = u1*H_den + v1*H_pair with v1=-0.8717 (attractive pairing)
    # Explicitly pass parallel=true to engage all CPU cores in BlockAction and Casimir!
    A = BlockAction(s, Float64(u1), Float64(v1); parallel=parallel)
    C2 = so5_casimir(s; parallel=parallel)
    
    # 强制同步内存净化屏障：物理清除装配阶段一切瞬态垃圾并等待内核页表归还
    sync_purge_memory!("Pre-Solve DQCP (N=$(s.N), 2L=$(s.two_L), q1=$(s.q1), q2=$(s.q2))"; wait_seconds=2.0, verbose=true)
    
    solve_penalized_eigenspace(A, C2; target_casimir=Float64(target_casimir), mu=Float64(mu), nev=nev, tol=tol, kwargs...)
end
include("cleanup.jl")
end
