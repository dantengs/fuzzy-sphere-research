module GammaChannel
using LinearAlgebra
include("singlet_coordinates.jl")
include("reduced_action.jl")
include("solver.jl")
export build_channel, solve_channel

"""Construct one SO5 row-length-labelled channel and its reduced Hv.
No discrete character is implicitly selected. Construction uses only the
angular intermediates required by the scalar Hamiltonian at the final layer.
"""
function build_channel(N::Int,L::Int,R::Tuple{Int,Int};Ne::Int=2N,g::Real,
                       label_convention::Symbol=:so5_rows)
    label_convention==:so5_rows || throw(ArgumentError("Use explicit SO5 row-length labels"))
    L>=0 || throw(ArgumentError("negative orbital L"))
    0<=Ne<=4N && iseven(Ne) || throw(ArgumentError("invalid even particle number"))
    ctx=SingletCoordinates.Context(N;R)
    Ne>=ctx.seed_particles || throw(ArgumentError("particle number below primitive seed"))
    p=(Ne-ctx.seed_particles)÷2
    layer=SingletCoordinates.build!(ctx,p;target_L=L,retain_history=false)
    parent_dims=p>0 ? ctx.layers[end-1].dims : Dict{Int,Int}()
    H=GammaReducedAction.build_action(N,p,L,layer.dims,parent_dims,layer.D,layer.E;R,Ne,g)
    report=Dict("N"=>N,"Ne"=>Ne,"L"=>L,"R_so5_rows"=>collect(R),
        "dimension"=>size(H,1),"layers"=>[q.metrics for q in ctx.layers],
        "action_storage"=>GammaReducedAction.action_storage(H),
        "coordinate_context_summarysize_before_release"=>Base.summarysize(ctx),
        "scope"=>"Single irrep, before optional discrete characters; small-N development backend")
    # H holds only required RME blocks; the context and triangular factors
    # become unreachable on return. No coordinate reconstruction in Hv.
    (;H,report)
end
function solve_channel(N::Int,L::Int,R::Tuple{Int,Int};g::Real,nev::Int,Ne::Int=2N,
                       label_convention::Symbol=:so5_rows,kwargs...)
    channel=build_channel(N,L,R;g,Ne,label_convention)
    states=GammaSolver.low_states(channel.H;nev,kwargs...)
    (;channel...,states)
end
end
