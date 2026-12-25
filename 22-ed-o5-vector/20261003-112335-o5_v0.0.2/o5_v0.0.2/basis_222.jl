module O5Basis222

using FuzzifiED
using FuzzifiED.SO3lver
using LinearAlgebra

export build_segments, build_space, segment_sectors

const MODUL = Int64[1,1,1,1,2]

"""All reachable segment particle numbers; only true conserved charges fixed."""
function segment_sectors(n::Int,part::Int,q1::Int,q2::Int,parity::Int)
    n>=3 || throw(ArgumentError("Norb>=3 required"))
    part in 1:3 || throw(ArgumentError("part must be1,2,3"))
    parity in (0,1) || throw(ArgumentError("parity is Nv modulo2"))
    columns=Vector{Int64}[]
    if part<=2
        charge=part==1 ? q1 : q2
        for ne in 0:n
            iseven(ne+charge) || continue
            plus=(ne+charge)÷2;minus=(ne-charge)÷2
            0<=plus<=n && 0<=minus<=n || continue
            push!(columns,Int64[ne,mod((n-1)*ne,2),part==1 ? charge : 0,
                               part==2 ? charge : 0,mod(ne,2)])
        end
    else
        pz=mod(parity-q1-q2,2)
        for ne in 0:n
            any(nz->mod(nz,2)==pz && 0<=ne-nz<=n,0:min(ne,n)) || continue
            push!(columns,Int64[ne,mod((n-1)*ne,2),0,0,pz])
        end
    end
    isempty(columns) && throw(ArgumentError("no segment sectors for requested charges"))
    return reduce(hcat,columns)
end

function segment_qns(n,part)
    f1=part==1 ? [1,-1] : [0,0]
    f2=part==2 ? [1,-1] : [0,0]
    pv=part==3 ? [1,0] : [1,1]
    return [GetNeQNDiag(2n),GetLz2QNDiag(n,2),GetFlavQNDiag(n,2,f1,1),
            GetFlavQNDiag(n,2,f2,2),GetFlavQNDiag(n,2,pv,0,2)]
end

function build_segments(n::Int; q1::Int=0,q2::Int=0,parity::Int=0,num_th::Int=1)
    num_th>=1 || throw(ArgumentError("num_th>=1 required"))
    sectors=[segment_sectors(n,p,q1,q2,parity) for p in 1:3]
    spaces=SegSpace{Float64}[]
    for p in 1:3
        if p==2 && q1==q2==0
            # Here A and B have identical local occupation sets and all sec
            # values coincide; the nonzero Cartan rows are both fixed to0.
            sectors[1]==sectors[2] || error("cannot share unlike segment metadata")
            push!(spaces,spaces[1])
        else
            qns=segment_qns(n,p)
            push!(spaces,BuildSegSpace(2n,sectors[p],qns,GetLzLpTerms(n,2),
                         zero(Terms),[0.0],MODUL;eltype=Float64,num_th,disp_std=false))
        end
    end
    return (;n,q1,q2,parity,spaces,ident_seg=q1==q2==0 ? [1,1,2] : [1,2,3])
end

function build_space(segments,L::Int)
    L>=0 || throw(ArgumentError("L must be nonnegative"))
    n,q1,q2,parity=segments.n,segments.q1,segments.q2,segments.parity
    BuildCompSpace(segments.spaces,Int64[n,0,q1,q2,parity],2L;disp_std=false)
end

end
