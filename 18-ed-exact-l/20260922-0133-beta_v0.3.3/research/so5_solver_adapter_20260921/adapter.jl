module SO5SingletAdapter
using LinearAlgebra, Serialization
using FuzzySphereCore, SO5DQCP
const D=SO5DQCP
export build_singlet, save_operator, load_operator, solve_reduced

"""Explicit opt-in small-sector adapter. It is not the large-N direct pair recurrence."""
struct ReducedOperator
    schema::Int
    N::Int
    L::Int
    C::Int
    density::Matrix{Float64}
    pair::Matrix{Float64}
end

function rootmatrix(dx,dy)
    gen=[-im*(D.SO5_GAMMAS[a]*D.SO5_GAMMAS[b]-D.SO5_GAMMAS[b]*D.SO5_GAMMAS[a]) for a in 1:5 for b in a+1:5]
    pieces=[vec([D.SO5_CHARGES[f].-D.SO5_CHARGES[g]==(dx,dy) ? T[f,g] : 0im for f in 1:4,g in 1:4]) for T in gen]
    factor=svd(hcat(pieces...)); @assert count(>(1e-10),factor.S)==1
    F=reshape(factor.U[:,1],4,4); phase=F[argmax(abs.(F))]
    F .*= conj(phase)/abs(phase)
    @assert norm(imag.(F))<1e-12
    real.(F)
end

# Contract the production factorization directly into the reduced coordinates.
function reduced_component(s,B,tasks;reverse=false)
    r=size(B,2)
    layouts=[zeros(g.dim24,g.dim13,r) for g in s.groups]
    for k in 1:r
        D.gather_layout!([view(t,:,:,k) for t in layouts],s,view(B,:,k))
    end
    h=zeros(r,r)
    for t in tasks
        left=layouts[t.out_group]; right=layouts[t.in_group]
        for b in 1:r
            v=t.R24*view(right,:,:,b)*transpose(t.R13)
            for a in 1:r
                z=t.coefficient*dot(view(left,:,:,a),v)
                h[a,b]+=z
                reverse && (h[b,a]+=z)
            end
        end
    end
    h
end

function build_singlet(N;L=2,C=1,max_compact_dim=2000,atol=1e-10)
    N<=6 || throw(ArgumentError("Dense diagnostic adapter is limited to N<=6; use the large-N recurrence development path."))
    C in (-1,1) || throw(ArgumentError("C must be ±1"))
    timing=Dict{String,Float64}()
    timing["source_seconds"]=@elapsed begin
        tower=D.Tower(N); D.prepare_highest_weights!(tower)
        s=D.build_sector(N;two_L=2L,tower)
        U=D.compact_isometry(s;C,X1=1,X2=1,X=1)
        size(U,2)<=max_compact_dim || throw(ArgumentError("compact dimension exceeds explicit dense budget"))
        Umat=apply(U,Matrix{Float64}(I,size(U,2),size(U,2)))
    end
    timing["singlet_basis_seconds"]=@elapsed begin
        roots=[rootmatrix(1,-1),rootmatrix(0,2)]
        targets=[D.observable_sector(s;q1=1,q2=-1),D.observable_sector(s;q1=0,q2=2)]
        # Only compact columns are acted on: no raw-dimensional identity/root matrix.
        R=[apply(D.flavour_charge(s,t,F),Umat) for (t,F) in zip(targets,roots)]
        @assert maximum(norm(imag.(r)) for r in R)<1e-10
        stacked=vcat(real.(R[1]),real.(R[2]))
        W=nullspace(stacked;atol)
        B=Umat*W
    end
    timing["reduced_assembly_seconds"]=@elapsed begin
        hd=reduced_component(s,B,s.hden_tasks)
        hp=reduced_component(s,B,s.hpair_base_tasks)+reduced_component(s,B,s.transfer_forward_tasks;reverse=true)
        @assert norm(hd-hd')<2e-8 && norm(hp-hp')<2e-8
    end
    operator=ReducedOperator(1,N,L,C,Matrix(Symmetric(hd)),Matrix(Symmetric(hp)))
    (;operator,source=s,isometry=U,Umat,W,B,stacked,timing)
end

function save_operator(path,op::ReducedOperator)
    mkpath(dirname(abspath(path)))
    serialize(path,op)
end
function load_operator(path)
    op=deserialize(path)
    op isa ReducedOperator && op.schema==1 || error("Unsupported reduced operator cache")
    size(op.density)==size(op.pair) || error("Inconsistent cached components")
    op
end
"""Full small-block ED for H=Hdensity+coupling Hpair; no source basis is required."""
solve_reduced(op::ReducedOperator,coupling::Real)=eigen(Hermitian(op.density+coupling*op.pair))
end
