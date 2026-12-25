module DQCPFockOracle
using LinearAlgebra
import SO5DQCP
const DO=SO5DQCP
# Small-N test-only explicit Fock arithmetic. No legacy module or environment path.
# The isometry function is selected from the existing dqcp_observables test:
# only the coordinate embedding uses the model's one-tower gauge. Hamiltonian
# matrix elements below use direct fermion strings and independent binomial CGs.
function isometry(s;M=s.two_L)
    t=s.transition_sector.tower
    rows=Dict{Int,Vector{Float64}}()
    for c in s.channels
        ns=(c.n1,c.n3,c.n2,c.n4); js=(c.two_J1,c.two_J3,c.two_J2,c.two_J4)
        for m1 in -js[1]:2:js[1],m3 in -js[2]:2:js[2],m2 in -js[3]:2:js[3]
            m4=M-m1-m3-m2; abs(m4)<=js[4] && iseven(js[4]-m4) || continue
            ms=(m1,m3,m2,m4)
            coef=DO.cg(js[1],m1,js[2],m3,c.two_J13,m1+m3)*DO.cg(js[3],m2,js[4],m4,c.two_J24,m2+m4)*DO.cg(c.two_J13,m1+m3,c.two_J24,m2+m4,s.two_L,M)
            abs(coef)>1e-14 || continue
            states=ntuple(a->DO.blocks(t,ns[a])[ms[a]],4)
            us=ntuple(a->DO.leaf_states(t,ns[a],js[a],ms[a]),4)
            for inds in Iterators.product((eachindex(v) for v in states)...)
                st,sgn=DO.leaf_product_global(s.N,(states[a][inds[a]] for a in 1:4)...)
                row=get!(() -> zeros(s.dim),rows,st)
                # channel vector index is m4-fastest, then m2,m3,m1.
                row[c.offset+1:c.offset+DO.channel_size(c)] .+= coef*sgn*kron((us[a][inds[a],:] for a in 1:4)...)
            end
        end
    end
    states=sort(collect(keys(rows)))
    states,reduce(vcat,(permutedims(rows[s]) for s in states))
end

function fock_basis(N,Ne,two_M,q1=0,q2=0)
    N<=4 || throw(ArgumentError("exhaustive test oracle supports N<=4"))
    masks=[sum(1<<(4k+f) for k in 0:N-1) for f in 0:3]
    out=Int[]
    for state in 0:(1<<(4N))-1
        count_ones(state)==Ne || continue
        count_ones(state&masks[1])-count_ones(state&masks[3])==q1 || continue
        count_ones(state&masks[2])-count_ones(state&masks[4])==q2 || continue
        M=sum((2k-N+1)*((state>>(4k+f))&1) for k in 0:N-1 for f in 0:3)
        M==two_M && push!(out,state)
    end
    out
end
function apply_fermions(state,ops)
    sign=1
    for (create,mode) in Iterators.reverse(ops)
        occupied=(state>>mode)&1
        occupied==(create ? 1 : 0) && return (0,0)
        isodd(count_ones(state&((1<<mode)-1))) && (sign=-sign)
        state ⊻= 1<<mode
    end
    state,sign
end
# Literal maximal-J quartic definition selected from e55410c
# FourTowerDQCP.literal_fuzzified_terms, independently checked against FuzzifiED.
# No Wigner recoupling, cluster block, or reduced operator is used here.
function hamiltonian_components(N,basis)
    index=Dict(s=>i for (i,s) in enumerate(basis))
    den=zeros(length(basis),length(basis)); pair=similar(den); fill!(pair,0)
    maxcg(k1,k2)=sqrt(binomial(N-1,k1)*binomial(N-1,k2)/binomial(2N-2,k1+k2))
    function add!(A,v,o1,o2,o3,o4)
        ops=((true,o1),(true,o2),(false,o3),(false,o4))
        for (col,state) in enumerate(basis)
            out,sign=apply_fermions(state,ops); sign==0 && continue
            row=get(index,out,0); row==0 || (A[row,col]+=v*sign)
        end
    end
    for k1 in 0:N-1,k2 in 0:N-1,k3 in 0:N-1
        k4=k1+k2-k3; 0<=k4<N || continue
        v=maxcg(k1,k2)*maxcg(k4,k3)
        for f1 in 0:3,f2 in 0:3
            add!(den,v,4k1+f1,4k2+f2,4k3+f2,4k4+f1)
        end
        for (f1,f2) in ((2,0),(3,1)),(f3,f4) in ((0,2),(1,3))
            add!(pair,v,4k1+f1,4k2+f2,4k3+f3,4k4+f4)
        end
    end
    den,pair
end
function density(bs,bt,N,two_rank,two_q,weights)
    index=Dict(v=>i for (i,v) in enumerate(bt)); A=zeros(length(bt),length(bs))
    j=N-1
    for k1 in 0:N-1,k2 in 0:N-1
        m1=2k1-j; m2=2k2-j; m1-m2==two_q || continue
        coef=DO.cg(j,m1,j,-m2,two_rank,two_q)*(-1)^((j+m2)÷2)
        for f in 0:3,(col,state) in enumerate(bs)
            out,sign=apply_fermions(state,((true,4k1+f),(false,4k2+f)))
            sign==0 && continue
            row=get(index,out,0); row==0 || (A[row,col]+=weights[f+1]*coef*sign)
        end
    end
    A
end
# Independent orbital L+ in the occupation basis, used to certify highest weights.
function raising(N,source_basis,target_basis)
    index=Dict(v=>i for (i,v) in enumerate(target_basis))
    A=zeros(length(target_basis),length(source_basis))
    for k in 0:N-2,f in 0:3,(col,state) in enumerate(source_basis)
        out,sign=apply_fermions(state,((true,4(k+1)+f),(false,4k+f)))
        sign==0 && continue
        row=get(index,out,0)
        row==0 || (A[row,col]+=sqrt((N-1-k)*(k+1))*sign)
    end
    A
end
end
