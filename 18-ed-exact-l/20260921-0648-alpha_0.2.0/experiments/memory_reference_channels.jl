using LinearAlgebra
import SO5DQCP: Tower, ClusterState, rme_t, ninej, triangle, rme_create1, phase, multiplets
function cluster_density(t::Tower,o::ClusterState,i::ClusterState,k::Int,active::Symbol)
    o.na==i.na && o.nb==i.nb || return nothing
    if active==:a
        o.Jb==i.Jb && o.mb==i.mb || return nothing
        R=rme_t(t,i.na,k,o.Ja,i.Ja); R===nothing && return nothing
        nine=ninej(i.Ja,i.Jb,i.Jc,k,0,k,o.Ja,i.Jb,o.Jc); nine==0 && return nothing
        coef=sqrt((i.Jc+1.0)*(o.Jc+1.0)*(k+1.0)*(i.Jb+1.0))*nine
        return coef*kron(R,Matrix{Float64}(I,i.mb,i.mb))
    elseif active==:b
        o.Ja==i.Ja && o.ma==i.ma || return nothing
        R=rme_t(t,i.nb,k,o.Jb,i.Jb); R===nothing && return nothing
        nine=ninej(i.Ja,i.Jb,i.Jc,0,k,k,i.Ja,o.Jb,o.Jc); nine==0 && return nothing
        coef=sqrt((i.Jc+1.0)*(o.Jc+1.0)*(k+1.0)*(i.Ja+1.0))*nine
        return coef*kron(Matrix{Float64}(I,i.ma,i.ma),R)
    end
    error("active leaf must be :a or :b")
end

function cluster_pair_create(t::Tower,o::ClusterState,i::ClusterState,K::Int)
    o.na==i.na+1 && o.nb==i.nb+1 || return nothing
    triangle(i.Jc,K,o.Jc) || return nothing
    Ra=rme_create1(t,i.na,o.Ja,i.Ja); Rb=rme_create1(t,i.nb,o.Jb,i.Jb)
    (Ra===nothing || Rb===nothing) && return nothing
    nine=ninej(i.Ja,i.Jb,i.Jc,t.two_j,t.two_j,K,o.Ja,o.Jb,o.Jc)
    nine==0 && return nothing
    coef=phase(i.na)*sqrt((i.Jc+1.0)*(o.Jc+1.0)*(K+1.0))*nine
    coef*kron(Ra,Rb)
end

function cluster_pair_annih(t::Tower,low::ClusterState,top::ClusterState,K::Int)
    Rp=cluster_pair_create(t,top,low,K); Rp===nothing && return nothing
    phase((K+low.Jc-top.Jc)÷2)*Matrix(Rp')
end

function cluster_pair_scalar(t::Tower,o::ClusterState,i::ClusterState,K::Int)
    o.na==i.na && o.nb==i.nb && o.Jc==i.Jc || return nothing
    key=(t.N,o.na,o.nb,o.Ja,o.Jb,o.Jc,i.Ja,i.Jb,i.Jc,K)
    get!(t.pair_scalar_cache,key) do
        total=zeros(o.ma*o.mb,i.ma*i.mb)
        o.na>=1 && o.nb>=1 || return total
        for (Ja,ma) in sort(collect(multiplets(t,o.na-1));by=first),
            (Jb,mb) in sort(collect(multiplets(t,o.nb-1));by=first)
            for Jc in abs(Ja-Jb):2:Ja+Jb
                triangle(Jc,K,o.Jc) || continue
                low=ClusterState(o.na-1,o.nb-1,Ja,Jb,Jc,ma,mb)
                Ro=cluster_pair_create(t,o,low,K); Ri=cluster_pair_create(t,i,low,K)
                (Ro===nothing || Ri===nothing) && continue
                total .+= (Ro*Ri')./(o.Jc+1.0)
            end
        end
        total
    end
end


