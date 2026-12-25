module O5CachedComposite
using FuzzifiED, FuzzifiED.SO3lver
const d9j=FuzzifiED.SO3lver.d9j
export build_cached_operator
@inline triangle(a,b,c)=abs(a-b)<=c<=a+b && iseven(a+b+c)
@inline allowed9(k)=triangle(k[1],k[2],k[3]) && triangle(k[4],k[5],k[6]) &&
    triangle(k[7],k[8],k[9]) && triangle(k[1],k[4],k[7]) &&
    triangle(k[2],k[5],k[8]) && triangle(k[3],k[6],k[9])

"""Same CompOperator representation and exact d9j implementation as v0.0.2.

Cache repeated BigFloat d9j values, retaining the vendor's multiplication
order. Connectivity uses a single allocation per decomposition channel rather
than growing a matrix with hcat. No angular cutoffs or matrix entries changed.
The bounded cache is local to assembly and is not retained by the operator.
"""
function build_cached_operator(space::CompSpace{T},cpd::CoupleDecomps,sgop;
                               max_cache_entries::Int=500_000) where T
    np=space.np;np==3 || error("three segments required")
    nd=length(cpd);nsec=size(space.idsec,2)
    lookup=Dict(ntuple(p->space.idsec[p,i],3)=>i for i in 1:nsec)
    colptr=ones(Int,nsec+1,nd)
    rowid=[Int[] for _ in 1:nd]
    idel=Matrix{Int}[]
    for d in 1:nd
        columns=NTuple{3,Int}[]
        for jsec in 1:nsec
            ids=space.idsec[:,jsec]
            ranges=ntuple(p->sgop[p,d].colptr[ids[p]]:sgop[p,d].colptr[ids[p]+1]-1,3)
            for item in Iterators.product(ranges...)
                key=ntuple(p->sgop[p,d].rowid[item[p]],3)
                isec=get(lookup,key,0);isec==0 && continue
                push!(rowid[d],isec);push!(columns,item)
            end
            colptr[jsec+1,d]=length(columns)+1
        end
        matrix=Matrix{Int}(undef,3,length(columns))
        for (e,item) in enumerate(columns),p in 1:3;matrix[p,e]=item[p];end
        push!(idel,matrix)
    end
    dims=[[FuzzifiED.SO3lver._ChannelDims(space,i,c) for c in eachindex(space.chs[i])] for i in 1:nsec]
    mat9j=[Vector{Matrix{Float64}}(undef,length(rowid[d])) for d in 1:nd]
    costs=[zeros(Int,length(rowid[d])) for d in 1:nd]
    # float(SqrtRational{BigInt}) returns BigFloat. Keep it until the complete
    # angular product is assigned to Float64, exactly as in the frozen builder.
    cache=Dict{NTuple{9,Int},BigFloat}();hits=0;misses=0;selection_zeros=0
    exact_zero=BigFloat(0)
    for d in 1:nd
        chh=cpd[d].ch
        pfh=ntuple(p->mod(cpd[d].sec[1,p],2),3)
        for jsec in 1:nsec
            sec=space.idsec[:,jsec]
            pfj=ntuple(p->mod(space.sgsp[p].sec[1,sec[p]],2),3)
            fermion_sign=mod(pfj[1]*(pfh[2]+pfh[3])+pfj[2]*pfh[3],2)
            for e in colptr[jsec,d]:colptr[jsec+1,d]-1
                isec=rowid[d][e]
                matrix=Matrix{Float64}(undef,length(space.chs[isec]),length(space.chs[jsec]))
                for j in eachindex(space.chs[jsec]),i in eachindex(space.chs[isec])
                    chj=space.chs[jsec][j];chi=space.chs[isec][i];fac=1.0
                    for p in 2:3
                        key=(chj[2,p-1],chj[1,p],chj[2,p],chh[2,p-1],chh[1,p],chh[2,p],chi[2,p-1],chi[1,p],chi[2,p])
                        if !allowed9(key)
                            # Exact row/column triangle zeros, preserving BigFloat
                            # arithmetic and signed zero in the remaining product.
                            value=exact_zero;selection_zeros+=1
                        else
                            value=get(cache,key,nothing)
                            if value===nothing
                                value=float(d9j(key...));misses+=1
                                length(cache)<max_cache_entries && (cache[key]=value)
                            else
                                hits+=1
                            end
                        end
                        fac=fac*value*sqrt((chj[2,p]+1)*(chh[2,p]+1)*(chi[2,p-1]+1)*(chi[1,p]+1))
                    end
                    matrix[i,j]=fermion_sign==1 ? -fac : fac
                end
                mat9j[d][e]=matrix
                cost=0
                for j in eachindex(space.chs[jsec]),i in eachindex(space.chs[isec])
                    abs(matrix[i,j])<sqrt(eps(Float64)) && continue
                    cost+=FuzzifiED.SO3lver._KronMulCost(dims[isec][i],dims[jsec][j])
                end
                costs[d][e]=cost
            end
        end
    end
    work=[(j,d,e) for d in 1:nd for j in 1:nsec for e in colptr[j,d]:colptr[j+1,d]-1]
    sort!(work;by=x->costs[x[2]][x[3]],rev=true)
    op=CompOperator{T}(space,space,nd,0,[c.coeff for c in cpd],sgop,colptr,rowid,idel,mat9j,work)
    diagnostics=Dict("cache_entries"=>length(cache),"cache_hits"=>hits,"cache_misses"=>misses,
        "exact_selection_rule_zeros"=>selection_zeros,
        "max_cache_entries"=>max_cache_entries,"cache_retained_in_operator"=>false,
        "recoupling_algorithm"=>"same exact CGcoefficient.d9j as frozen source")
    return op,diagnostics
end
end
