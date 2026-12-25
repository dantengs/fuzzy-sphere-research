module O5CachedRectangular

using FuzzifiED, FuzzifiED.SO3lver
const d9j=FuzzifiED.SO3lver.d9j
export build_cached_rectangular

@inline triangle(a,b,c)=abs(a-b)<=c<=a+b && iseven(a+b+c)
@inline allowed9(k)=triangle(k[1],k[2],k[3]) && triangle(k[4],k[5],k[6]) &&
    triangle(k[7],k[8],k[9]) && triangle(k[1],k[4],k[7]) &&
    triangle(k[2],k[5],k[8]) && triangle(k[3],k[6],k[9])

"""Cached three-segment CompOperator with distinct source and target spaces.

Uses the frozen vendor d9j and preserves its product order and BigFloat values
until assignment to the final Float64 angular matrix. Only exact row/column
triangle selection zeros are short-circuited; later multiplications and the
source-state graded sign are still performed, preserving signed zero.

The bounded cache is local to this call and contains values at the current
BigFloat precision. Its entry limit is not a bound on total operator memory.
Assembly is serial for a local deterministic cache; num_th is accepted for API
compatibility and reported, but segment operators must already be supplied.
"""
function build_cached_rectangular(source::CompSpace{T},target::CompSpace{T},
                                  cpd::CoupleDecomps,sgop;
                                  rank2::Int=0,max_cache_entries::Int=2_000_000,
                                  num_th::Int=1) where T
    source.np==target.np==3 || throw(ArgumentError("three source and target segments required"))
    rank2>=0 || throw(ArgumentError("rank2 is twice a nonnegative angular rank"))
    max_cache_entries>=0 || throw(ArgumentError("cache entry bound must be nonnegative"))
    num_th>=1 || throw(ArgumentError("num_th must be positive"))
    nd=length(cpd)
    size(sgop)==(3,nd) || throw(DimensionMismatch("segment operator array"))
    all(c->size(c.ch)==(2,3) && c.ch[2,3]==rank2,cpd) ||
        throw(ArgumentError("decomposition total rank differs from rank2"))
    nsource=size(source.idsec,2);ntarget=size(target.idsec,2)
    target_lookup=Dict(ntuple(p->target.idsec[p,i],3)=>i for i in 1:ntarget)
    length(target_lookup)==ntarget || error("duplicate target composite sector")
    colptr=ones(Int,nsource+1,nd)
    rowid=[Int[] for _ in 1:nd]
    idel=Matrix{Int}[]
    for d in 1:nd
        columns=NTuple{3,Int}[]
        for jsec in 1:nsource
            source_ids=view(source.idsec,:,jsec)
            ranges=ntuple(p->sgop[p,d].colptr[source_ids[p]]:
                              sgop[p,d].colptr[source_ids[p]+1]-1,3)
            for item in Iterators.product(ranges...)
                target_ids=ntuple(p->sgop[p,d].rowid[item[p]],3)
                isec=get(target_lookup,target_ids,0)
                isec==0 && continue
                push!(rowid[d],isec);push!(columns,item)
            end
            colptr[jsec+1,d]=length(columns)+1
        end
        matrix=Matrix{Int}(undef,3,length(columns))
        for (e,item) in enumerate(columns),p in 1:3
            matrix[p,e]=item[p]
        end
        push!(idel,matrix)
    end
    source_dims=[[FuzzifiED.SO3lver._ChannelDims(source,j,c)
                  for c in eachindex(source.chs[j])] for j in 1:nsource]
    target_dims=[[FuzzifiED.SO3lver._ChannelDims(target,i,c)
                  for c in eachindex(target.chs[i])] for i in 1:ntarget]
    mat9j=[Vector{Matrix{Float64}}(undef,length(rowid[d])) for d in 1:nd]
    costs=[zeros(Int,length(rowid[d])) for d in 1:nd]
    precision_bits=precision(BigFloat)
    cache=Dict{NTuple{9,Int},BigFloat}()
    exact_zero=BigFloat(0)
    hits=misses=selection_zeros=negative_source_sign_blocks=0
    for d in 1:nd
        chh=cpd[d].ch
        operator_parity=ntuple(p->mod(cpd[d].sec[1,p],2),3)
        for jsec in 1:nsource
            source_ids=view(source.idsec,:,jsec)
            # This MUST use source particle numbers, not target particle
            # numbers. Odd A/C factors flip these parities across the map.
            state_parity=ntuple(p->mod(source.sgsp[p].sec[1,source_ids[p]],2),3)
            fermion_sign=mod(state_parity[1]*(operator_parity[2]+operator_parity[3])+
                             state_parity[2]*operator_parity[3],2)
            for e in colptr[jsec,d]:colptr[jsec+1,d]-1
                fermion_sign==1 && (negative_source_sign_blocks+=1)
                isec=rowid[d][e]
                matrix=Matrix{Float64}(undef,length(target.chs[isec]),length(source.chs[jsec]))
                for j in eachindex(source.chs[jsec]),i in eachindex(target.chs[isec])
                    chj=source.chs[jsec][j];chi=target.chs[isec][i]
                    fac=1 # same starting value and multiplication order as vendor
                    for p in 2:3
                        key=(chj[2,p-1],chj[1,p],chj[2,p],
                             chh[2,p-1],chh[1,p],chh[2,p],
                             chi[2,p-1],chi[1,p],chi[2,p])
                        if !allowed9(key)
                            value=exact_zero;selection_zeros+=1
                        else
                            value=get(cache,key,nothing)
                            if value===nothing
                                value=float(d9j(key...));misses+=1
                                value isa BigFloat || error("vendor d9j float representation changed")
                                length(cache)<max_cache_entries && (cache[key]=value)
                            else
                                hits+=1
                            end
                        end
                        fac=fac*value*sqrt((chj[2,p]+1)*(chh[2,p]+1)*
                                           (chi[2,p-1]+1)*(chi[1,p]+1))
                    end
                    matrix[i,j]=fermion_sign==1 ? -fac : fac
                end
                mat9j[d][e]=matrix
                cost=0
                for j in eachindex(source.chs[jsec]),i in eachindex(target.chs[isec])
                    abs(matrix[i,j])<sqrt(eps(Float64)) && continue
                    cost+=FuzzifiED.SO3lver._KronMulCost(target_dims[isec][i],source_dims[jsec][j])
                end
                costs[d][e]=cost
            end
        end
    end
    precision(BigFloat)==precision_bits || error("BigFloat precision changed during assembly")
    work=[(j,d,e) for d in 1:nd for j in 1:nsource for e in colptr[j,d]:colptr[j+1,d]-1]
    sort!(work;by=x->costs[x[2]][x[3]],rev=true)
    operator=CompOperator{T}(source,target,nd,rank2,[c.coeff for c in cpd],
                             sgop,colptr,rowid,idel,mat9j,work)
    diagnostics=Dict("source_dimension"=>source.dim,"target_dimension"=>target.dim,
        "source_sector_count"=>nsource,"target_sector_count"=>ntarget,
        "source_L2"=>source.ltot,"target_L2"=>target.ltot,"operator_rank2"=>rank2,
        "cache_entries"=>length(cache),"cache_hits"=>hits,"cache_misses"=>misses,
        "max_cache_entries"=>max_cache_entries,"cache_retained_in_operator"=>false,
        "cache_BigFloat_precision_bits"=>precision_bits,
        "exact_selection_rule_zeros"=>selection_zeros,
        "negative_source_fermion_sign_blocks"=>negative_source_sign_blocks,
        "assembly_threads"=>1,"requested_num_th"=>num_th,
        "recoupling_algorithm"=>"frozen vendor d9j with same BigFloat product order")
    return operator,diagnostics
end

build_cached_rectangular(space::CompSpace,cpd::CoupleDecomps,sgop;kwargs...)=
    build_cached_rectangular(space,space,cpd,sgop;kwargs...)

end # module
