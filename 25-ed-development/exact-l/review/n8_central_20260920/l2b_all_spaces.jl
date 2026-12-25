include(joinpath(ARGS[1], "scripts", "load.jl"))
using LinearAlgebra, TOML
BLAS.set_num_threads(1)
using SO5DQCP
include(joinpath(ARGS[1], "experiments", "n8_l2_witness.jl"))
const N8W=N8L2Witness
function raw_weight_counts(N,q1,q2)
    leaves=[Dict{Int,Int}() for _ in 0:N]
    for mask in 0:((1<<N)-1)
        n=count_ones(mask)
        m=sum([2k-N+1 for k in 0:N-1 if (mask & (1<<k)) != 0]; init=0)
        leaves[n+1][m]=get(leaves[n+1],m,0)+1
    end
    result=Dict{Int,Int}()
    for n1 in 0:N, n2 in 0:N
        n3=n1-q1; n4=n2-q2
        0<=n3<=N && 0<=n4<=N && n1+n2+n3+n4==2N || continue
        acc=Dict(0=>1)
        for n in (n1,n3,n2,n4)
            next=Dict{Int,Int}()
            for (m,a) in acc, (m2,b) in leaves[n+1]
                next[m+m2]=get(next,m+m2,0)+a*b
            end
            acc=next
        end
        for (m,count) in acc; result[m]=get(result,m,0)+count; end
    end
    result
end
const WEIGHTS=Dict((q,q)=>raw_weight_counts(8,q,q) for q in 0:1)
@assert WEIGHTS[(0,0)][0]==2594212
@assert WEIGHTS[(1,1)][0]==2080544
for (q1,q2,ell) in [(q,q,L) for q in 0:1 for L in 0:32]
    println((stage="N8_factorized_space_start",q1,q2,ell)); flush(stdout)
        tower=SO5DQCP.Tower(8)
    channels,dimension=SO5DQCP.four_channels(tower,2ell,q1,q2)
    weights=WEIGHTS[(q1,q2)]
    independent_dimension=get(weights,2ell,0)-get(weights,2ell+2,0)
    dimension==independent_dimension || error("independent raw weight multiplicity disagrees with exact-L dimension")
    if dimension==0
        println((stage="N8_empty_space_verified",q1,q2,ell,independent_dimension)); flush(stdout)
        continue
    end
    elapsed = @elapsed result = N8W.measure_factorized_l2_space(8; two_L=2ell,q1,q2,tower)
    record=Dict{String,Any}("N"=>8,"q1"=>q1,"q2"=>q2,"ell"=>ell,"wall_seconds"=>elapsed,"independent_raw_weight_dimension"=>independent_dimension)
    for key in propertynames(result)
        value=getproperty(result,key)
        if value isa Union{Number,AbstractString,Bool}
            record[string(key)]=value
        elseif value isa Symbol
            record[string(key)]=string(value)
        end
    end
    record["source_sha256"]=Dict(string(k)=>v for (k,v) in pairs(result.source_sha256))
    path=joinpath(ARGS[2],"space_q$(q1)$(q2)_L$(ell).toml")
    open(path,"w") do io; TOML.print(io,record); end
    println((stage="N8_factorized_space_result",q1,q2,ell,status=result.status,
        l2_estimate=result.normalized_residual_bound_estimate,
        gram_estimate=result.isometry_gram_defect_estimate,elapsed)); flush(stdout)
    result.status == :estimate_within_tolerance || error("N8 space estimate exceeds tolerance")
    GC.gc()
end
