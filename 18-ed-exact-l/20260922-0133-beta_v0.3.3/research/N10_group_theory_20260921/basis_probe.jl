module N10BasisProbe
using LinearAlgebra,Serialization,TOML
include(joinpath(@__DIR__,"../so5_local_exactl_20260921/basis.jl"))
const Local=LocalExactL
const D=Local.D
export run_structure_probe,run_coefficient_probe,group_layouts,root_edges

"""Integer single-flavour SU2 characters; no Hamiltonian or four-flavour vectors."""
function single_multiplicities(N)
    2<=N<=15 || error("character enumeration restricted to N<=15")
    w=[Dict{Int,Int}() for _=0:N]
    for mask=0:(1<<N)-1
        n=count_ones(mask);M=sum((2m-N+1 for m=0:N-1 if mask>>m&1==1);init=0)
        w[n+1][M]=get(w[n+1],M,0)+1
    end
    [Dict(J=>get(a,J,0)-get(a,J+2,0) for J=0:N*N if get(a,J,0)>get(a,J+2,0)) for a in w]
end
function layout_dimension(ms,a,b,J)
    N=length(ms)-1
    0<=a<=N && 0<=b<=N || return 0
    sum((da*db for (Ja,da) in ms[a+1] for (Jb,db) in ms[b+1] if D.triangle(Ja,Jb,J));init=0)
end
kernel_dimension(ms,a,b,J,power=1)=layout_dimension(ms,a,b,J)-layout_dimension(ms,a+power,b-power,J)

"""Source and target local highest-weight/multiplet bounds for a complete SO5 constraint.
singlet: q00 local spins(0,0), root E14+E23 -> q11 local spins(1/2,1/2).
vector: q11 local spins(1/2,1/2), root E12-E43 -> q20 spins(1,0 or 1).
The vector second target cluster uses ker(E24^2), NOT only its spin-zero part.
"""
function group_layouts(N,L,representation;target=false,ms=single_multiplicities(N))
    representation in (:singlet,:vector) || error("only requested full SO5 representations are supported")
    q1,q2,p1,p2=representation==:singlet ? (target ? (1,1,1,1) : (0,0,1,1)) :
                                                     (target ? (2,0,1,2) : (1,1,1,1))
    groups=NamedTuple[];offset=0
    for n=0:N-q1,k=0:N-q2
        2n+q1+2k+q2==2N || continue
        for J=0:N*N,K=0:N*N
            D.triangle(J,K,2L) || continue
            r13=kernel_dimension(ms,n+q1,n,J,p1);r24=kernel_dimension(ms,k+q2,k,K,p2)
            r13>0 && r24>0 || continue
            key=(n+q1,n,k+q2,k,J,K)
            push!(groups,(key=key,k13=(key[1],key[2],J),k24=(key[3],key[4],K),
                power13=p1,power24=p2,dim13=r13,dim24=r24,dimension=r13*r24,offset=offset))
            offset+=r13*r24
        end
    end
    groups
end

function root_edges(N,L,representation,source,target)
    flavors=representation==:singlet ? ((1,4,1.0),(2,3,1.0)) : ((1,2,1.0),(4,3,-1.0))
    positions=(1,3,2,4);byocc=Dict{NTuple{4,Int},Vector{Int}}()
    for (i,g) in enumerate(target);push!(get!(()->Int[],byocc,g.key[1:4]),i);end
    edges=NamedTuple[]
    for (ii,input) in enumerate(source),(f,g,root_sign) in flavors
        pf=findfirst(==(f),positions);pg=findfirst(==(g),positions)
        ni=input.key[1:4];no=ntuple(a->ni[a]+(a==pf)-(a==pg),4)
        kinds=ntuple(a->a==pf ? :create : a==pg ? :annih : :identity,4)
        swap=pf>pg ? D.phase(N-1) : 1.0
        jw=D.phase(sum(ni[a] for a=1:pg-1;init=0)+sum(ni[a] for a=1:pf-1;init=0)-(pg<pf))
        for oi in get(byocc,no,Int[])
            output=target[oi]
            D.triangle(input.key[5],N-1,output.key[5]) && D.triangle(input.key[6],N-1,output.key[6]) || continue
            angular=D.ninej(input.key[5],input.key[6],2L,N-1,N-1,0,output.key[5],output.key[6],2L)
            abs(angular)>1e-16 || continue # same angular cutoff as the existing scalar bilinear implementation
            coefficient=root_sign*swap*jw*D.phase(N-1)*sqrt(N*(2L+1))*angular
            push!(edges,(source=ii,target=oi,kinds=kinds,coefficient=coefficient))
        end
    end
    edges
end

function component_report(source,target,edges)
    ns=length(source);nt=length(target);parent=collect(1:ns+nt)
    function root(i)
        while parent[i]!=i;parent[i]=parent[parent[i]];i=parent[i];end
        i
    end
    for e in edges;parent[root(e.source)]=root(ns+e.target);end
    comps=Dict{Int,Dict{String,Int}}()
    for i=1:ns+nt
        c=get!(()->Dict("source_groups"=>0,"target_groups"=>0,"source_dimension"=>0,"target_dimension"=>0),comps,root(i))
        if i<=ns;c["source_groups"]+=1;c["source_dimension"]+=source[i].dimension
        else;c["target_groups"]+=1;c["target_dimension"]+=target[i-ns].dimension;end
    end
    result=sort!(collect(values(comps));by=c->-c["source_dimension"])
    Dict("components"=>result,"count"=>length(result),
        "largest_source_component_dimension"=>maximum(c["source_dimension"] for c in result),
        "largest_target_component_dimension"=>maximum(c["target_dimension"] for c in result),
        "dense_source_square_entries_upper_bound"=>string(sum(big(c["source_dimension"])^2 for c in result)))
end

function probe_case(N,L,representation)
    ms=single_multiplicities(N);source=group_layouts(N,L,representation;ms)
    target=group_layouts(N,L,representation;target=true,ms);edges=root_edges(N,L,representation,source,target)
    blockentries=sum(big(source[e.source].dimension)*target[e.target].dimension for e in edges)
    Dict{String,Any}("N"=>N,"L"=>L,"representation"=>string(representation),
        "root"=>representation==:singlet ? "E14+E23, charge (1,1)" : "E12-E43, charge (1,-1)",
        "source_q"=>representation==:singlet ? [0,0] : [1,1],"target_q"=>representation==:singlet ? [1,1] : [2,0],
        "source_dimension_before_C_X"=>sum(g.dimension for g in source),
        "target_dimension_before_C_X"=>sum(g.dimension for g in target),
        "source_groups"=>length(source),"target_groups"=>length(target),"angular_allowed_group_blocks"=>length(edges),
        "largest_source_group_dimension"=>maximum(g.dimension for g in source),
        "largest_target_group_dimension"=>maximum(g.dimension for g in target),
        "dense_blocks_entries_upper_bound_before_C_X"=>string(blockentries),
        "graph"=>component_report(source,target,edges),
        "status"=>"STRUCTURE_ONLY_NO_FULL_SO5_KERNEL_CONSTRUCTED",
        "nonzero_scope"=>"Edges satisfy occupation and evaluated angular recoupling rules; local reduced tensor entries can cause further zeros. Entry count is an upper bound, not measured sparse nnz.",
        "C_X_scope"=>"C and X labels are requested but no global finite-orbit dense projection is constructed. Structured local particle-hole and swap projection remains required.")
end

function run_structure_probe(out;N=10)
    mkpath(out);records=Dict{String,Any}[]
    for (L,rep,C,X) in ((0,:singlet,1,1),(1,:singlet,-1,1),(2,:singlet,1,1),(0,:vector,-1,-1))
        r=probe_case(N,L,rep);r["requested_C"]=C;r["requested_X"]=X;push!(records,r)
        println("STRUCTURE N=$N L=$L $rep source=",r["source_dimension_before_C_X"]," target=",r["target_dimension_before_C_X"]," edges=",r["angular_allowed_group_blocks"]);flush(stdout)
    end
    open(joinpath(out,"structure_probe.toml"),"w") do io;TOML.print(io,Dict("cases"=>records));end
    records
end

"""Measure actual local reduced factors, without ever allocating their global
Kronecker root matrix. Caller supplies one shared Tower and saved local Q.
Q keys (na,nb,twoJ); vector target spin<=1 uses Q_upto1 keys separately.
"""
function run_coefficient_probe(out,tower,Q;N=tower.N,L=2,representation=:singlet,Q_upto1=Dict(),zero_atol=1e-13)
    source=group_layouts(N,L,representation);target=group_layouts(N,L,representation;target=true)
    edges=root_edges(N,L,representation,source,target)
    layouts=Dict{NTuple{3,Int},Any}();cache=Dict{Any,Matrix{Float64}}()
    layout(k)=get!(()->Local.local_layout(tower,k...),layouts,k)
    function factor(ko,ki,po,ka,kb)
        get!(cache,(ko,ki,po,ka,kb)) do
            input=layout(ki);output=layout(ko);A=zeros(output.dim,input.dim)
            for i in input.states,o in output.states
                R=D._cluster_bilinear(tower,o,i,ka,kb,N-1);R===nothing && continue
                ri=output.offsets[D.cluster_key(o)]+1;ci=input.offsets[D.cluster_key(i)]+1
                @views A[ri:ri+size(R,1)-1,ci:ci+size(R,2)-1].+=R
            end
            qo=po==2 ? Q_upto1[ko] : Q[ko]
            qo'*A*Q[ki]
        end
    end
    active=NamedTuple[];exactnnz=big(0);thresholdnnz=big(0);trim_bound=0.0;began=time()
    for (i,e) in enumerate(edges)
        s=source[e.source];t=target[e.target]
        A=factor(t.k13,s.k13,t.power13,e.kinds[1],e.kinds[2]);B=factor(t.k24,s.k24,t.power24,e.kinds[3],e.kinds[4])
        nA=count(x->abs(x)>zero_atol,A);nB=count(x->abs(x)>zero_atol,B)
        exactnnz+=big(count(!iszero,A))*count(!iszero,B);thresholdnnz+=big(nA)*nB
        da=sqrt(sum(abs2,x for x in A if abs(x)<=zero_atol));db=sqrt(sum(abs2,x for x in B if abs(x)<=zero_atol))
        # Triangle inequality remains safe even if future roots have several
        # terms contributing to the same output/input group block.
        trim_bound+=abs(e.coefficient)*(da*norm(B)+norm(A)*db)
        nA*nB>0 && push!(active,e)
        i%1000==0 && (println("LOCAL_FACTOR_BLOCKS $i/$(length(edges)) unique=",length(cache));flush(stdout))
    end
    r=probe_case(N,L,representation)
    merge!(r,Dict("actual_local_factor_count"=>length(cache),"factor_payload_bytes"=>sum(sizeof(A) for A in values(cache)),
        "local_factor_seconds"=>time()-began,"raw_floating_nonzero_Kronecker_term_entries"=>string(exactnnz),
        "thresholded_Kronecker_term_entries_before_C_X"=>string(thresholdnnz),"zero_threshold"=>zero_atol,
        "entry_count_scope"=>"Sum of expanded entries in individual Kronecker terms; not the nnz of a merged sparse matrix. No global sparse matrix was allocated.",
        "duplicate_group_block_term_count"=>length(edges)-length(Set((e.source,e.target) for e in edges)),
        "dropped_entry_Frobenius_triangle_bound"=>trim_bound,"active_group_blocks"=>length(active),
        "measured_factor_graph"=>component_report(source,target,active),
        "status"=>"LOCAL_FACTORS_MEASURED_GLOBAL_SO5_KERNEL_NOT_CONSTRUCTED"))
    mkpath(out)
    # Preserve the untrimmed local matrices and all angular/fermion coefficients.
    # Factor lookup key: (out_cluster_key,in_cluster_key,out_power,kind_a,kind_b).
    # Tower and Q live in their separately saved shared payload; no duplicate here.
    payload_path=joinpath(out,"root_factors_$(representation)_L$(L).jls")
    serialize(payload_path,(N=N,L=L,representation=representation,cache=cache,
        edges=edges,source=source,target=target,
        metadata=(schema_version=1,coordinate_order="vec: cluster24 fastest",
            factors_untrimmed=true,C_X_applied=false,
            target_X_allowed=representation==:singlet,
            full_SO5_kernel_constructed=false)))
    r["factor_payload_file"]=basename(payload_path)
    r["serialized_factor_payload_bytes"]=filesize(payload_path)
    open(joinpath(out,"factor_probe_$(representation)_L$(L).toml"),"w") do io;TOML.print(io,r);end
    r
end

if abspath(PROGRAM_FILE)==(@__FILE__)
    length(ARGS)==1 || error("Usage: basis_probe.jl OUTPUT_DIRECTORY (integer/angular structure only)")
    run_structure_probe(ARGS[1])
end
end
