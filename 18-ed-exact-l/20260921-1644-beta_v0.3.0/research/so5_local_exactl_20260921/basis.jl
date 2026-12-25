module LocalExactL
using LinearAlgebra
const ROOT=normpath(joinpath(@__DIR__,"../.."))
pushfirst!(LOAD_PATH,joinpath(ROOT,"models"));pushfirst!(LOAD_PATH,joinpath(ROOT,"packages"))
using FuzzySphereCore,SO5DQCP
const D=SO5DQCP
export LocalGroup,LocalBasis,build_local_basis,lift!,restrict!

struct LocalGroup
    original_index::Int
    key::NTuple{6,Int}
    cluster13_key::NTuple{3,Int}
    cluster24_key::NTuple{3,Int}
    dim13::Int
    dim24::Int
    range::UnitRange{Int}
end
struct LocalBasis
    source::D.BlockLazySector
    Q::Dict{NTuple{3,Int},Matrix{Float64}}
    groups::Vector{LocalGroup}
    original_to_local::Vector{Int}
    dim::Int
    hden_tasks::Vector{D.BlockTask}
    hpair_base_tasks::Vector{D.BlockTask}
    transfer_forward_tasks::Vector{D.BlockTask}
    isometry::Union{Nothing,D.OrbitIsometry}
    report::Dict{String,Any}
end

function local_layout(t,na,nb,J)
    states=D.ClusterState[];offsets=Dict{Any,Int}();offset=0
    if 0<=na<=t.N && 0<=nb<=t.N
        for (Ja,ma) in sort!(collect(D.multiplets(t,na));by=first),
            (Jb,mb) in sort!(collect(D.multiplets(t,nb));by=first)
            D.triangle(Ja,Jb,J) || continue
            s=D.ClusterState(na,nb,Ja,Jb,J,ma,mb)
            offsets[D.cluster_key(s)]=offset;push!(states,s);offset+=ma*mb
        end
    end
    D.ClusterLayout((na,nb,J),states,offsets,offset)
end

"""Physical E_ab at orbital rank zero, restricted to a two-flavour cluster.
The source has na=nb, so ker(E_ab) is precisely internal SU(2) spin zero.
No full four-flavour raising matrix or Casimir matrix is assembled.
"""
function local_root(t,input,output)
    A=zeros(output.dim,input.dim);na,nb,J=input.key
    scale=D.phase(t.N-1+na)*sqrt(t.N)/sqrt(J+1.0)
    for i in input.states,o in output.states
        R=D._cluster_bilinear(t,o,i,:create,:annih,0);R===nothing && continue
        ri=output.offsets[D.cluster_key(o)]+1;ci=input.offsets[D.cluster_key(i)]+1
        @views A[ri:ri+size(R,1)-1,ci:ci+size(R,2)-1] .+= scale.*R
    end
    A
end

function local_kernels(source;atol=1e-10)
    t=source.transition_sector.tower;layouts=D.build_cluster_layouts(source.channels)
    Q=Dict{NTuple{3,Int},Matrix{Float64}}();records=Dict{String,Any}[]
    for key in sort!(collect(keys(layouts)))
        na,nb,J=key;na==nb || error("local spin-zero reduction requires q00")
        input=layouts[key];output=local_layout(t,na+1,nb-1,J);started=time()
        A=local_root(t,input,output)
        if output.dim==0
            q=Matrix{Float64}(I,input.dim,input.dim);singular=Float64[];rank=0
        else
            F=svd(A;full=true);singular=F.S
            rank=count(>(atol),singular);q=F.V[:,rank+1:end]
            # Weight m=0 -> m=1 is onto: a complete cluster layout contains
            # one copy at m=1 for each spin>=1 multiplet and no spin-zero copy.
            rank==output.dim || error("local raising not onto for $key: rank=$rank rows=$(output.dim)")
            any(v->atol/10<v<atol*10,singular) && error("ambiguous local singular value for $key")
        end
        residual=norm(A*q);orth=norm(q'*q-I)
        residual<2e-8 && orth<2e-8 || error("local kernel validation failed for $key")
        size(q,2)==input.dim-output.dim || error("local character dimension mismatch")
        Q[key]=q
        push!(records,Dict("key"=>collect(key),"raising_rows"=>output.dim,"raising_columns"=>input.dim,
            "rank"=>rank,"kernel_dimension"=>size(q,2),"singular_values"=>singular,
            "kernel_residual_frobenius"=>residual,"orthogonality_frobenius"=>orth,
            "raising_payload_bytes"=>sizeof(A),"Q_payload_bytes"=>sizeof(q),"seconds"=>time()-started,
            "SVD_performed"=>output.dim>0))
    end
    Q,records
end

function channel_embedding(source,Q,original_group,placement)
    ci,r,c=placement;ch=source.channels[ci];g=source.groups[original_group]
    q13=view(Q[g.cluster13_key],c+1:c+D.m13(ch),:)
    q24=view(Q[g.cluster24_key],r+1:r+D.m24(ch),:)
    kron(q13,q24)
end

function reduced_generator(source,Q,groups,mapping,synthetic,g,name)
    native=D.generator_action(source.transition_sector,g,name)
    channel_group=zeros(Int,length(source.channels));placement_lookup=Dict{Int,NTuple{3,Int}}()
    for (gi,og) in enumerate(source.groups),p in og.placements
        channel_group[p[1]]=gi;placement_lookup[p[1]]=p
    end
    actions=D.ChannelAction[];maxclosure=0.0;maxorth=0.0
    for lg in groups
        placements=source.groups[lg.original_index].placements
        target_original=channel_group[native.actions[first(placements)[1]].out_channel]
        target=mapping[target_original];target>0 || error("symmetry maps retained group to discarded group")
        og=groups[target];B=zeros(length(og.range),length(lg.range))
        for placement in placements
            ci=placement[1];a=native.actions[ci]
            channel_group[a.out_channel]==target_original || error("symmetry does not map this coupled group to one group")
            Bi=channel_embedding(source,Q,lg.original_index,placement)
            Bo=channel_embedding(source,Q,target_original,placement_lookup[a.out_channel])
            B .+= Bo'*(a.coefficient.*(a.block*Bi))
        end
        closure2=0.0
        for placement in placements
            a=native.actions[placement[1]]
            Bi=channel_embedding(source,Q,lg.original_index,placement)
            Bo=channel_embedding(source,Q,target_original,placement_lookup[a.out_channel])
            closure2+=sum(abs2,a.coefficient.*(a.block*Bi)-Bo*B)
        end
        maxclosure=max(maxclosure,sqrt(closure2));maxorth=max(maxorth,norm(B'*B-I))
        push!(actions,D.ChannelAction(target,1.0,B))
    end
    maxclosure<2e-8 && maxorth<2e-8 || error("$name does not preserve local kernel: closure=$maxclosure orth=$maxorth")
    for (i,a) in enumerate(actions)
        b=actions[a.out_channel]
        b.out_channel==i || error("$name is not a group involution")
        norm(b.block*a.block-I)<2e-8 || error("$name squared differs from identity")
    end
    gen=D.CompactGenerator(name,sum(length(g.range) for g in groups),actions,synthetic)
    gen,Dict("closure_max_group_frobenius"=>maxclosure,"isometry_max_group_frobenius"=>maxorth,
        "max_generator_group_rows"=>maximum(size(a.block,1) for a in actions),
        "generator_blocks"=>length(actions))
end

function finite_isometry(source,Q,groups,mapping;C=1,X=1)
    synthetic=D.FourChannel[]
    for g in groups
        # These are layout carriers only, never passed to angular routines:
        # channel_size=m1*m3*m2*m4=r13*r24, offset matches vec(group matrix).
        a,b,c,d,J13,J24=g.key
        push!(synthetic,D.FourChannel(a,b,c,d,0,0,0,0,J13,J24,g.dim13,1,g.dim24,1,first(g.range)-1))
    end
    transforms=D.dqcp_generators(source.N);gens=D.CompactGenerator[];checks=Dict{String,Any}()
    for (name,character) in ((:C,C),(:X,X))
        character===nothing && continue
        character in (-1,1) || error("finite characters must be ±1 or nothing")
        gen,report=reduced_generator(source,Q,groups,mapping,synthetic,getproperty(transforms,name),name)
        checks[string(name)]=report
        push!(gens,D.CompactGenerator(name,gen.dim,
            [D.ChannelAction(a.out_channel,character*a.coefficient,a.block) for a in gen.actions],synthetic))
    end
    if length(gens)==2
        for i in eachindex(groups)
            a=gens[1].actions[i];b=gens[2].actions[i]
            ab=gens[1].actions[b.out_channel];ba=gens[2].actions[a.out_channel]
            ab.out_channel==ba.out_channel || error("C and X route to different groups")
            norm(ab.block*b.block-ba.block*a.block)<2e-8 || error("C and X do not commute on local kernel")
        end
    end
    isempty(gens) && return nothing,checks
    U=D.orbit_isometry(Tuple(gens))
    checks["orbits"]=length(U.orbits)
    checks["max_orbit_rows"]=maximum(size(o.q,1) for o in U.orbits)
    checks["max_orbit_columns"]=maximum(size(o.q,2) for o in U.orbits)
    checks["orbit_Q_payload_bytes"]=sum(sizeof(o.q) for o in U.orbits)
    U,checks
end

function build_local_basis(source;C=1,X=1,atol=1e-10)
    source.q1==source.q2==0 || error("local SO4 spin-zero basis requires q00")
    started=time();phases=Dict{String,Float64}()
    phases["local_root_kernels"]=@elapsed Q,records=local_kernels(source;atol)
    groups=LocalGroup[];mapping=zeros(Int,length(source.groups));offset=0
    for (i,g) in enumerate(source.groups)
        r13=size(Q[g.cluster13_key],2);r24=size(Q[g.cluster24_key],2)
        r13*r24==0 && continue
        push!(groups,LocalGroup(i,g.key,g.cluster13_key,g.cluster24_key,r13,r24,offset+1:offset+r13*r24))
        mapping[i]=length(groups);offset+=r13*r24
    end
    isempty(groups) && error("empty local SO4 singlet space")
    cache=Dict{Tuple{NTuple{3,Int},NTuple{3,Int},UInt},Matrix{Float64}}()
    function factor(R,ko,ki)
        get!(cache,(ko,ki,objectid(R))) do
            Q[ko]'*R*Q[ki]
        end
    end
    function transform(tasks)
        out=D.BlockTask[]
        for task in tasks
            oi=mapping[task.out_group];ii=mapping[task.in_group]
            oi*ii==0 && continue
            o=groups[oi];i=groups[ii]
            r13=factor(task.R13,o.cluster13_key,i.cluster13_key)
            r24=factor(task.R24,o.cluster24_key,i.cluster24_key)
            # Do not threshold away small transformed factors: cancellation
            # across flavour terms is part of the full scalar H.
            push!(out,D.BlockTask(oi,ii,task.coefficient,r13,r24))
        end
        out
    end
    phases["factor_reduction"]=@elapsed begin
        hd=transform(source.hden_tasks);hp=transform(source.hpair_base_tasks);tr=transform(source.transfer_forward_tasks)
    end
    phases["finite_C_X_projection"]=@elapsed U,finitechecks=finite_isometry(source,Q,groups,mapping;C,X)
    report=Dict{String,Any}("N"=>source.N,"two_L"=>source.two_L,"q1"=>0,"q2"=>0,
        "scope"=>"Exact-L with local SU2(13) and SU2(24) spin-zero kernels, a partial SO5 (SO4-singlet) block; not a pure SO5 singlet space",
        "C"=>C===nothing ? "omitted" : C,"X"=>X===nothing ? "omitted" : X,
        "source_dimension"=>source.dim,"local_dimension"=>offset,
        "compact_dimension"=>U===nothing ? offset : size(U,2),"local_kernel_records"=>records,
        "SVD_count"=>count(r->r["SVD_performed"],records),"max_local_root_rows"=>maximum(r["raising_rows"] for r in records),
        "max_local_root_columns"=>maximum(r["raising_columns"] for r in records),
        "Q_payload_bytes"=>sum(sizeof(q) for q in values(Q)),"retained_groups"=>length(groups),
        "original_groups"=>length(source.groups),"unique_reduced_factors"=>length(cache),
        "reduced_factor_payload_bytes"=>sum(sizeof(r) for r in values(cache)),"finite_checks"=>finitechecks,
        "hden_tasks"=>length(hd),"hpair_base_tasks"=>length(hp),"transfer_forward_tasks"=>length(tr),
        "phases"=>phases,"build_seconds"=>time()-started,"dense_full_C2_allocated"=>false,
        "dense_global_basis_allocated"=>false)
    LocalBasis(source,Q,groups,mapping,offset,hd,hp,tr,U,report)
end

"""Independent original-space witness only; action hot loop does not use this."""
function lift!(raw,b::LocalBasis,x)
    length(raw)==b.source.dim && length(x)==b.dim || throw(DimensionMismatch())
    fill!(raw,0)
    for g in b.groups
        X=reshape(view(x,g.range),g.dim24,g.dim13)
        Y=b.Q[g.cluster24_key]*X*b.Q[g.cluster13_key]'
        for (ci,r,c) in b.source.groups[g.original_index].placements
            ch=b.source.channels[ci];nr=D.m24(ch);nc=D.m13(ch)
            copyto!(view(raw,ch.offset+1:ch.offset+nr*nc),vec(view(Y,r+1:r+nr,c+1:c+nc)))
        end
    end
    raw
end
function restrict!(x,b::LocalBasis,raw)
    length(raw)==b.source.dim && length(x)==b.dim || throw(DimensionMismatch())
    for g in b.groups
        og=b.source.groups[g.original_index];Y=zeros(og.dim24,og.dim13)
        for (ci,r,c) in og.placements
            ch=b.source.channels[ci];nr=D.m24(ch);nc=D.m13(ch)
            @views Y[r+1:r+nr,c+1:c+nc].=reshape(raw[ch.offset+1:ch.offset+nr*nc],nr,nc)
        end
        view(x,g.range).=vec(b.Q[g.cluster24_key]'*Y*b.Q[g.cluster13_key])
    end
    x
end
end
