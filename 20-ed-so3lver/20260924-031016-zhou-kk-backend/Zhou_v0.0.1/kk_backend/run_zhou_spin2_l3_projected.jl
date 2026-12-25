#!/usr/bin/env julia

# Old September 5 convention: retain only L3 target eigenstates with Et<Es,
# then add the 7/5 L2→L3 term to the validated L1/L2 saved-window K².
# Usage: julia --project=PINNED_FUZZIFIED run_zhou_spin2_l3_projected.jl N SPECTRUM SCALAR_KK SPIN2_PARTIAL L3_SELECTION_TSV OUTPUT
using FuzzifiED
using FuzzifiED.SO3lver
using LinearAlgebra
using SHA
include(joinpath(@__DIR__,"KKProjection.jl"))
include(joinpath(@__DIR__,"ZhouGenerator.jl"))
using .KKProjection
using .ZhouGenerator
FuzzifiED.ElementType=Float64
FuzzifiED.SilentStd=true
sha_file(path)=open(io->bytes2hex(sha256(io)),path)
const SEGMENT_SHA="fc8a88df44cc34443fee1c916b000bb087ba989e4d2d2397b73620f7b3731c87"
const SELECT_COLUMNS=("pair","root","nev","eig_payload_sha256",
    "result_h_payload_sha256","segment_payload_sha256","dim","state_count",
    "max_h_residual","max_c2_residual","guard_status")
function selection_row_sha(row,a,b)
    fields=("s$(a)_s$(b)",row.root,string(row.nev),string(row.dim),
            string(row.state_count),row.eig_sha,row.result_sha,
            repr(row.max_h),repr(row.max_c2),SEGMENT_SHA)
    bytes2hex(sha256(collect(codeunits(join(fields,"\0")))))
end

function read_selection(path)
    isfile(path) && !islink(path) || error("Missing L3 selection index")
    lines=readlines(path)
    !isempty(lines) && Tuple(split(first(lines),'\t'))==SELECT_COLUMNS ||
        error("Wrong L3 selection columns")
    rows=Dict{Tuple{Int,Int},NamedTuple}()
    for line in lines[2:end]
        parts=split(line,'\t';keepempty=true)
        length(parts)==length(SELECT_COLUMNS) || error("Malformed L3 selection row")
        data=Dict(SELECT_COLUMNS .=> parts)
        m=match(r"^s([0-2])_s([0-2])$",data["pair"])
        m===nothing && error("Invalid L3 pair key")
        a,b=parse(Int,m[1]),parse(Int,m[2])
        a<=b || error("Unordered L3 pair key")
        pair=(a,b)
        haskey(rows,pair) && error("Duplicate L3 pair selection")
        root=normpath(data["root"])
        startswith(root,"/nfs/work/researcher/Zhou_v0.0.3_l3_20260924/checkpoints/") ||
            error("L3 selection outside isolated spectrum root")
        isdir(root) && !islink(root) || error("Invalid L3 root")
        nev=parse(Int,data["nev"]);dim=parse(Int,data["dim"])
        count=parse(Int,data["state_count"])
        nev>=2 && dim>0 && count>=nev || error("Incomplete L3 eigensystem count")
        max_h=parse(Float64,data["max_h_residual"])
        max_c2=parse(Float64,data["max_c2_residual"])
        max_h<=1e-6 && max_c2<=1e-6 || error("L3 selected residual gate failed")
        data["guard_status"]=="PASS" || error("L3 C2/energy guard not certified")
        data["segment_payload_sha256"]==SEGMENT_SHA ||
            error("L3 segment basis differs from frozen N10")
        for name in ("eig_payload_sha256","result_h_payload_sha256")
            occursin(r"^[0-9a-f]{64}$",data[name]) || error("Malformed L3 SHA $name")
        end
        rows[pair]=(root=root,nev=nev,dim=dim,state_count=count,
                    eig_sha=data["eig_payload_sha256"],
                    result_sha=data["result_h_payload_sha256"],
                    max_h=max_h,max_c2=max_c2)
    end
    rows
end

function read_requirements(path)
    isfile(path) && !islink(path) || error("Missing L3 C2/energy requirements")
    lines=readlines(path)
    length(lines)>=2 || error("Empty L3 requirements")
    names=split(first(lines),'\t')
    expected=("pair","C2","selected_L2_source_count","selected_L2_Emax",
              "current_L1_L2_common_target_ceiling",
              "requested_L3_same_C2_guard_energy","status")
    Tuple(names)==expected || error("Wrong L3 requirements columns")
    guards=Dict{Tuple{Int,Int,Int},Float64}()
    for line in lines[2:end]
        parts=split(line,'\t';keepempty=true)
        length(parts)==length(expected) || error("Malformed L3 requirement row")
        parts[7]=="needs_L3_same_C2" || continue
        m=match(r"^s([0-2])_s([0-2])$",parts[1])
        m===nothing && error("Bad L3 requirement pair")
        key=(parse(Int,m[1]),parse(Int,m[2]),parse(Int,parts[2]))
        haskey(guards,key) && error("Duplicate L3 C2 guard")
        guard=parse(Float64,parts[6])
        isfinite(guard) || error("Invalid L3 guard energy")
        guards[key]=guard
    end
    guards
end

function load_source(root,a,b)
    key="s$(a)_s$(b)_L2"
    eigroot=joinpath(root,"blocks",key,"eig.ckpt")
    diagroot=joinpath(root,"blocks",key,"result_h.ckpt")
    eig=checked_checkpoint(eigroot);diag=checked_checkpoint(diagroot)
    eig.meta.run==diag.meta.run || error("Source metadata mismatch")
    win=state_window(eig,diag)
    (win=win,dim=eig.dim,meta=eig.meta.run,
     sha=sha_file(joinpath(eigroot,"payload.jls")))
end

function load_target(row,a,b,source_meta)
    key="s$(a)_s$(b)_L3"
    eigpath=joinpath(row.root,"blocks",key,"eig.ckpt","payload.jls")
    resultpath=joinpath(row.root,"blocks",key,"result_h.ckpt","payload.jls")
    sha_file(eigpath)==row.eig_sha && sha_file(resultpath)==row.result_sha ||
        error("L3 selection payload SHA changed $key")
    sha_file(joinpath(row.root,"segment_spaces.ckpt","payload.jls"))==SEGMENT_SHA ||
        error("L3 segment basis SHA changed $key")
    eig=checked_checkpoint(dirname(eigpath))
    diag=checked_checkpoint(dirname(resultpath))
    eig.meta.run==diag.meta.run || error("L3 eig/result metadata mismatch $key")
    m=eig.meta.run
    for field in (:nm,:g,:source_sha,:package_sha,:runner_sha,:helper_sha,
                  :c2_phase_sha,:julia_version,:element_type,:issymmetric)
        getproperty(m,field)==getproperty(source_meta,field) ||
            error("L3/source physical fingerprint mismatch $field")
    end
    m.nev==row.nev || error("L3 selected nev mismatch")
    win=state_window(eig,diag)
    eig.dim==row.dim && length(win.E)==row.state_count ||
        error("L3 selected shape/count mismatch")
    maximum(r.rh for r in diag.rows)<=row.max_h+1e-12 &&
        maximum(r.rc for r in diag.rows)<=row.max_c2+1e-12 ||
        error("L3 selected measured residual exceeds index")
    (win=win,dim=eig.dim,meta=m,sha=row.eig_sha,
     max_h=maximum(r.rh for r in diag.rows),
     max_c2=maximum(r.rc for r in diag.rows))
end

function one_pair(root,out,seg,N,a,b,selection,source,candidates,generator_sha,
                  row_sha,partial_root)
    key="s$(a)_s$(b)"
    path=joinpath(out,"pairs",key*".ckpt")
    target=load_target(selection,a,b,source.meta)
    source_space=BuildCompSpace([seg[a+1],seg[b+1]],[2N,0,0],4)
    target_space=BuildCompSpace([seg[a+1],seg[b+1]],[2N,0,0],6)
    source_space.dim==source.dim && target_space.dim==target.dim ||
        error("L2/L3 CompSpace dimension mismatch $key")
    if isdir(path)
        saved=checked_checkpoint(path)
        saved.schema=="zhou-kk-spin2-l3-projected-pair-v2" && saved.N==N &&
            saved.a==a && saved.b==b && saved.source_eig_sha==source.sha &&
            saved.target_eig_sha==target.sha &&
            saved.generator_sha==generator_sha &&
            saved.selection_row_sha==row_sha ||
            error("Existing L3 projection source mismatch $key")
        println("RESUME L3 PROJECTED $key")
        return saved
    end
    ops=(BuildCompOperator(source_space,target_space,candidates.density_squared,2),
         BuildCompOperator(source_space,target_space,candidates.symplectic_pair_squared,2))
    S=source.win;T=target.win
    overlaps=[zeros(Float64,length(T.E),length(S.E)) for _ in 1:2]
    exact_gram=zeros(Float64,2,2,length(S.E))
    for j in eachindex(S.E)
        images=(ops[1]*S.V[:,j],ops[2]*S.V[:,j])
        for p in 1:2
            overlaps[p][:,j]=T.V'*images[p]
            for q in p:2
                exact_gram[p,q,j]=exact_gram[q,p,j]=dot(images[p],images[q])
            end
        end
    end
    partial=checked_checkpoint(joinpath(partial_root,"components",
        "$(key)_L2_to_L1.ckpt"))
    partial.source_eig_sha==source.sha || error("L3/partial L2 source mismatch")
    value=(schema="zhou-kk-spin2-l3-projected-pair-v2",N=N,a=a,b=b,
           generator_sha=generator_sha,selection_row_sha=row_sha,
           source_eig_sha=source.sha,target_eig_sha=target.sha,
           source_energy=copy(S.E),source_c2=[r.c2 for r in S.rows],
           target_energy=copy(T.E),target_c2=[r.c2 for r in T.rows],
           overlap_density=overlaps[1],overlap_pair=overlaps[2],
           exact_image_gram=exact_gram,target_dim=target.dim,
           source_meta=source.meta,target_meta=target.meta,
           target_max_h=target.max_h,target_max_c2=target.max_c2)
    save_checkpoint(path,value)
    println("SAVED L3 PROJECTED $key source=$(length(S.E)) target=$(length(T.E))")
    value
end

function analyze_pair(pair,partial_channels,c,requirements,pair_key;threshold=0.25)
    out=NamedTuple[]
    for ch in partial_channels
        if ch.status!="partial_lower_bound_only"
            push!(out,(c2=ch.c2,status="existing_L1_L2_window_unavailable",
                       result=nothing))
            continue
        end
        ids=findall(i->abs(pair.target_c2[i]-ch.c2)<1e-5,
                    eachindex(pair.target_c2))
        if isempty(ids)
            push!(out,(c2=ch.c2,status="missing_L3_C2_target",
                       source_count=length(ch.source_ids),result=nothing))
            continue
        end
        old_source=ch.source_ids
        old_ceiling=ch.result.target_ceiling
        new_ceiling=maximum(pair.target_energy[ids])
        required_guard=get(requirements,(pair_key[1],pair_key[2],ch.c2),nothing)
        required_guard===nothing && error("Unregistered L3 guard C2=$(ch.c2)")
        new_ceiling>=required_guard-1e-8 ||
            error("L3 same-C2 target window has not reached required guard C2=$(ch.c2)")
        selected=filter(j->pair.source_energy[j]<min(old_ceiling,new_ceiling)-1e-8,
                        old_source)
        if isempty(selected)
            push!(out,(c2=ch.c2,status="no_common_three_target_energy_window",
                       source_count=length(old_source),result=nothing))
            continue
        end
        positions=Int[findfirst(==(j),old_source)::Int for j in selected]
        lower=ch.result.k2_partial_matrix[positions,positions]
        M=c[1]*pair.overlap_density[ids,selected]+c[2]*pair.overlap_pair[ids,selected]
        K=M.*[pair.target_energy[i]<pair.source_energy[j]-1e-10 for i in ids,j in selected]
        total=Matrix(Symmetric(lower+(7/5)*(K'*K)))
        minimum(eigvals(Symmetric(total-lower)))>=-1e-8 ||
            error("L3 contribution is not positive semidefinite")
        F=eigen(Symmetric(total))
        values=real.(F.values)
        count_low=count(<=(threshold),values)
        exact_missing=Float64[];capture=Float64[]
        for (col,j) in enumerate(selected)
            exact=real(dot(c,pair.exact_image_gram[:,:,j]*c))
            captured=sum(abs2,M[:,col])
            captured<=exact+1e-8*max(1,exact) ||
                error("Saved L3 overlap exceeds exact image norm")
            push!(exact_missing,max(exact-captured,0))
            exact>1e-14 && push!(capture,clamp(captured/exact,0,1))
        end
        status=count_low>0 ? "three_target_energy_projected_saved_window" :
                             "no_mode_below_threshold"
        projected=nothing
        if count_low>0
            Q=F.vectors[:,1:count_low]
            H=Diagonal(pair.source_energy[selected])
            D=eigen(Hermitian(Q'*H*Q))
            V=Q*D.vectors
            projected=(energies=D.values,coefficients=V,
                H_residuals=[norm(H*view(V,:,j)-D.values[j]*view(V,:,j))
                             for j in eachindex(D.values)])
        end
        result=(source_ids=selected,target_ids=ids,k2_values=values,
                k2_matrix=total,prior_partial_values=real.(eigvals(Symmetric(lower))),
                projected=projected,target_ceiling=min(old_ceiling,new_ceiling),
                closure_margin=min(old_ceiling,new_ceiling)-maximum(pair.source_energy[selected]),
                L3_missing_window_norm2_max=maximum(exact_missing),
                L3_capture_min=isempty(capture) ? nothing : minimum(capture),
                L3_capture_mean=isempty(capture) ? nothing : sum(capture)/length(capture))
        push!(out,(c2=ch.c2,status=status,source_count=length(selected),result=result))
    end
    out
end

function main(args=ARGS)
    length(args)==6 || error("usage: run_zhou_spin2_l3_projected.jl N SPECTRUM SCALAR_KK SPIN2_PARTIAL L3_SELECTION_TSV OUTPUT")
    N=parse(Int,args[1]);root=abspath(args[2]);scalar_root=abspath(args[3]);
    partial_root=abspath(args[4]);selection_path=abspath(args[5]);out=abspath(args[6])
    mkpath(out)
    scalar=checked_checkpoint(joinpath(scalar_root,"summary.ckpt"))
    partial=checked_checkpoint(joinpath(partial_root,"summary.ckpt"))
    scalar.N==partial.N==N &&
        scalar.generator_coefficients==partial.generator_coefficients ||
        error("Scalar/partial generator calibration mismatch")
    segpath=joinpath(root,"segment_spaces.ckpt","payload.jls")
    sha_file(segpath)==SEGMENT_SHA || error("Frozen N10 segment basis SHA changed")
    seg=checked_checkpoint(dirname(segpath)).spaces
    selection=read_selection(selection_path)
    selection_sha=sha_file(selection_path)
    requirements_path=abspath(get(ENV,"KK_L3_REQUIREMENTS",
                                  joinpath(@__DIR__,"l3_requirements.tsv")))
    requirements=read_requirements(requirements_path)
    requirements_sha=sha_file(requirements_path)
    generator_sha=sha_file(joinpath(@__DIR__,"ZhouGenerator.jl"))
    candidates=generator_candidates(N)
    all_pairs=[(a,b) for a in 0:2 for b in a:2]
    selected=if haskey(ENV,"KK_L3_PAIRS")
        [begin
             m=match(r"^(\d):(\d)$",strip(part))
             m===nothing && error("Invalid KK_L3_PAIRS entry: $part")
             (parse(Int,m[1]),parse(Int,m[2]))
         end for part in split(ENV["KK_L3_PAIRS"],",")]
    else
        sort(collect(keys(selection)))
    end
    all(p->p in all_pairs && haskey(selection,p),selected) &&
        length(unique(selected))==length(selected) ||
        error("Requested L3 pair lacks unique selected checkpoint")
    summaries=Dict{Tuple{Int,Int},Any}()
    for (a,b) in selected
        source=load_source(root,a,b)
        pair=one_pair(root,out,seg,N,a,b,selection[(a,b)],source,candidates,
                      generator_sha,selection_row_sha(selection[(a,b)],a,b),
                      partial_root)
        summaries[(a,b)]=analyze_pair(pair,partial.channels[(a,b)],
                                      scalar.generator_coefficients,
                                      requirements,(a,b))
        GC.gc()
    end
    final=(schema="zhou-kk-spin2-l3-energy-projected-v1",N=N,source_l=2,
           target_l=(1,2,3),weights=(3/5,1.0,7/5),
           generator_coefficients=scalar.generator_coefficients,
           generator_sha=generator_sha,selection_sha=selection_sha,
           requirements_sha=requirements_sha,
           scalar_summary_sha=sha_file(joinpath(scalar_root,"summary.ckpt","payload.jls")),
           partial_summary_sha=sha_file(joinpath(partial_root,"summary.ckpt","payload.jls")),
           channels=summaries,
           interpretation="old energy-lowering convention on saved source and verified target eigenstate windows; no claim beyond C2 and window coverage")
    name=length(selected)==length(all_pairs) ? "summary.ckpt" :
        "summary_"*join(["s$(a)_s$(b)" for (a,b) in selected],"_")*".ckpt"
    save_checkpoint(joinpath(out,name),final)
    println("SAVED L2 THREE-TARGET ENERGY-PROJECTED SUMMARY $(joinpath(out,name))")
end

abspath(PROGRAM_FILE)==abspath(@__FILE__) && main()
