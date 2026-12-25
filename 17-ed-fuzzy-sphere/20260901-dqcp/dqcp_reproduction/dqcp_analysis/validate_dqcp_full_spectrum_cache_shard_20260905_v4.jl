#!/usr/bin/env julia

# Independent publication gate for one two-sector, 72-state Stage-A cache shard.
# Unlike the lightweight CSV preflight, this validator deserializes every state,
# reconstructs H/L2/C2, recomputes residuals and Gram matrices, and binds all
# published rows to the immutable payloads and launch/deployment provenance.

include(joinpath(@__DIR__, "dqcp_full_spectrum_kk_shard_20260905_v1.jl"))

function cache_v4_cli(args)
    opts=Dict("run-dir"=>"","nm"=>"","shard-id"=>"","deployment-manifest"=>"","publish"=>"false")
    for arg in args
        startswith(arg,"--") || error("unknown argument: $arg")
        pair=split(arg[3:end],'=';limit=2)
        if length(pair)==1 && pair[1]=="publish"
            opts["publish"]="true"
        elseif length(pair)==2 && haskey(opts,pair[1])
            opts[pair[1]]=pair[2]
        else
            error("invalid option: $arg")
        end
    end
    all(!isempty(opts[key]) for key in ("run-dir","nm","shard-id","deployment-manifest")) ||
        error("run-dir, nm, shard-id and deployment-manifest are required")
    result=(run_dir=abspath(opts["run-dir"]),nm=parse(Int,opts["nm"]),shard_id=opts["shard-id"],
        deployment_manifest=abspath(opts["deployment-manifest"]),publish=opts["publish"]=="true")
    result.nm in 6:10 || error("Stage-A validation requires N=6:10")
    isdir(result.run_dir) && !islink(result.run_dir) || error("invalid run directory")
    isfile(result.deployment_manifest) && !islink(result.deployment_manifest) || error("invalid deployment manifest")
    return result
end

function cache_v4_parse_kv(path)
    isfile(path) && !islink(path) || error("invalid key/value file: $path")
    result=Dict{String,String}()
    for line in readlines(path)
        pair=split(line,'=';limit=2)
        length(pair)==2 && !isempty(pair[1]) && !haskey(result,pair[1]) || error("malformed key/value file: $path")
        result[pair[1]]=pair[2]
    end
    return result
end

cache_v4_float(row,name)=parse(Float64,getproperty(row,name))
cache_v4_int(row,name)=parse(Int,getproperty(row,name))
cache_v4_labels(row)=ntuple(i->cache_v4_int(row,(:particle_hole,:cartan_x1,:cartan_x2,:exchange_x,:rotation_y)[i]),5)

function cache_v4_close(a,b;atol=2e-10,rtol=2e-9)
    isfinite(a) && isfinite(b) && isapprox(a,b;atol=atol,rtol=rtol) || error("numeric binding mismatch: $a versus $b")
end

function cache_v4_validate_deployment(path)
    lines=readlines(path)
    !isempty(lines) || error("empty deployment manifest")
    entries=Dict{String,String}()
    for line in lines
        parts=split(line,"  ";limit=2)
        length(parts)==2 && occursin(r"^[0-9a-f]{64}$",parts[1]) && !haskey(entries,parts[2]) ||
            error("malformed deployment manifest")
        entries[parts[2]]=parts[1]
    end
    required=("dqcp_analysis/dqcp_full_spectrum_kk_shard_20260905_v1.jl",
        "dqcp_analysis/dqcp_full_spectrum_kk_contract_20260905_v1.jl",
        "dqcp_analysis/validate_dqcp_full_spectrum_cache_shard_20260905_v4.jl")
    all(haskey(entries,name) for name in required) || error("deployment manifest lacks validator/worker contract")
    return true
end

function cache_v4_validate(opt)
    root=opt.run_dir
    provenance_path=joinpath(root,"cache_provenance.csv")
    levels_path=joinpath(root,"sector_levels.csv")
    run_path=joinpath(root,"run_provenance.csv")
    launch_path=joinpath(root,"launch.meta")
    all(path->isfile(path)&&!islink(path),(provenance_path,levels_path,run_path,launch_path)) || error("missing shard publication input")
    provenance=full_kk_csv_20260905_v1(provenance_path)
    levels=full_kk_csv_20260905_v1(levels_path)
    run_rows=full_kk_csv_20260905_v1(run_path)
    length(provenance)==2 && length(levels)==144 && length(run_rows)==1 || error("two-sector 72-state coverage mismatch")
    run=only(run_rows)
    run.schema_version==FULL_KK_SCHEMA_20260905_V1 && run.model_id==FULL_KK_MODEL_20260905_V1 &&
        cache_v4_int(run,:nm)==opt.nm && run.shard_id==opt.shard_id && run.stage=="cache-only" || error("run identity mismatch")
    cache_v4_float(run,:delta_max)==5.5 && cache_v4_int(run,:nstates)==72 &&
        cache_v4_int(run,:ncv)==160 && cache_v4_int(run,:num_th)==48 || error("run numerical contract mismatch")
    abspath(run.deployment_manifest_path)==opt.deployment_manifest &&
        run.deployment_manifest_sha256==full_kk_sha256_20260905_v1(opt.deployment_manifest) || error("deployment provenance mismatch")
    cache_v4_validate_deployment(opt.deployment_manifest)
    for (pathfield,hashfield) in ((:plan_path,:plan_sha256),(:shard_plan_path,:shard_plan_sha256))
        path=getproperty(run,pathfield)
        isabspath(path) && isfile(path) && !islink(path) && full_kk_sha256_20260905_v1(path)==getproperty(run,hashfield) || error("plan provenance mismatch")
    end
    generator_dir=run.generator_dir
    isabspath(generator_dir) && isdir(generator_dir) && !islink(generator_dir) || error("invalid generator directory")
    full_kk_sha256_20260905_v1(joinpath(generator_dir,"summary.csv"))==run.generator_summary_sha256 || error("generator summary changed")
    full_kk_sha256_20260905_v1(joinpath(generator_dir,"generator_coefficients.csv"))==run.generator_coefficients_sha256 || error("generator coefficients changed")
    if run.cache_index=="none"
        run.cache_index_sha256=="none" || error("cache-index provenance mismatch")
    else
        isabspath(run.cache_index) && isfile(run.cache_index) && !islink(run.cache_index) &&
            full_kk_sha256_20260905_v1(run.cache_index)==run.cache_index_sha256 || error("cache-index provenance mismatch")
    end
    launch=cache_v4_parse_kv(launch_path)
    get(launch,"schema_version","")=="dqcp-full-spectrum-cache-launch/v4" &&
        parse(Int,get(launch,"nm","-1"))==opt.nm && get(launch,"shard_id","")==opt.shard_id || error("launch identity mismatch")

    generator=validated_generator(opt.nm,generator_dir)
    expected_v0=-TUNED_V_OVER_U[opt.nm]
    generator.spec.u0==1.0 && generator.spec.v0==expected_v0 || error("registered DQCP tuning mismatch")
    energy_ceiling=cache_v4_float(run,:energy_ceiling)
    cache_v4_close(energy_ceiling,cache_v4_float(run,:e0)+5.5/generator.alpha;atol=1e-12,rtol=1e-12)
    FuzzifiED.NumThreads=48
    workspace=(spec=generator.spec,h_terms=SimplifyTerms(GetDenIntTerms(opt.nm,4,[generator.spec.u0])+
        GetPairIntTerms(opt.nm,4,[generator.spec.v0],generator.spec.omega)),
        l2_terms=GetL2Terms(opt.nm,4),c2_terms=GetC2Terms(opt.nm,4,:Sp))
    qnf=dqcp_qnf(opt.nm)
    cfs=Confs(4*opt.nm,[2*opt.nm,0,0,0],dqcp_qnd(opt.nm))
    identities=Set{NTuple{5,Int}}()
    for row in provenance
        row.schema_version==FULL_KK_SCHEMA_20260905_V1 && row.model_id==FULL_KK_MODEL_20260905_V1 &&
            cache_v4_int(row,:nm)==opt.nm && row.shard_id==opt.shard_id && cache_v4_int(row,:state_count)==72 || error("cache provenance identity mismatch")
        labels=cache_v4_labels(row)
        labels in identities && error("duplicate cache sector")
        push!(identities,labels)
        state_path=row.state_path; metadata_path=row.metadata_path
        for (path,digest) in ((state_path,row.state_sha256),(metadata_path,row.metadata_sha256))
            isabspath(path) && isfile(path) && !islink(path) && full_kk_sha256_20260905_v1(path)==digest || error("cache file hash/path mismatch")
        end
        payload=open(deserialize,state_path)
        full_kk_sha256_20260905_v1(state_path)==row.state_sha256 || error("state payload changed while read")
        sector=full_kk_make_sector_20260905_v1(labels,cfs,qnf)
        diagnostics=full_kk_validate_cache_identity_20260905_v1(payload,opt.nm,labels,sector.basis.dim,expected_v0)
        full_kk_validate_cache_metadata_20260905_v1(metadata_path,state_path,payload,labels,diagnostics,expected_v0)
        hasproperty(payload,:ncv) && payload.ncv==160 || error("payload ncv mismatch")
        hasproperty(payload,:required_energy_ceiling) || error("payload lacks closure ceiling")
        cache_v4_close(payload.required_energy_ceiling,energy_ceiling;atol=1e-12,rtol=1e-12)
        maximum(level.energy for level in payload.levels)>energy_ceiling+1e-8 || error("Delta<=5.5 window is not closed")
        cache_v4_close(cache_v4_float(row,:max_energy),maximum(level.energy for level in payload.levels))
        cache_v4_int(row,:basis_dimension)==sector.basis.dim || error("basis dimension mismatch")

        selected=filter(candidate->cache_v4_labels(candidate)==labels,levels)
        length(selected)==72 || error("sector-level coverage mismatch")
        sort!(selected;by=candidate->cache_v4_int(candidate,:state_index))
        [cache_v4_int(candidate,:state_index) for candidate in selected]==collect(1:72) || error("sector-level index mismatch")
        states=reduce(hcat,(level.state for level in payload.levels))
        gram_error=maximum(abs.(adjoint(states)*states-I))
        gram_error<=FULL_KK_STATE_ORTHOGONALITY_LIMIT_20260905_V1 || error("recomputed Gram gate failed")
        cache_v4_close(cache_v4_float(row,:state_orthogonality_error),gram_error;atol=1e-11,rtol=1e-6)
        operators=((:h_residual,workspace.h_terms,:energy,FULL_KK_ABS_H_RESIDUAL_LIMIT_20260905_V1),
            (:l2_residual,workspace.l2_terms,:l2,FULL_KK_SYMMETRY_RESIDUAL_LIMIT_20260905_V1),
            (:c2_residual,workspace.c2_terms,:c2,FULL_KK_SYMMETRY_RESIDUAL_LIMIT_20260905_V1))
        for (residual_name,terms,eigenvalue_name,limit) in operators
            matrix=OpMat(Operator(sector.basis,terms);num_th=48,disp_std=false)
            for index in 1:72
                level=payload.levels[index]; published=selected[index]
                cache_v4_int(published,:nm)==opt.nm && published.model_id==FULL_KK_MODEL_20260905_V1 && published.shard_id==opt.shard_id || error("published level identity mismatch")
                cache_v4_close(cache_v4_float(published,:energy),level.energy)
                cache_v4_close(cache_v4_float(published,:l2),level.l2)
                cache_v4_close(cache_v4_float(published,:c2),level.c2)
                cache_v4_int(published,:ell)==level.ell || error("published spin mismatch")
                value=getproperty(level,eigenvalue_name)
                recomputed=norm(matrix*level.state-value*level.state)
                recomputed<=limit || error("recomputed $(residual_name) gate failed")
                cache_v4_close(cache_v4_float(published,residual_name),recomputed;atol=2e-9,rtol=2e-5)
                cache_v4_close(getproperty(level,residual_name),recomputed;atol=2e-9,rtol=2e-5)
            end
            matrix=nothing; GC.gc(true)
        end
    end
    length(identities)==2 && Set(last.(collect(identities)))==Set((-1,1)) &&
        length(Set(identity[1:4] for identity in identities))==1 || error("shard is not one opposite-Ry pair")
    return (provenance_path,levels_path,run_path,launch_path)
end

function cache_v4_publish(opt,paths)
    opt.publish || return
    root=opt.run_dir
    manifest=joinpath(root,"sha256.txt")
    validated=joinpath(root,"VALIDATED")
    success=joinpath(root,"SUCCESS")
    any(ispath,(manifest,validated,success)) && error("refuse validation overwrite")
    full_kk_atomic_20260905_v1(manifest) do io
        for path in paths
            println(io,"$(full_kk_sha256_20260905_v1(path))  $(basename(path))")
        end
    end
    marker="status=PASS\nvalidator=independent-julia-v4\nmanifest_sha256=$(full_kk_sha256_20260905_v1(manifest))\n"
    full_kk_atomic_20260905_v1(validated) do io; print(io,marker); end
    full_kk_atomic_20260905_v1(success) do io; print(io,marker); end
end

function cache_v4_main(args=ARGS)
    opt=cache_v4_cli(args)
    paths=cache_v4_validate(opt)
    cache_v4_publish(opt,paths)
    println("status=PASS nm=$(opt.nm) shard=$(opt.shard_id) sectors=2 levels=144 independent_residuals=true")
end

abspath(PROGRAM_FILE)==abspath(@__FILE__) && cache_v4_main()
