#!/usr/bin/env julia

# One undirected zero-weight sector-pair shard for the finite saved-window
# four-flavour Sp(4) DQCP spectrum.  Existing caches are reused only after
# exact hash/schema/identity/closure checks; otherwise a new immutable cache
# is produced inside the unique shard root.

include(joinpath(@__DIR__, "..", "dqcp_k_projection", "dqcp_k_queue_projection.jl"))
include(joinpath(@__DIR__, "dqcp_full_spectrum_kk_contract_20260905_v1.jl"))
using Serialization

function full_kk_cli_20260905_v1(args)
    opts = Dict(
        "nm"=>"", "plan"=>"", "shard-plan"=>"", "shard-id"=>"", "generator-dir"=>"",
        "cache-index"=>"none", "deployment-manifest"=>"", "states"=>"72", "num-th"=>"48",
        "eig-tol"=>"1e-8", "ncv"=>"160", "delta-max"=>"5.5", "stage"=>"kk",
        "e0"=>"nan", "outdir"=>"",
    )
    for arg in args
        startswith(arg, "--") || error("unknown argument: $arg")
        pair = split(arg[3:end], '='; limit=2)
        length(pair) == 2 && haskey(opts, pair[1]) || error("invalid option: $arg")
        opts[pair[1]] = pair[2]
    end
    all(!isempty(opts[key]) for key in ("nm","plan","shard-plan","shard-id","generator-dir","deployment-manifest","outdir")) ||
        error("nm, plan, shard-plan, shard-id, generator-dir and outdir are required")
    result = (
        nm=parse(Int,opts["nm"]), plan=abspath(opts["plan"]), shard_plan=abspath(opts["shard-plan"]),
        shard_id=opts["shard-id"],
        generator_dir=abspath(opts["generator-dir"]), cache_index=opts["cache-index"] == "none" ?
            "none" : abspath(opts["cache-index"]), nstates=parse(Int,opts["states"]),
        deployment_manifest=abspath(opts["deployment-manifest"]),
        num_th=parse(Int,opts["num-th"]), eig_tol=parse(Float64,opts["eig-tol"]),
        ncv=parse(Int,opts["ncv"]), delta_max=parse(Float64,opts["delta-max"]),
        e0=parse(Float64,opts["e0"]), outdir=abspath(opts["outdir"]), stage=opts["stage"],
    )
    result.nm in (5,6,7,8,9,10) || error("production N must be in 5:10")
    result.nstates == 72 && result.ncv >= result.nstates + 2 || error("production requires nested 50/72 eigensolver window")
    result.num_th == 48 || error("production requires 48 FuzzifiED threads")
    result.stage in ("kk", "cache-only") || error("stage must be kk or cache-only")
    result.delta_max == 5.5 && isfinite(result.e0) || error("finite-window/e0 contract mismatch")
    isfile(result.deployment_manifest) && !islink(result.deployment_manifest) || error("invalid deployment manifest")
    isdir(result.outdir) && !islink(result.outdir) &&
        all(name -> name == "launch.meta", readdir(result.outdir)) ||
        error("outdir must be a new real directory containing at most launch.meta")
    return result
end

function full_kk_csv_20260905_v1(path)
    lines = readlines(path)
    length(lines) >= 2 || error("empty CSV: $path")
    names = Symbol.(split(lines[1], ','))
    rows = NamedTuple[]
    for line in lines[2:end]
        values = split(line, ','; keepempty=true)
        length(values) == length(names) || error("malformed CSV: $path")
        push!(rows, NamedTuple{Tuple(names)}(Tuple(values)))
    end
    return rows
end

function full_kk_atomic_20260905_v1(writer, path)
    ispath(path) && error("refuse overwrite: $path")
    temporary, io = mktemp(dirname(path); cleanup=false)
    try
        writer(io); flush(io); close(io)
        ispath(path) && error("output appeared concurrently: $path")
        mv(temporary, path; force=false)
    catch
        isopen(io) && close(io)
        ispath(temporary) && rm(temporary; force=true)
        rethrow()
    end
    return path
end

function full_kk_write_rows_20260905_v1(path, rows)
    isempty(rows) && error("refuse empty output: $path")
    names = propertynames(first(rows))
    full_kk_atomic_20260905_v1(path) do io
        println(io, join(names, ','))
        for row in rows
            println(io, join((getproperty(row, name) for name in names), ','))
        end
    end
end

function full_kk_cache_index_20260905_v1(path, nm)
    path == "none" && return NamedTuple[]
    rows = full_kk_csv_20260905_v1(path)
    required = (:schema_version,:model_id,:nm,:particle_hole,:cartan_x1,:cartan_x2,
                :exchange_x,:rotation_y,:state_path,:state_sha256,:metadata_path,:metadata_sha256,
                :state_count,:validated)
    propertynames(first(rows)) == required || error("cache index header mismatch")
    result = NamedTuple[]
    seen = Set{NTuple{5,Int}}()
    for row in rows
        row.schema_version == "1" && row.model_id == FULL_KK_MODEL_20260905_V1 &&
            parse(Int,row.nm) == nm && parse(Int,row.state_count)>0 && row.validated=="true" ||
            error("cache index identity mismatch")
        labels = ntuple(i -> parse(Int,getproperty(row,required[i+3])), 5)
        labels in seen && error("duplicate cache labels")
        push!(seen, labels)
        for (pathfield, hashfield) in ((:state_path,:state_sha256),(:metadata_path,:metadata_sha256))
            candidate = getproperty(row,pathfield)
            isabspath(candidate) && isfile(candidate) && !islink(candidate) || error("invalid cache path")
            occursin(r"^[0-9a-f]{64}$",getproperty(row,hashfield)) || error("invalid cache digest")
        end
        push!(result, merge(row,(labels=labels,)))
    end
    return result
end

function full_kk_make_sector_20260905_v1(labels, cfs, qnf)
    tag = "P$(labels[1])_Z$(labels[2])$(labels[3])_X$(labels[4])_Ry$(labels[5])"
    return (tag=tag, basis=Basis(cfs, collect(labels), qnf))
end

function full_kk_normalize_levels_20260905_v1(payload)
    return [(
        index=hasproperty(level,:state_index) ? level.state_index : level.index,
        state_index=hasproperty(level,:state_index) ? level.state_index : level.index,
        energy=Float64(level.energy), state=level.state, ell=Int(level.ell),
        l2=Float64(level.l2), c2=Float64(level.c2), h_residual=Float64(level.h_residual),
        l2_residual=Float64(level.l2_residual), c2_residual=Float64(level.c2_residual),
    ) for level in payload.levels]
end

function full_kk_validate_cache_metadata_20260905_v1(path,state_path,payload,labels,diagnostics,expected_v0)
    metadata=full_kk_csv_20260905_v1(path)
    length(metadata)==1 || error("cache metadata must have exactly one row")
    row=only(metadata)
    required=(:schema_version,:model_id,:nm,:nf,:ne,:particle_hole,:cartan_x1,:cartan_x2,
        :exchange_x,:rotation_y,:basis_dim,:state_count,:u0,:v0,:max_h_residual,
        :max_l2_residual,:max_c2_residual,:max_state_norm_error,:states_file)
    all(name->name in propertynames(row),required) || error("cache metadata schema incomplete")
    parse(Int,row.schema_version)==1 && row.model_id==FULL_KK_MODEL_20260905_V1 &&
        parse(Int,row.nm)==payload.nm && parse(Int,row.nf)==4 && parse(Int,row.ne)==2 * payload.nm ||
        error("cache metadata model/filling mismatch")
    parse(Float64,row.u0)==1.0 && parse(Float64,row.v0)==expected_v0 ||
        error("cache metadata Hamiltonian mismatch")
    metadata_labels=(parse(Int,row.particle_hole),parse(Int,row.cartan_x1),parse(Int,row.cartan_x2),
                     parse(Int,row.exchange_x),parse(Int,row.rotation_y))
    metadata_labels==labels || error("cache metadata labels mismatch")
    parse(Int,row.basis_dim)==payload.basis_dim && parse(Int,row.state_count)==payload.state_count ||
        error("cache metadata dimensions mismatch")
    row.states_file==basename(state_path) || error("cache metadata states_file mismatch")
    for (name,value,limit) in ((:max_h_residual,diagnostics.max_h_residual,FULL_KK_ABS_H_RESIDUAL_LIMIT_20260905_V1),
            (:max_l2_residual,diagnostics.max_l2_residual,FULL_KK_SYMMETRY_RESIDUAL_LIMIT_20260905_V1),
            (:max_c2_residual,diagnostics.max_c2_residual,FULL_KK_SYMMETRY_RESIDUAL_LIMIT_20260905_V1),
            (:max_state_norm_error,diagnostics.max_state_norm_error,1e-8))
        metadata_value=parse(Float64,getproperty(row,name))
        isfinite(metadata_value) && 0<=metadata_value<=limit &&
            isapprox(metadata_value,value;atol=1e-14,rtol=1e-10) ||
            error("cache metadata $(name) gate/aggregate mismatch")
    end
    return true
end

function full_kk_try_cache_20260905_v1(index, nm, labels, sector, required_ceiling,expected_v0,required_count)
    found = filter(row -> row.labels == labels, index)
    isempty(found) && return nothing
    length(found) == 1 || error("ambiguous cache record")
    row = only(found)
    full_kk_sha256_20260905_v1(row.metadata_path)==row.metadata_sha256 || error("cache metadata hash mismatch")
    compact_metadata=full_kk_csv_20260905_v1(row.metadata_path)
    length(compact_metadata)==1 && :state_count in propertynames(only(compact_metadata)) ||
        error("cache metadata lacks unique state_count")
    if parse(Int,only(compact_metadata).state_count)<required_count
        full_kk_sha256_20260905_v1(row.metadata_path)==row.metadata_sha256 ||
            error("insufficient cache metadata changed while inspected")
        return nothing
    end
    full_kk_sha256_20260905_v1(row.state_path)==row.state_sha256 || error("cache state hash mismatch")
    payload = open(deserialize, row.state_path)
    full_kk_sha256_20260905_v1(row.state_path) == row.state_sha256 ||
        error("cache changed while being loaded")
    diagnostics=full_kk_validate_cache_identity_20260905_v1(
        payload,nm,labels,sector.basis.dim,expected_v0)
    full_kk_validate_cache_metadata_20260905_v1(
        row.metadata_path,row.state_path,payload,labels,diagnostics,expected_v0)
    full_kk_sha256_20260905_v1(row.metadata_path) == row.metadata_sha256 ||
        error("cache metadata changed while being validated")
    length(payload.levels)>=required_count || error("cache metadata/payload state_count mismatch")
    maximum(level.energy for level in payload.levels) > required_ceiling + 1e-8 || return nothing
    levels = full_kk_normalize_levels_20260905_v1(payload)
    return (levels=levels, payload=payload, source="validated_reuse", state_path=row.state_path,
            state_sha256=row.state_sha256, metadata_path=row.metadata_path,
            metadata_sha256=row.metadata_sha256,diagnostics=diagnostics)
end

function full_kk_compute_cache_20260905_v1(opt, workspace, labels, sector, required_ceiling, cache_dir)
    # Oversolve beyond the 72 published states so a symmetry multiplet cut by
    # the eigensolver boundary is still present when resolving exact H
    # degeneracies into simultaneous L2/C2 eigenstates.
    solve_count = min(opt.nstates + 24, sector.basis.dim - 2)
    solve_count >= opt.nstates || error("sector too small for production state window")
    krylov = min(opt.ncv, sector.basis.dim)
    hmat = OpMat(Operator(sector.basis,workspace.h_terms);num_th=opt.num_th,disp_std=false)
    energies, states = GetEigensystem(hmat,solve_count;tol=opt.eig_tol,ncv=krylov,
                                      num_th=opt.num_th,disp_std=false)
    order=sortperm(real.(energies)); energies=real.(energies[order]); states=states[:,order]
    states, preorthogonality_error, postorthogonality_error =
        full_kk_lowdin_orthonormalize_20260905_v1(states)
    l2mat=OpMat(Operator(sector.basis,workspace.l2_terms);num_th=opt.num_th,disp_std=false)
    c2_blocks=Vector{Vector{Int}}()
    for hblock in full_kk_value_blocks_20260905_v1(energies,1e-8)
        length(hblock)==1 && continue
        local_states=states[:,hblock]
        ldecomposition=eigen(Hermitian(adjoint(local_states)*l2mat*local_states))
        states[:,hblock]=local_states*ldecomposition.vectors
        lvalues=real.(ldecomposition.values)
        for relative_block in full_kk_value_blocks_20260905_v1(lvalues,1e-6)
            length(relative_block)==1 && continue
            push!(c2_blocks,collect(hblock)[relative_block])
        end
    end
    l2mat=nothing; GC.gc(true)
    c2mat=OpMat(Operator(sector.basis,workspace.c2_terms);num_th=opt.num_th,disp_std=false)
    for absolute_block in c2_blocks
        cstates=states[:,absolute_block]
        cdecomposition=eigen(Hermitian(adjoint(cstates)*c2mat*cstates))
        states[:,absolute_block]=cstates*cdecomposition.vectors
    end
    energies=[real(states[:,i]'*hmat*states[:,i]) for i in axes(states,2)]
    order=sortperm(energies); energies=energies[order]; states=states[:,order]
    energies=energies[1:opt.nstates]; states=states[:,1:opt.nstates]
    postorthogonality_error=maximum(abs.(adjoint(states)*states-I))
    maximum(energies) > required_ceiling + 1e-8 || error("new cache does not close Delta<=5.5")
    hres=[norm(hmat*states[:,i]-energies[i]*states[:,i]) for i in eachindex(energies)]
    maximum(hres) <= FULL_KK_ABS_H_RESIDUAL_LIMIT_20260905_V1 ||
        error("absolute H residual gate failed: $(maximum(hres))")
    hmat=nothing; GC.gc(true)
    l2mat=OpMat(Operator(sector.basis,workspace.l2_terms);num_th=opt.num_th,disp_std=false)
    l2=[real(states[:,i]'*l2mat*states[:,i]) for i in eachindex(energies)]
    lres=[norm(l2mat*states[:,i]-l2[i]*states[:,i]) for i in eachindex(energies)]
    l2mat=nothing; GC.gc(true)
    c2=[real(states[:,i]'*c2mat*states[:,i]) for i in eachindex(energies)]
    cres=[norm(c2mat*states[:,i]-c2[i]*states[:,i]) for i in eachindex(energies)]
    c2mat=nothing; GC.gc(true)
    levels=[(state_index=i,operator_id="$(sector.tag)_k$i",energy=energies[i],
        ell=spin_from_l2(l2[i]),l2=l2[i],c2=c2[i],h_residual=hres[i],
        l2_residual=lres[i],c2_residual=cres[i],state=copy(states[:,i])) for i in eachindex(energies)]
    normerrors=[abs(norm(states[:,i])-1) for i in eachindex(energies)]
    maximum(lres)<=FULL_KK_SYMMETRY_RESIDUAL_LIMIT_20260905_V1 ||
        error("L2 residual gate failed: $(maximum(lres))")
    maximum(cres)<=FULL_KK_SYMMETRY_RESIDUAL_LIMIT_20260905_V1 ||
        error("C2 residual gate failed: $(maximum(cres))")
    payload=(schema_version=1,model_id=FULL_KK_MODEL_20260905_V1,cache_kind="zero_generalized",
        nm=opt.nm,nf=4,ne=2 * opt.nm,u0=workspace.spec.u0,v0=workspace.spec.v0,sector=NamedTuple{
        (:particle_hole,:cartan_x1,:cartan_x2,:exchange_x,:rotation_y)}(labels),
        basis_dim=sector.basis.dim,state_count=length(levels),eigensolver_state_count=solve_count,
        eig_tol=opt.eig_tol,ncv=krylov,
        required_energy_ceiling=required_ceiling,max_h_residual=maximum(hres),
        max_l2_residual=maximum(lres),max_c2_residual=maximum(cres),
        max_state_norm_error=maximum(normerrors),
        preorthogonality_error=preorthogonality_error,
        postorthogonality_error=postorthogonality_error,levels=levels)
    stem=replace(sector.tag,'-'=>"m",'+'=>"p")
    state_path=joinpath(cache_dir,"$(stem)_states.jls")
    full_kk_atomic_20260905_v1(state_path) do io; serialize(io,payload); end
    metadata_path=joinpath(cache_dir,"$(stem)_metadata.csv")
    full_kk_write_rows_20260905_v1(metadata_path,[(schema_version=1,model_id=FULL_KK_MODEL_20260905_V1,
        nm=opt.nm,nf=4,ne=2*opt.nm,cache_kind="zero_generalized",u0=workspace.spec.u0,
        v0=workspace.spec.v0,particle_hole=labels[1],cartan_x1=labels[2],cartan_x2=labels[3],
        exchange_x=labels[4],rotation_y=labels[5],basis_dim=sector.basis.dim,
        state_count=length(levels),required_energy_ceiling=required_ceiling,
        max_energy=maximum(energies),max_h_residual=maximum(hres),max_l2_residual=maximum(lres),
        max_c2_residual=maximum(cres),max_state_norm_error=maximum(normerrors),
        preorthogonality_error=preorthogonality_error,
        postorthogonality_error=postorthogonality_error,states_file=basename(state_path))])
    diagnostics=full_kk_validate_cache_identity_20260905_v1(
        payload,opt.nm,labels,sector.basis.dim,workspace.spec.v0)
    full_kk_validate_cache_metadata_20260905_v1(
        metadata_path,state_path,payload,labels,diagnostics,workspace.spec.v0)
    return (levels=full_kk_normalize_levels_20260905_v1(payload),payload=payload,
        source="new_immutable_cache",state_path=state_path,state_sha256=full_kk_sha256_20260905_v1(state_path),
        metadata_path=metadata_path,metadata_sha256=full_kk_sha256_20260905_v1(metadata_path),
        diagnostics=diagnostics)
end

function full_kk_spin_analysis_20260905_v1(operator,source_levels,target_levels,spin,c2;
        channel,queue_energy_ceiling,window_count=nothing,allow_empty_source=false)
    source_pool=window_count===nothing ? source_levels : source_levels[1:min(window_count,length(source_levels))]
    target_pool=window_count===nothing ? target_levels : target_levels[1:min(window_count,length(target_levels))]
    source_ceiling=maximum(row.energy for row in source_pool)
    target_ceiling=maximum(row.energy for row in target_pool)
    analysis_ceiling=min(source_ceiling,target_ceiling)-1e-8
    sources=sort(filter(row -> row.ell==spin && near(row.c2,c2) &&
                        row.energy<=queue_energy_ceiling+2e-7 && row.energy<analysis_ceiling,
                        source_pool);by=row->row.energy)
    target_spins=filter(value->value>=0,(spin-1,spin+1))
    targets=sort(filter(row -> row.ell in target_spins && near(row.c2,c2) &&
                       row.energy<analysis_ceiling,target_pool);by=row->row.energy)
    k2=zeros(ComplexF64,length(sources),length(sources)); target_counts=String[]
    if isempty(sources)
        allow_empty_source || error("$channel: no source states below common cutoff")
        for target_spin in target_spins
            push!(target_counts,"$(target_spin):$(count(row->row.ell==target_spin,targets))")
        end
        diagnostics=(source_state_count=0,target_state_count=length(targets),
            target_spin_counts=join(target_counts,';'),operator_nnz=operator.nel,
            source_queue_closure_margin=source_ceiling-queue_energy_ceiling,
            target_queue_closure_margin=target_ceiling-queue_energy_ceiling,
            threshold_count_t0p10=0,threshold_count_t0p25=0,threshold_count_t0p50=0,
            threshold_gap_t0p25=Inf,hermiticity_error=0.0)
        return NamedTuple[],NamedTuple[],diagnostics
    end
    for target_spin in target_spins
        selected=filter(row->row.ell==target_spin,targets)
        push!(target_counts,"$(target_spin):$(length(selected))")
        isempty(selected) && continue
        lambda=Matrix{ComplexF64}(undef,length(selected),length(sources))
        for j in eachindex(sources)
            image=operator*sources[j].state
            for i in eachindex(selected)
                element=selected[i].state'*image
                lambda[i,j]=selected[i].energy<sources[j].energy-1e-10 ? element : 0
            end
        end
        k2 .+= full_kk_we_weight_20260905_v1(spin,target_spin).*(lambda'*lambda)
    end
    spin == 4 && any(isempty(filter(row->row.ell==target_spin,targets)) for target_spin in (3,5)) &&
        error("$channel: spin-4 analysis requires simultaneous nonempty spin-3 and spin-5 targets")
    hermiticity_error=norm(k2-k2')/max(norm(k2),eps())
    hermiticity_error<=FULL_KK_HERMITICITY_LIMIT_20260905_V1 ||
        error("$channel: K2 Hermiticity gate failed before diagonalization")
    decomposition=eigen(Hermitian((k2+k2')/2)); order=sortperm(real.(decomposition.values))
    values=real.(decomposition.values[order]); vectors=decomposition.vectors[:,order]
    all(isfinite,values) && minimum(values;init=0.0)>=-1e-10 ||
        error("$channel: raw K2 spectrum fails positivity before any numerical clamping")
    hdiag=Diagonal([row.energy for row in sources]); mode_rows=NamedTuple[]
    for mode in eachindex(values)
        coefficient=copy(vectors[:,mode])
        pivot=argmax(abs2.(coefficient)); coefficient .*= exp(-im*angle(coefficient[pivot]))
        real(coefficient[pivot]) < 0 && (coefficient .*= -1)
        energy=real(coefficient'*hdiag*coefficient)
        energy2=real(coefficient'*hdiag*hdiag*coefficient)
        push!(mode_rows,(model_id=FULL_KK_MODEL_20260905_V1,nm=0,channel_id=channel,
            spin=spin,c2=c2,mode_index=mode,k2=values[mode],energy=energy,
            energy_variance=max(energy2-energy^2,0.0),dominant_raw_index=argmax(abs2.(coefficient)),
            dominant_raw_weight=maximum(abs2.(coefficient)),
            raw_state_indices=join((row.state_index for row in sources),';'),
            coefficient_real=join(real.(coefficient),';'),coefficient_imag=join(imag.(coefficient),';'),
            raw_mixing=join(abs2.(coefficient),';')))
    end
    raw_rows=NamedTuple[]
    for i in eachindex(sources)
        weights=[sum((abs2(vectors[i,j]) for j in eachindex(values) if values[j]<=threshold);init=0.0)
                 for threshold in FULL_KK_THRESHOLDS_20260905_V1]
        nearest=argmax(abs2.(vectors[i,:]))
        raw_k2=real(k2[i,i]); raw_k2>=-1e-10 || error("$channel: negative raw K2 diagonal")
        push!(raw_rows,(model_id=FULL_KK_MODEL_20260905_V1,nm=0,channel_id=channel,
            spin=spin,c2=c2,raw_index=i,raw_state_index=sources[i].state_index,energy=sources[i].energy,
            raw_k2_expectation=raw_k2,primary_weight_t0p10=weights[1],
            primary_weight_t0p25=weights[2],primary_weight_t0p50=weights[3],nearest_mode=nearest,
            nearest_mode_k2=values[nearest],nearest_mode_weight=abs2(vectors[i,nearest])))
    end
    counts=ntuple(i->count(value->value<=FULL_KK_THRESHOLDS_20260905_V1[i],values),3)
    lower=isempty(filter(value->value<=0.25,values)) ? 0.0 : maximum(filter(value->value<=0.25,values))
    upper=isempty(filter(value->value>0.25,values)) ? Inf : minimum(filter(value->value>0.25,values))
    diagnostics=(source_state_count=length(sources),target_state_count=length(targets),
        target_spin_counts=join(target_counts,';'),operator_nnz=operator.nel,
        source_queue_closure_margin=source_ceiling-queue_energy_ceiling,
        target_queue_closure_margin=target_ceiling-queue_energy_ceiling,
        threshold_count_t0p10=counts[1],threshold_count_t0p25=counts[2],
        threshold_count_t0p50=counts[3],threshold_gap_t0p25=upper-lower,
        hermiticity_error=hermiticity_error)
    return mode_rows,raw_rows,diagnostics
end

function full_kk_run_20260905_v1(opt)
    FuzzifiED.NumThreads=opt.num_th
    all(we_norm_weight(spin,target)==full_kk_we_weight_20260905_v1(spin,target)
        for spin in 0:4 for target in filter(value -> value >= 0,(spin-1,spin+1))) ||
        error("Wigner--Eckart convention mismatch")
    generator=validated_generator(opt.nm,opt.generator_dir)
    generator.spec.u0 == 1.0 && generator.spec.v0 == -TUNED_V_OVER_U[opt.nm] ||
        error("generator Hamiltonian is not the registered same-N DQCP tuning")
    # Construct only operator terms.  build_workspace also materializes the
    # unrelated weight-(1,1) OPE configuration space and is intentionally not
    # used by this zero-weight full-spectrum run.
    workspace=(spec=generator.spec,h_terms=SimplifyTerms(
        GetDenIntTerms(opt.nm,4,[generator.spec.u0])+
        GetPairIntTerms(opt.nm,4,[generator.spec.v0],generator.spec.omega)),
        l2_terms=GetL2Terms(opt.nm,4),c2_terms=GetC2Terms(opt.nm,4,:Sp))
    ceiling=opt.e0+opt.delta_max/generator.alpha
    plan=filter(row -> row.shard_id == opt.shard_id && row.execution_mode == "compute_gap",
                full_kk_csv_20260905_v1(opt.plan))
    all(row -> row.schema_version==FULL_KK_PLAN_SCHEMA_20260905_V1 &&
        row.model_id==FULL_KK_MODEL_20260905_V1 && parse(Int,row.nm)==opt.nm, plan) ||
        error("plan identity mismatch")
    index=full_kk_cache_index_20260905_v1(opt.cache_index,opt.nm)
    cache_dir=joinpath(opt.outdir,"cache"); mkdir(cache_dir)
    shard_rows=filter(row -> row.shard_id == opt.shard_id,full_kk_csv_20260905_v1(opt.shard_plan))
    length(shard_rows)==1 || error("shard plan identity missing or duplicated")
    shard_row=only(shard_rows)
    shard_row.schema_version==FULL_KK_PLAN_SCHEMA_20260905_V1 &&
        parse(Int,shard_row.nm)==opt.nm || error("shard plan identity mismatch")
    base=(parse(Int,shard_row.particle_hole),parse(Int,shard_row.cartan_x1),
          parse(Int,shard_row.cartan_x2),parse(Int,shard_row.exchange_x))
    all(row -> (parse(Int,row.particle_hole),parse(Int,row.cartan_x1),parse(Int,row.cartan_x2),
                       parse(Int,row.exchange_x))==base, plan) || error("mixed sector pair shard")
    loaded=Dict{Int,Any}(); provenance=NamedTuple[]
    qnf=dqcp_qnf(opt.nm)
    cfs=Confs(4 * opt.nm,[2 * opt.nm,0,0,0],dqcp_qnd(opt.nm))
    for ry in (-1,1)
        labels=(base...,ry); sector=full_kk_make_sector_20260905_v1(labels,cfs,qnf)
        item=full_kk_try_cache_20260905_v1(
            index,opt.nm,labels,sector,ceiling,workspace.spec.v0,opt.nstates)
        item===nothing && (item=full_kk_compute_cache_20260905_v1(opt,workspace,labels,sector,ceiling,cache_dir))
        loaded[ry]=(sector=sector,levels=item.levels)
        push!(provenance,(schema_version=FULL_KK_SCHEMA_20260905_V1,model_id=FULL_KK_MODEL_20260905_V1,
            nm=opt.nm,shard_id=opt.shard_id,particle_hole=labels[1],cartan_x1=labels[2],
            cartan_x2=labels[3],exchange_x=labels[4],rotation_y=labels[5],source=item.source,
            state_path=item.state_path,state_sha256=item.state_sha256,metadata_path=item.metadata_path,
            metadata_sha256=item.metadata_sha256,state_count=length(item.levels),
            basis_dimension=sector.basis.dim,max_energy=maximum(level.energy for level in item.levels),
            max_h_residual=item.diagnostics.max_h_residual,
            max_l2_residual=item.diagnostics.max_l2_residual,
            max_c2_residual=item.diagnostics.max_c2_residual,
            max_state_norm_error=item.diagnostics.max_state_norm_error,
            state_orthogonality_error=item.diagnostics.orthogonality_error))
    end
    if opt.stage == "cache-only"
        sector_rows=NamedTuple[]
        for ry in (-1,1)
            labels=(base...,ry)
            for level in loaded[ry].levels
                push!(sector_rows,(schema_version=FULL_KK_SCHEMA_20260905_V1,
                    model_id=FULL_KK_MODEL_20260905_V1,nm=opt.nm,shard_id=opt.shard_id,
                    state_index=level.state_index,energy=level.energy,l2=level.l2,ell=level.ell,
                    c2=level.c2,so5_rep="C2=$(round(level.c2;digits=8))",
                    particle_hole=labels[1],cartan_x1=labels[2],cartan_x2=labels[3],
                    exchange_x=labels[4],rotation_y=labels[5],
                    basis_dimension=loaded[ry].sector.basis.dim,h_residual=level.h_residual,
                    l2_residual=level.l2_residual,c2_residual=level.c2_residual))
            end
        end
        full_kk_write_rows_20260905_v1(joinpath(opt.outdir,"cache_provenance.csv"),provenance)
        full_kk_write_rows_20260905_v1(joinpath(opt.outdir,"sector_levels.csv"),sector_rows)
        full_kk_write_rows_20260905_v1(joinpath(opt.outdir,"run_provenance.csv"),[ (
            schema_version=FULL_KK_SCHEMA_20260905_V1,model_id=FULL_KK_MODEL_20260905_V1,nm=opt.nm,
            shard_id=opt.shard_id,stage=opt.stage,plan_path=opt.plan,
            plan_sha256=full_kk_sha256_20260905_v1(opt.plan),shard_plan_path=opt.shard_plan,
            shard_plan_sha256=full_kk_sha256_20260905_v1(opt.shard_plan),generator_dir=opt.generator_dir,
            cache_index=opt.cache_index,deployment_manifest_path=opt.deployment_manifest,
            generator_summary_sha256=full_kk_sha256_20260905_v1(joinpath(opt.generator_dir,"summary.csv")),
            generator_coefficients_sha256=full_kk_sha256_20260905_v1(joinpath(opt.generator_dir,"generator_coefficients.csv")),
            cache_index_sha256=opt.cache_index=="none" ? "none" : full_kk_sha256_20260905_v1(opt.cache_index),
            deployment_manifest_sha256=full_kk_sha256_20260905_v1(opt.deployment_manifest),
            delta_max=opt.delta_max,e0=opt.e0,energy_ceiling=ceiling,nstates=opt.nstates,ncv=opt.ncv,
            num_th=opt.num_th,status="COMPUTED_PENDING_EXTERNAL_VALIDATION") ])
        return provenance
    end
    modes=NamedTuple[]; raw=NamedTuple[]; diagnostics=NamedTuple[]
    for source_ry in (-1,1)
      selected_rows=filter(row->parse(Int,row.rotation_y)==source_ry,plan)
      isempty(selected_rows) && continue
      source=loaded[source_ry]; target=loaded[-source_ry]
      operator=OpMat(Operator(source.sector.basis,target.sector.basis,generator.terms;red_q=1);
                     num_th=opt.num_th,disp_std=false)
      for row in selected_rows
        spin=parse(Int,row.spin); c2=parse(Float64,row.c2)
        m,r,d=full_kk_spin_analysis_20260905_v1(operator,source.levels,target.levels,spin,c2;
            channel=row.channel_id,queue_energy_ceiling=ceiling)
        _,r50,d50=full_kk_spin_analysis_20260905_v1(operator,source.levels,target.levels,spin,c2;
            channel=row.channel_id,queue_energy_ceiling=ceiling,window_count=50,allow_empty_source=true)
        full_kk_check_thresholds_20260905_v1([x.k2 for x in m],
            (d.threshold_count_t0p10,d.threshold_count_t0p25,d.threshold_count_t0p50))
        d.hermiticity_error <= FULL_KK_HERMITICITY_LIMIT_20260905_V1 || error("Hermiticity gate failed")
        cutoff_closed=d.source_queue_closure_margin>0 && d.target_queue_closure_margin>0
        cutoff_closed || error("finite Delta<=5.5 window is not closed")
        d.source_state_count == parse(Int,row.target_level_count) ||
            error("planned physical levels and source cache rows are not one-to-one")
        append!(modes,[merge(x,(nm=opt.nm,shard_id=opt.shard_id)) for x in m])
        nested=Dict(x.raw_state_index=>x for x in r50)
        nested_differences=Float64[]; nested_missing=0
        for x in r
            weights=(x.primary_weight_t0p10,x.primary_weight_t0p25,x.primary_weight_t0p50)
            evidence=full_kk_evidence_20260905_v1(weights,x.raw_k2_expectation,
                (d.threshold_count_t0p10,d.threshold_count_t0p25,d.threshold_count_t0p50);
                cutoff_closed=cutoff_closed,hermiticity_error=d.hermiticity_error)
            nested_row=get(nested,x.raw_state_index,nothing)
            nested_weights=nested_row===nothing ? ("","","") :
                (nested_row.primary_weight_t0p10,nested_row.primary_weight_t0p25,nested_row.primary_weight_t0p50)
            nested_row===nothing && (nested_missing+=1)
            nested_difference=nested_row===nothing ? "" : maximum(abs.(collect(weights).-collect(nested_weights)))
            nested_row===nothing || push!(nested_differences,nested_difference)
            eigensolver_sensitive=nested_row===nothing || nested_difference>0.1
            final_classification=eigensolver_sensitive ? "K_eigensolver_cutoff_sensitive_or_mixed" : evidence.classification
            push!(raw,merge(x,(nm=opt.nm,shard_id=opt.shard_id,
                primary_weight_t0p10_w50=nested_weights[1],primary_weight_t0p25_w50=nested_weights[2],
                primary_weight_t0p50_w50=nested_weights[3],nested50_available=nested_row!==nothing,
                nested_weight_max_difference=nested_difference,
                classification=final_classification,confidence=eigensolver_sensitive ? "low" : evidence.confidence,
                threshold_sensitive=evidence.cutoff_sensitive,
                eigensolver_cutoff_sensitive=eigensolver_sensitive,
                cutoff_sensitive=evidence.cutoff_sensitive || eigensolver_sensitive)))
        end
        push!(diagnostics,(schema_version=FULL_KK_SCHEMA_20260905_V1,model_id=FULL_KK_MODEL_20260905_V1,
            nm=opt.nm,shard_id=opt.shard_id,channel_id=row.channel_id,so5_rep=row.so5_rep,
            spin=spin,parity=row.parity,c2=c2,particle_hole=parse(Int,row.particle_hole),
            cartan_x1=parse(Int,row.cartan_x1),cartan_x2=parse(Int,row.cartan_x2),
            exchange_x=parse(Int,row.exchange_x),source_ry=source_ry,target_ry=-source_ry,
            source_state_count=d.source_state_count,target_state_count=d.target_state_count,
            target_spin_counts=d.target_spin_counts,operator_nnz=d.operator_nnz,
            source_queue_closure_margin=d.source_queue_closure_margin,
            target_queue_closure_margin=d.target_queue_closure_margin,
            threshold_count_t0p10=d.threshold_count_t0p10,threshold_count_t0p25=d.threshold_count_t0p25,
            threshold_count_t0p50=d.threshold_count_t0p50,threshold_gap_t0p25=d.threshold_gap_t0p25,
            nested50_source_state_count=d50.source_state_count,nested50_target_state_count=d50.target_state_count,
            nested50_missing_source_count=nested_missing,
            nested50_max_projector_weight_difference=maximum(nested_differences;init=0.0),
            threshold_sensitive=any(x->x.threshold_sensitive,raw[end-length(r)+1:end]),
            eigensolver_cutoff_sensitive=any(x->x.eigensolver_cutoff_sensitive,raw[end-length(r)+1:end]),
            hermiticity_error=d.hermiticity_error,cutoff_closed=cutoff_closed,status="PASS"))
      end
      operator=nothing; GC.gc(true)
    end
    if isempty(plan)
        full_kk_atomic_20260905_v1(joinpath(opt.outdir,"EMPTY_SCIENTIFIC_SHARD")) do io
            println(io,"validated cache-only pair: no Delta<=5.5 spin0-4 source channel")
        end
    else
        full_kk_write_rows_20260905_v1(joinpath(opt.outdir,"k2_modes.csv"),modes)
        full_kk_write_rows_20260905_v1(joinpath(opt.outdir,"raw_level_metrics.csv"),raw)
        full_kk_write_rows_20260905_v1(joinpath(opt.outdir,"channel_diagnostics.csv"),diagnostics)
    end
    full_kk_write_rows_20260905_v1(joinpath(opt.outdir,"cache_provenance.csv"),provenance)
    full_kk_write_rows_20260905_v1(joinpath(opt.outdir,"run_provenance.csv"),[(
        schema_version=FULL_KK_SCHEMA_20260905_V1,model_id=FULL_KK_MODEL_20260905_V1,nm=opt.nm,
        shard_id=opt.shard_id,plan_path=opt.plan,plan_sha256=full_kk_sha256_20260905_v1(opt.plan),
        shard_plan_path=opt.shard_plan,shard_plan_sha256=full_kk_sha256_20260905_v1(opt.shard_plan),
        generator_dir=opt.generator_dir,cache_index=opt.cache_index,
        generator_summary_sha256=full_kk_sha256_20260905_v1(joinpath(opt.generator_dir,"summary.csv")),
        generator_coefficients_sha256=full_kk_sha256_20260905_v1(joinpath(opt.generator_dir,"generator_coefficients.csv")),
        cache_index_sha256=opt.cache_index=="none" ? "none" : full_kk_sha256_20260905_v1(opt.cache_index),
        deployment_manifest_path=opt.deployment_manifest,
        deployment_manifest_sha256=full_kk_sha256_20260905_v1(opt.deployment_manifest),
        delta_max=opt.delta_max,e0=opt.e0,energy_ceiling=ceiling,nstates=opt.nstates,ncv=opt.ncv,
        num_th=opt.num_th,status="COMPUTED_PENDING_EXTERNAL_VALIDATION")])
    return diagnostics
end

full_kk_main_20260905_v1(args=ARGS)=full_kk_run_20260905_v1(full_kk_cli_20260905_v1(args))
abspath(PROGRAM_FILE)==abspath(@__FILE__) && full_kk_main_20260905_v1()
