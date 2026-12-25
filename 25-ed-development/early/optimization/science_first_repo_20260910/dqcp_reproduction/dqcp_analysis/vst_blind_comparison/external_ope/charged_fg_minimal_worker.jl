#!/usr/bin/env julia
"""Minimal target-blind endpoint cache/K†K producer for N6--N9.

The zero-weight 0/S/stress/G legs are *reused* from the registered
full-spectrum KK pair01_02/pair07_08 caches.  This worker computes only the
missing charged F(1/2) or V/phi(7/8) source and Ry-flipped K target, then
emits full state payloads plus signed complex K2 coefficients.  Phi00 is a
hash-bound v7 pair13 reuse and is never diagonalized here.  No eigensolver
state is chosen by a CFT target: roles are fixed `(ell,C2,energy ordinal)`
inside their SO(5) sector before K2 diagonalization.
"""
# Local development keeps a relative fallback; cluster-example deployment binds an
# audited project checkout through DQCP_PROJECT_ROOT.
const DQCP_SOURCE_ROOT=get(ENV,"DQCP_SOURCE_ROOT",get(ENV,"DQCP_PROJECT_ROOT",normpath(joinpath(@__DIR__,"..","..",".."))))
const KPROJ_SOURCE=joinpath(DQCP_SOURCE_ROOT,"dqcp_k_projection","dqcp_k_projection.jl")
isfile(KPROJ_SOURCE) || error("missing dqcp_k_projection source under DQCP_SOURCE_ROOT")
include(KPROJ_SOURCE)
using Serialization, TOML, SHA, Printf, Sockets

function cli(args)
    length(args)==4 || error("usage: charged_fg_minimal_worker.jl --manifest FILE --outdir NEW")
    d=Dict(args[i]=>args[i+1] for i in 1:2:length(args)); haskey(d,"--manifest") && haskey(d,"--outdir") || error("bad CLI")
    (manifest=abspath(d["--manifest"]),outdir=abspath(d["--outdir"]))
end
function atomic(path,value)
    ispath(path) && error("create-only path exists: $path"); mkpath(dirname(path)); tmp,io=mktemp(dirname(path);cleanup=false)
    try serialize(io,value); close(io); mv(tmp,path;force=false) catch; isopen(io)&&close(io); ispath(tmp)&&rm(tmp;force=true); rethrow() end
end
function csv(path,rows)
    ispath(path)&&error("create-only path exists: $path"); isempty(rows)&&error("empty output")
    open(path,"w") do io; names=propertynames(first(rows)); println(io,join(names,',')); for r in rows; println(io,join((getproperty(r,n) for n in names),',')); end end
end
function identity_provenance(path,m,manifest_path,solver)
    deployment=m["deployment"]
    row=(protocol_id=String(m["protocol_id"]),nm=Int(m["nm"]),endpoint_pair=String(m["endpoint_pair"]),
         source_commit=String(m["source_commit"]),source_tree_sha256=String(m["source_tree_sha256"]),
         operator_contract_sha256=String(m["operator_contract_sha256"]),generator_contract_sha256=String(m["generator_contract_sha256"]),
         manifest_sha256=bytes2hex(sha256(read(manifest_path))),result_root=String(m["result_root"]),
         runtime_project_root=String(deployment["runtime_project_root"]),source_root=String(deployment["source_root"]),
         project_toml_sha256=String(deployment["project_toml_sha256"]),project_manifest_sha256=String(deployment["project_manifest_sha256"]),
         kproj_source_sha256=String(deployment["kproj_source_sha256"]),worker_sha256=bytes2hex(sha256(read(@__FILE__))),
         solver_threads=Int(solver["threads"]),julia_threads=Threads.nthreads(),julia_version=string(VERSION),
         fuzzified_version=string(Base.pkgversion(FuzzifiED)),hostname=gethostname(),
         slurm_job_id=get(ENV,"SLURM_JOB_ID","unknown"),producer_pid=getpid())
    csv(path,[row])
end
function csv_rows(path)
    lines=readlines(path); length(lines)>=2 || error("empty CSV: $path")
    names=Symbol.(split(first(lines),','))
    return [NamedTuple{Tuple(names)}(Tuple(split(line,',';keepempty=true))) for line in lines[2:end] if !isempty(line)]
end
function labels(nm,role,states)
    [(operator_id="nm$(nm)_$(role)_$(i)",state_index=i,energy=x.energy,ell=x.ell,l2=x.l2,c2=x.c2,h_residual=x.h_residual,l2_residual=x.l2_residual,c2_residual=x.c2_residual,state=copy(x.state)) for (i,x) in enumerate(states)]
end
function modes(nm,channel,projection)
    [begin c=ComplexF64.(m.coefficients); pivot=argmax(abs2.(c)); c .*= exp(-im*angle(c[pivot])); real(c[pivot])<0 && (c .*= -1)
     (nm=nm,channel_id=channel,mode_index=m.index,k2=m.k2,energy=m.energy,energy_variance=m.energy_variance,
      raw_state_indices=join((x.index for x in projection.scalar_levels),';'),coefficient_real=join(real.(c),';'),coefficient_imag=join(imag.(c),';')) end for m in projection.projected]
end
function frozen_inputs(m)
    get(m,"protocol_id","")=="dqcp-vst-blind-comparison/v1" || error("wrong protocol")
    get(m,"model_id","")=="so5_dqcp_sp4_half_filled" || error("wrong model")
    nm=Int(m["nm"]); nm in 6:9 || error("unregistered charged producer N")
    get(m,"endpoint_pair","") in ("F_01_02","V_07_08") || error("endpoint_pair must be F_01_02 or V_07_08; phi00 is v7 cache reuse")
    get(m,"u0",nothing)==1.0 && get(m,"v0",nothing)==-TUNED_V_OVER_U[nm] || error("manifest coupling mismatch")
    needed=("source_commit","source_tree_sha256","source_tree_manifest","operator_contract_sha256","result_root","solver","generator_contract_sha256","generator","deployment")
    for key in needed
        haskey(m,key) || error("manifest lacks frozen $key")
    end
    digest_keys=("source_tree_sha256","operator_contract_sha256","generator_contract_sha256")
    all(key->occursin(r"^[0-9a-f]{64}$",String(m[key])),digest_keys) || error("malformed source/operator/generator digest")
    occursin(r"^[0-9a-f]{40}$",String(m["source_commit"])) || error("source commit must be full lowercase git hash")
    tree=String(m["source_tree_manifest"]); isfile(tree) || error("missing source-tree manifest")
    bytes2hex(sha256(read(tree)))==lowercase(String(m["source_tree_sha256"])) || error("source-tree digest mismatch")
    bytes2hex(sha256(read(@__FILE__)))==lowercase(String(m["operator_contract_sha256"])) || error("executing worker differs from operator contract")
    deployment=m["deployment"]
    Set(keys(deployment))==Set(["runtime_project_root","source_root","project_toml_sha256","project_manifest_sha256","kproj_source_sha256"]) || error("deployment contract mismatch")
    abspath(String(deployment["source_root"]))==abspath(DQCP_SOURCE_ROOT) || error("deployment/source-root mismatch")
    abspath(joinpath(String(deployment["source_root"]),"dqcp_k_projection","dqcp_k_projection.jl"))==abspath(KPROJ_SOURCE) || error("deployment/K-projection path mismatch")
    for key in ("project_toml_sha256","project_manifest_sha256","kproj_source_sha256")
        occursin(r"^[0-9a-f]{64}$",String(deployment[key])) || error("malformed deployment digest $key")
    end
    runtime=abspath(String(deployment["runtime_project_root"])); project_toml=joinpath(runtime,"Project.toml"); project_manifest=joinpath(runtime,"Manifest.toml")
    isfile(project_toml) && isfile(project_manifest) || error("missing frozen Julia runtime files")
    bytes2hex(sha256(read(project_toml)))==lowercase(String(deployment["project_toml_sha256"])) || error("Project.toml digest mismatch")
    bytes2hex(sha256(read(project_manifest)))==lowercase(String(deployment["project_manifest_sha256"])) || error("Manifest.toml digest mismatch")
    bytes2hex(sha256(read(KPROJ_SOURCE)))==lowercase(String(deployment["kproj_source_sha256"])) || error("K-projection source digest mismatch")
    solver=m["solver"]; Set(keys(solver))==Set(["source_nstates","target_nstates","nested_target_nstates","eig_tol","ncv","threads"]) || error("solver must freeze source/target/nested/eig_tol/ncv/threads exactly")
    Int(solver["source_nstates"])>0 && Int(solver["target_nstates"])>Int(solver["nested_target_nstates"])>0 && Int(solver["ncv"])>0 && Int(solver["threads"])>0 && Float64(solver["eig_tol"])>0 || error("invalid frozen solver values")
    g=m["generator"]; Set(keys(g))==Set(["component_names","coefficients","thresholds","source_csv","source_csv_sha256","source_summary_csv","source_summary_csv_sha256","candidate_definition_sha256","alpha","calibration_semantics","source_gates"]) || error("generator contract mismatch")
    names=String.(g["component_names"]); coeff=Float64.(g["coefficients"])
    names==["density_squared","symplectic_pair_squared"] || error("minimal charged cache permits exactly the two registered K components")
    length(coeff)==length(names) && all(isfinite,coeff) || error("invalid frozen generator coefficients")
    Float64.(g["thresholds"])==[0.2,0.25,0.3] || error("unfrozen K thresholds")
    source=String(g["source_csv"]); isfile(source) || error("missing frozen generator source CSV")
    bytes2hex(sha256(read(source)))==lowercase(String(g["source_csv_sha256"])) || error("generator source CSV hash mismatch")
    summary=String(g["source_summary_csv"]); isfile(summary) || error("missing frozen generator summary CSV")
    bytes2hex(sha256(read(summary)))==lowercase(String(g["source_summary_csv_sha256"])) || error("generator summary CSV hash mismatch")
    occursin(r"^[0-9a-f]{64}$",String(g["candidate_definition_sha256"])) || error("candidate-definition digest malformed")
    isfinite(Float64(g["alpha"])) && Float64(g["alpha"])>0 || error("generator alpha invalid")
    String(g["calibration_semantics"])=="fixed_source_csv_coefficients; target-blind" || error("generator calibration semantics changed")
    h=g["source_gates"]; Set(keys(h))==Set(["accepted","gram_rank","gram_condition_max","phi_fidelity_min","tensor_fidelity_min","vacuum_leakage_max","solver_identity_sha256"]) || error("generator source-gate schema mismatch")
    h["accepted"]===true && Int(h["gram_rank"])>=2 && Float64(h["gram_condition_max"])>0 && Float64(h["phi_fidelity_min"])>0 && Float64(h["tensor_fidelity_min"])>0 && Float64(h["vacuum_leakage_max"])>=0 || error("invalid generator source gates")
    occursin(r"^[0-9a-f]{64}$",String(h["solver_identity_sha256"])) || error("source solver digest malformed")
    grows=csv_rows(source); length(grows)==2 || error("generator coefficient CSV must contain exactly two rows")
    String.([x.candidate_name for x in grows])==names || error("generator coefficient names changed")
    maximum(abs.(parse.(Float64,[x.fitted_coefficient for x in grows]).-coeff))<=1e-12 || error("generator coefficients differ from hash-bound CSV")
    srows=csv_rows(summary); length(srows)==1 || error("generator summary must contain exactly one row")
    s=only(srows); parse(Int,s.nm)==nm || error("generator summary N mismatch")
    generator_identity="coefficients=$(join([x.fitted_coefficient for x in grows],','));source=$(lowercase(String(g["source_csv_sha256"])));summary=$(lowercase(String(g["source_summary_csv_sha256"])));candidate=$(lowercase(String(g["candidate_definition_sha256"])));alpha=$(s.alpha_current)"
    bytes2hex(sha256(generator_identity))==lowercase(String(m["generator_contract_sha256"])) || error("generator contract digest mismatch")
    lowercase(String(s.generator_fit_accepted))=="true" && lowercase(String(s.generator_holdout_gate))=="true" &&
        lowercase(String(s.generator_nonregression_gate))=="true" && lowercase(String(s.generator_condition_gate))=="true" || error("generator source gates not accepted")
    parse(Int,s.generator_fit_rank)>=Int(h["gram_rank"]) || error("generator rank regressed")
    parse(Float64,s.generator_fit_condition)<=Float64(h["gram_condition_max"]) || error("generator condition gate failed")
    parse(Float64,s.fidelity_phi_improved)>=Float64(h["phi_fidelity_min"]) || error("generator phi holdout failed")
    parse(Float64,s.fidelity_t_improved)>=Float64(h["tensor_fidelity_min"]) || error("generator tensor holdout failed")
    parse(Float64,s.vacuum_leakage_selected)<=Float64(h["vacuum_leakage_max"]) || error("generator vacuum leakage failed")
    abs(parse(Float64,s.alpha_current)-Float64(g["alpha"]))<=1e-12 || error("generator alpha differs from summary")
    return solver,coeff,g
end
function endpoint_spec(m,w)
    pair=String(m["endpoint_pair"])
    pair=="F_01_02" && return (name="F",source=w.sectors.tensor_source,target=w.sectors.tensor_target,c2=5.0,cache_source="F_source_states.jls",cache_target="F_target_states.jls")
    pair=="V_07_08" && return (name="V",source=w.sectors.phi_source,target=w.sectors.phi_target,c2=2.0,cache_source="V_source_states.jls",cache_target="V_target_states.jls")
end
function receipt(stage)
    names=sort(filter(x->isfile(joinpath(stage,x)),readdir(stage)))
    open(joinpath(stage,"SHA256SUMS"),"w") do io
        for name in names; println(io,"$name,$(bytes2hex(sha256(read(joinpath(stage,name)))))"); end
    end
    write(joinpath(stage,"SHARD_READY"),"PASS\n")
end
function proc_kb(label)
    path="/proc/self/status"; isfile(path) || return missing
    rows=filter(x->startswith(x,label*":"),readlines(path))
    isempty(rows) && return missing; length(rows)==1 || error("ambiguous /proc status field $label")
    row=only(rows)
    parse(Int,split(strip(row),r"\s+")[2])
end
function produce(m,outdir,manifest_path)
    nm=Int(m["nm"]); nm in 6:9 || error("this producer is N6--N9 only")
    solver,coeff,generator=frozen_inputs(m)
    threads=Int(solver["threads"]); FuzzifiED.NumThreads=threads
    Threads.nthreads()==threads || error("Julia thread count differs from frozen solver threads")
    spec=dqcp_model_spec(nm,1.0,-TUNED_V_OVER_U[nm]); w=build_workspace(spec)
    # `build_workspace` constructs bases and Hamiltonian terms but does not ED
    # a zero sector.  K is reconstructed from hash-bound coefficients; only
    # the missing F endpoints are diagonalized in this minimal producer.
    source_nstates=Int(solver["source_nstates"]); target_nstates=Int(solver["target_nstates"]); nested_target_nstates=Int(solver["nested_target_nstates"])
    eig_tol=Float64(solver["eig_tol"]); eig_tol==1e-10 || error("noncanonical eig_tol")
    ncv=Int(solver["ncv"])
    kw=(eig_tol=eig_tol,ncv=ncv,num_th=threads)
    pair=String(m["endpoint_pair"])
    endpoint=endpoint_spec(m,w); fsrc=endpoint.source; ftgt=endpoint.target
    solver_identity=bytes2hex(sha256("source_nstates=$source_nstates;target_nstates=$target_nstates;nested_target_nstates=$nested_target_nstates;eig_tol=1e-10;ncv=$ncv;threads=$threads;endpoint_pair=$pair"))
    solver_identity==lowercase(String(generator["source_gates"]["solver_identity_sha256"])) || error("source-gate solver identity mismatch")
    f0,diag0=diagonalize_sector(fsrc,w.h_terms,w.l2_terms,w.c2_terms,source_nstates;kw...)
    f1,diag1=diagonalize_sector(ftgt,w.h_terms,w.l2_terms,w.c2_terms,target_nstates;kw...)
    cand=dqcp_local_generator_candidates(spec;include_gradient=false)
    definition="density_squared:StoreComps(density'*density):L1\nsymplectic_pair_squared:StoreComps(pairing'*pairing):L1"
    cand.names==["density_squared","symplectic_pair_squared"] && bytes2hex(sha256(definition))==lowercase(String(generator["candidate_definition_sha256"])) || error("generator candidate order/definition mismatch")
    kterms=SimplifyTerms(coeff' * cand.components)
    # Record a deterministic new holdout for audit, but never require a
    # hand-entered complex target that did not exist before this solver run.
    holdout=Operator(fsrc.basis,ftgt.basis,kterms;red_q=1)
    holdout_value=operator_matrix_element(f1[1].state, holdout, f0[1].state)
    projection_kernel=prepare_k2_analysis(kterms,(basis=fsrc.basis,),(basis=ftgt.basis,),f0,f1,endpoint.c2,1;channel="$(endpoint.name)_C2_$(endpoint.c2)")
    nested_kernel=prepare_k2_analysis(kterms,(basis=fsrc.basis,),(basis=ftgt.basis,),f0,f1[1:nested_target_nstates],endpoint.c2,1;channel="$(endpoint.name)_C2_$(endpoint.c2)_nested")
    projections=[k2_analysis(kterms,(basis=fsrc.basis,),(basis=ftgt.basis,),f0,f1,endpoint.c2,1;threshold=t,channel="$(endpoint.name)_C2_$(endpoint.c2)",prepared=projection_kernel) for t in (0.2,0.25,0.3)]
    nested=[k2_analysis(kterms,(basis=fsrc.basis,),(basis=ftgt.basis,),f0,f1[1:nested_target_nstates],endpoint.c2,1;threshold=t,channel="$(endpoint.name)_C2_$(endpoint.c2)_nested",prepared=nested_kernel) for t in (0.2,0.25,0.3)]
    fproj=projections[2]
    fproj.accepted||error("$(endpoint.name) K2 projection rejected")
    atomic(joinpath(outdir,endpoint.cache_source),(schema_version=1,cache_kind="$(endpoint.name)_source",nm=nm,sector=pair=="F_01_02" ? (1,1,1) : (-1,-1,1),basis_dim=fsrc.basis.dim,state_count=length(f0),levels=labels(nm,"$(endpoint.name)_source",f0)))
    atomic(joinpath(outdir,endpoint.cache_target),(schema_version=1,cache_kind="$(endpoint.name)_target",nm=nm,sector=pair=="F_01_02" ? (1,1,-1) : (-1,-1,-1),basis_dim=ftgt.basis.dim,state_count=length(f1),levels=labels(nm,"$(endpoint.name)_target",f1)))
    csv(joinpath(outdir,"signed_k2_modes.csv"),modes(nm,"$(endpoint.name)_C2_$(endpoint.c2)",fproj))
    gates=[begin
        full_ids=[x.index for x in p.scalar_levels]; nested_ids=[x.index for x in q.scalar_levels]
        full_ids==nested_ids || error("nested cutoff changed scalar source identity")
        cp=hcat((ComplexF64.(x.coefficients) for x in p.projected)...); cq=hcat((ComplexF64.(x.coefficients) for x in q.projected)...)
        nested_projector_error=norm(cp*cp'-cq*cq')
        (threshold=t,accepted=p.accepted && q.accepted,threshold_count=p.threshold_count,
         nested_threshold_count=q.threshold_count,keep_count=p.keep_count,kept_max=p.kept_max,
         discarded_min=p.discarded_min,closure_margin=p.closure_margin,
         nested_source_missing=length(full_ids)-length(nested_ids),nested_projector_error=nested_projector_error,
         nested_with_previous=i==1 ? true : p.keep_count>=projections[i-1].keep_count)
        end for (i,(t,p,q)) in enumerate(zip((0.2,0.25,0.3),projections,nested))]
    all(x->x.accepted && x.closure_margin>0 && x.nested_with_previous && x.nested_source_missing==0 && x.nested_projector_error<=1e-10,gates) || error("K threshold/closure/nested-cutoff gate failed")
    atomic(joinpath(outdir,"resource_telemetry.jls"),(julia_child_pid=getpid(),threads=Threads.nthreads(),rss_kb=proc_kb("VmRSS"),hwm_kb=proc_kb("VmHWM"),started_unix=time(),solver_identity=solver_identity))
    atomic(joinpath(outdir,"provenance.jls"),(protocol_id="dqcp-vst-blind-comparison/v1",nm=nm,u0=1.0,v0=spec.v0,endpoint_pair=pair,roles=(vacuum="hash-bound reuse",singlet="hash-bound reuse",stress="hash-bound reuse",T_G="hash-bound reuse",T_F="$(endpoint.name)_C2 newly projected"),generator_coefficients=coeff,generator_source_sha256=generator["source_csv_sha256"],generator_summary_sha256=generator["source_summary_csv_sha256"],source_gates=generator["source_gates"],candidate_definition_sha256=generator["candidate_definition_sha256"],alpha=generator["alpha"],calibration_semantics=generator["calibration_semantics"],holdout_value=holdout_value,solver=solver,solver_identity=solver_identity,solver_diagnostics=(source=diag0,target=diag1),projection_gates=gates,complex_coefficients=true,source_hash=bytes2hex(sha256(read(@__FILE__))),zero_sector_ed=false,producer_pid=getpid(),started_unix=time()))
    identity_provenance(joinpath(outdir,"provenance.csv"),m,manifest_path,solver)
end
function main(args=ARGS)
    o=cli(args); !ispath(o.outdir)||error("outdir must be new")
    m=TOML.parsefile(o.manifest); abspath(String(m["result_root"]))==o.outdir || error("manifest result_root differs from --outdir")
    stage=o.outdir*".staging."*string(getpid()); !ispath(stage)||error("staging collision")
    try
        mkpath(stage); produce(m,stage,o.manifest); receipt(stage); mv(stage,o.outdir;force=false)
    catch
        ispath(stage) && rm(stage;recursive=true,force=true); rethrow()
    end
    endpoint_pair=String(m["endpoint_pair"]); nm=Int(m["nm"])
    println("PASS endpoint=$endpoint_pair cache/K2 N=$nm; zero legs remain separately hash-bound")
end
abspath(PROGRAM_FILE)==abspath(@__FILE__) && main()
