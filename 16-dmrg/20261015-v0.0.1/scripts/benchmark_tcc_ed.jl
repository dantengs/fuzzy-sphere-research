#!/usr/bin/env julia
# Original optimized TCC ED benchmark, with no ITensors/DMRG import.
# Usage: julia --project=<FuzzifiED-2.0.1-env> --threads=4 benchmark_tcc_ed.jl config.toml [--preflight]
# Config: N, g, out; optional tcc_source, reference, nev=12, tol=1e-12,
# native/action/workers=4, tile=64, build_blas/solver_blas=1, exchange=true.
# require_validated_reference defaults true at N<=4, false beyond that; a failed
# DMRG reference can be recorded at N6 without calling it a precision-matched run.
# Always a fresh basis and fresh ED windows. This entry point never runs KK/OPE.
using FuzzifiED, FuzzifiED.SO3lver, LinearAlgebra, SparseArrays
using Serialization, SHA, TOML, Dates

const BENCH_ROOT = normpath(joinpath(@__DIR__, ".."))
isempty(ARGS) && error("Usage: benchmark_tcc_ed.jl CONFIG.toml [--preflight]")
const INPUT_FILE = abspath(ARGS[1])
const INPUT = TOML.parsefile(INPUT_FILE)
const TCC_SOURCE = abspath(get(INPUT, "tcc_source", get(ENV, "DQCP_TCC_SOURCE",
    joinpath(BENCH_ROOT, "..", "..", ".agent-worktrees", "Tcc_v021", "Tcc_v0.0.1", "src"))))
const LOAD_T0 = time()
include(joinpath(TCC_SOURCE, "Tcc.jl"))
using .Tcc
const TCC_LOAD_SECONDS = time() - LOAD_T0
raw_sha(path) = bytes2hex(sha256(read(path)))
safe(x::NamedTuple) = Dict(String(k)=>safe(v) for (k,v) in pairs(x))
safe(x::AbstractDict) = Dict(string(k)=>safe(v) for (k,v) in x)
safe(x::AbstractVector) = safe.(x)
safe(x) = x

function stage_records(path)
    rows = Dict{String,Any}[]
    for line in Iterators.drop(eachline(path), 1)
        f = split(line, '\t'; keepempty=true)
        length(f) >= 9 || error("Invalid TCC stage record")
        push!(rows, Dict{String,Any}("label"=>f[1], "wall_s"=>parse(Float64,f[2]),
            "cpu_s"=>parse(Float64,f[3]), "busy_cores"=>parse(Float64,f[4]),
            "rss_kib"=>parse(Int,f[5]), "hwm_kib"=>parse(Int,f[6]),
            "threads"=>parse(Int,f[8]), "blas_threads"=>parse(Int,f[9]),
            "detail"=>length(f)>=10 ? f[10] : ""))
    end
    rows
end

function benchmark(cfg)
    n = Int(cfg["N"]); g = Float64(cfg["g"])
    n >= 3 || error("The six requested targets require N>=3")
    out = abspath(cfg["out"])
    native_out = joinpath(out, "native")
    ispath(native_out) && error("Refusing checkpoint reuse in a cold benchmark: $native_out")
    pkgversion(FuzzifiED) == v"2.0.1" || error("Use the pinned original TCC FuzzifiED2.0.1 environment")
    any(m -> string(nameof(m)) in ("ITensors","ITensorMPS"), Base.loaded_modules_array()) &&
        error("The ED benchmark must not load ITensors/ITensorMPS")
    reference_file = get(cfg, "reference", n<=4 ? joinpath(BENCH_ROOT,"results","N$(n)_memory","results.toml") : "")
    reference_file = isempty(reference_file) ? "" : abspath(reference_file)
    reference = isempty(reference_file) ? nothing : TOML.parsefile(reference_file)
    reference === nothing || (reference["N"] == n && reference["g"] == g) || error("Reference N/g mismatch")
    reference_validated = reference !== nothing && startswith(get(reference,"status",""),"validated")
    Bool(get(cfg,"require_validated_reference",n<=4)) && !reference_validated && error("A validated DMRG reference is required")
    k = Int(get(cfg,"nev",12))
    k >= 2 || error("nev must include enough states to identify the scalar excitation")
    blocks = [[0,0,0],[0,1,1],[0,0,2]]
    exchange = Bool(get(cfg,"exchange",true))
    nc = Threads.nthreads()
    original_cfg = Dict{String,Any}(
        "N"=>n,"g"=>g,"out"=>native_out,"blocks"=>blocks,"nev"=>k,
        "tol"=>Float64(get(cfg,"tol",1e-12)),"exchange"=>exchange,"parity"=>"both",
        "native"=>Int(get(cfg,"native",nc)),"action"=>Int(get(cfg,"action",nc)),
        "workers"=>Int(get(cfg,"workers",nc)),"tile"=>Int(get(cfg,"tile",64)),
        "build_blas"=>Int(get(cfg,"build_blas",1)),"solver_blas"=>Int(get(cfg,"solver_blas",1)),
        "segment_checkpoint"=>"","ph_half"=>false,"residency"=>"all",
        "concurrency"=>1,"async_io"=>false,"post_bytes"=>Int(get(cfg,"post_bytes",2^26)),
    )
    if "--preflight" in ARGS
        println("TCC_ED_PREFLIGHT N=$n g=$g version=$(Tcc.TCC_VERSION) blocks=$blocks nev=$k exchange=$exchange")
        println("TCC_SOURCE=$TCC_SOURCE REFERENCE=$reference_file OUT=$out")
        return
    end
    mkpath(out)
    FuzzifiED.SilentStd=true
    t0=time()
    # This copied worktree retains an obsolete .git pointer from its former
    # host. Stock producer_info eagerly evaluates git_commit even if its ENV
    # override exists. Supply only the in-memory provenance record explicitly;
    # every original basis/operator/eigensolver implementation stays unchanged.
    commit=try;Tcc.git_commit(TCC_SOURCE);catch;"";end
    source_tree=Tcc.tree_digest(dirname(TCC_SOURCE))
    Tcc._PRODUCER[]=(tcc=string(Tcc.TCC_VERSION),code_tree=source_tree,git_commit=commit)
    println("TCC_ED_START N=$n g=$g blocks=$blocks nev=$k exchange=$exchange"); flush(stdout)
    spectrum=Tcc.run_spectrum(original_cfg)
    spectrum_seconds=time()-t0
    # Classification reads the original checked result rows, without rebuilding
    # H or invoking the independent four-flavour dense oracle used by DMRG QA.
    specs=(("vacuum",0,0,0,0,1),("V",0,0,0,2,1),("S",0,0,0,0,2),
           ("T14",0,0,0,5,1),("current",0,1,1,3,1),("stress",0,0,2,0,1))
    states=Dict{String,Any}()
    energy_tol=Float64(get(cfg,"energy_tolerance",1e-8))
    residual_tol=Float64(get(cfg,"residual_tolerance",1e-8))
    passed=true; all_energies_match=reference_validated
    for (name,a,b,l,c,ordinal) in specs
        candidates=sort(filter(r->r.sa==a && r.sb==b && r.L==l && abs(r.c2-c)<1e-7,spectrum.rows);by=r->r.energy)
        length(candidates)>=ordinal || error("Missing target $name in retained TCC window; increase nev in a NEW output")
        r=candidates[ordinal]
        old=reference===nothing ? nothing : get(reference["states"],name,nothing)
        has_reference=old!==nothing && !isempty(get(old,"iterations",[]))
        dmrg_energy=has_reference ? old["iterations"][end]["energy"] : NaN
        err=has_reference ? abs(r.energy-dmrg_energy) : NaN
        all_energies_match &= has_reference && err<=energy_tol
        ok=(!reference_validated || (has_reference && err<=energy_tol)) && r.rh<=residual_tol && r.rc<=residual_tol
        passed &= ok
        states[name]=Dict{String,Any}("energy"=>r.energy,"C2"=>r.c2,"L"=>l,
            "sA"=>a,"sB"=>b,"exchange"=>r.x,"ordinal_in_C2_L_block"=>ordinal,
            "H_residual"=>r.rh,"C2_residual"=>r.rc,"passed"=>ok,"reference_available"=>has_reference)
        if has_reference
            states[name]["dmrg_energy"]=dmrg_energy
            states[name]["dmrg_energy_abs_error"]=err
            if haskey(old,"ed")
                oracle_energy=old["ed"]["energy"]
                states[name]["validated_oracle_energy"]=oracle_energy
                states[name]["oracle_energy_abs_error"]=abs(r.energy-oracle_energy)
            end
        end
        println("TCC_ED_TARGET $name E=$(r.energy) Hres=$(r.rh) Cres=$(r.rc) delta_dmrg=$err");flush(stdout)
    end
    blockinfo=Dict{String,Any}()
    stored_bytes=0; single_target_bytes=0; retained=0; dense_solved=0
    for (a,b,l) in Tuple.(blocks)
        key="s$(a)_s$(b)_L$l"
        dir=joinpath(native_out,"blocks",key)
        result=Tcc._checked_load(joinpath(dir,"result.ckpt"))
        brows=result.rows
        D=result.dim
        sectors=Dict{String,Any}[]
        for parity in unique(r.x for r in brows)
            ids=findall(r->r.x==parity,brows)
            dim=brows[first(ids)].sector_dim
            dense=dim<=400 # exact threshold in the unchanged TCC.lowest
            dense_solved += dense ? dim : 0
            push!(sectors,Dict{String,Any}("exchange"=>parity,"dimension"=>dim,
                "retained_states"=>length(ids),"requested_states"=>k,"dense_path"=>dense,
                "eigenpairs_computed_by_dense_path"=>dense ? dim : 0,
                "dense_matrix_payload_bytes"=>dense ? 8dim^2 : 0,
                "solver_note"=>dense ? "Original TCC.lowest diagonalizes full sector then retains requested prefix" : "Original TCC Lanczos prefix"))
        end
        # Original checkpoint vectors are dense Float64 D x m. Derive their
        # exact payload size from the native result metadata, avoiding a second
        # eigenvector deserialization that could contaminate the OS peak.
        m=length(brows)
        bytes=8 * D * m
        retained+=m;stored_bytes+=bytes
        target_count=count(s->s[2]==a && s[3]==b && s[4]==l,specs)
        single_target_bytes+=8 * D * target_count
        blockinfo[key]=Dict{String,Any}("dimension"=>D,"retained_window_states"=>m,
            "expanded_eigenvector_payload_bytes"=>bytes,"targets_requested"=>target_count,
            "sectors"=>sectors,"native_gate"=>safe(result.gate),
            "eig_checkpoint_bytes"=>filesize(joinpath(dir,"eig.ckpt","payload.jls")))
        result=nothing
    end
    # The stock runner builds all three segment-spin spaces, including s=2.
    # Include the stock runner's complete basis phase in OS peak measurement.
    # Do not reload the large basis merely to report object sizes afterwards.
    basis_info=Dict{String,Any}("built_segment_spins"=>[0,1,2],
        "basis_scope"=>"Fresh original build_segment_spaces(N), all three spins, no external checkpoint",
        "checkpoint_payload_bytes"=>filesize(joinpath(native_out,"segment_spaces.ckpt","payload.jls")))
    stages=stage_records(joinpath(native_out,"stages.tsv"))
    report=Dict{String,Any}("passed"=>passed,"N"=>n,"g"=>g,"method"=>"original optimized Tcc.run_spectrum",
        "tcc_version"=>string(Tcc.TCC_VERSION),"tcc_source"=>TCC_SOURCE,"julia_version"=>string(VERSION),
        "tcc_source_tree_sha256"=>source_tree,"worktree_git_metadata_available"=>!isempty(commit),
        "provenance_note"=>"Driver supplies canonical tree identity because the copied worktree git pointer refers to a former host; TCC algorithm source is unchanged",
        "fuzzified_version"=>string(pkgversion(FuzzifiED)),"ITensors_loaded"=>false,
        "benchmark_script_sha256"=>raw_sha(@__FILE__),"input_config_sha256"=>raw_sha(INPUT_FILE),
        "reference"=>reference_file,"reference_sha256"=>isempty(reference_file) ? "" : raw_sha(reference_file),
        "reference_validated"=>reference_validated,"precision_matched_comparison"=>all_energies_match,
        "tcc_runner_sha256"=>raw_sha(joinpath(TCC_SOURCE,"runner.jl")),
        "tcc_model_sha256"=>raw_sha(joinpath(TCC_SOURCE,"model.jl")),
        "finished"=>string(Dates.now()),"energy_tolerance"=>energy_tol,"residual_tolerance"=>residual_tol,
        "module_load_seconds"=>TCC_LOAD_SECONDS,"native_spectrum_seconds"=>spectrum_seconds,
        "total_benchmark_seconds"=>time()-t0,"native_config"=>original_cfg,
        "native_library"=>safe(spectrum.library),"states"=>states,"blocks"=>blockinfo,"basis"=>basis_info,
        "native_phase_timings"=>stages,"retained_window_states"=>retained,
        "dense_solver_computed_eigenpairs"=>dense_solved,"requested_physical_targets"=>6,
        "expanded_window_vectors_payload_bytes"=>stored_bytes,
        "six_selected_vectors_payload_bytes"=>single_target_bytes,
        "work_scope_note"=>"Three exact-L segment blocks; stock runner builds all s=0,1,2 segment bases. Dense fallback at sector dimension<=400 computes complete sector eigensystem, even when only a prefix is saved. Additional ED states are recorded; workload is not identical to six DMRG minimizations.")
    open(joinpath(out,"results.toml"),"w") do io;TOML.print(io,report;sorted=true);end
    println("TCC_ED_DONE passed=$passed retained=$retained dense_computed=$dense_solved output=$(joinpath(out,"results.toml"))")
    passed||error("Original TCC ED benchmark failed energy/residual acceptance")
end

benchmark(INPUT)
