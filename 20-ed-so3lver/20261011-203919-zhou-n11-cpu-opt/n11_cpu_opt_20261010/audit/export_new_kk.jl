#!/usr/bin/env julia
# Run after production has closed all checkpoints. Target vectors are read one
# block at a time and immediately discarded; output contains small data only.
using Serialization,SHA,TOML
hashfile(p)=open(io->bytes2hex(sha256(io)),p)
const hashes=Dict{String,String}()
const imports=Dict{String,Any}()
const indexes=Dict{String,String}()
function checked(path; load=true)
    p=joinpath(path,"payload.jls");h=hashfile(p)
    h==strip(read(joinpath(path,"sha256.txt"),String))||error("SHA mismatch $path")
    hashes[p]=h
    receipt=joinpath(path,"import_receipt.toml")
    isfile(receipt)&&(imports[abspath(path)]=(sha=hashfile(receipt),data=TOML.parsefile(receipt),text=read(receipt,String)))
    load ? open(deserialize,p) : h
end
function checked_metadata(path)
    payload_sha=checked(path;load=false);file=joinpath(path,"index.jls")
    isfile(file)||error("Optimized target requires authenticated metadata index")
    sha=hashfile(file);sha==strip(read(joinpath(path,"index.sha256.txt"),String))||error("Metadata index SHA")
    e=open(deserialize,file);e.payload_sha==payload_sha&&e.vector_shape==(e.record.dim,length(e.record.E))&&e.vector_type=="Float64"||error("Metadata index payload/shape binding")
    indexes[abspath(path)]=sha;e.record
end
function semantic(p,code)
    Dict("N"=>p["N"],"g"=>p["g"],"source_run_sha"=>p["source_run_sha256"],"basis_sha"=>p["basis_sha256"],
        "package_sha"=>"673810c166db112aa57c4ec0f28ed744c65745e77154b250f960d494371db3f1","comp_sha"=>"93765825d833e466eddbb067b9a3548eb1f9d1fb8f85cf6891d99ccb5f3ce600","element_type"=>"Float64","julia_version"=>string(VERSION),"source_manifest_sha"=>get(p,"source_manifest_sha","explicit_low_N_fixture"),
        "physical_model_sha"=>hashfile(joinpath(code,"physical_model.jl")),"c2_phase_sha"=>hashfile(joinpath(code,"so5_c2_density_phase.jl")),"generator_sha"=>hashfile(joinpath(code,"ZhouGenerator.jl")),
        "solver_contract"=>"unfiltered_SR_tol1e-10_ncv_minD_max2k20_80_maxiter500_independent_complete_prefix_seeds71231_99871_v1","dense_solver_max_dimension"=>512,"degenerate_C2_energy_tolerance"=>1e-7,
        "H_residual_tolerance"=>1e-6,"C2_residual_tolerance"=>1e-6,"orthogonality_tolerance"=>1e-6,"energy_guard"=>1e-5,"independent_energy_tolerance"=>1e-7,"independent_subspace_minimum"=>1-1e-5)
end
function json(io,x)
    if x===nothing;print(io,"null")
    elseif x isa Bool;print(io,x ? "true" : "false")
    elseif x isa AbstractString || x isa Symbol
        print(io,'"')
        for c in string(x)
            c=='"' ? print(io,"\\\"") : c=='\\' ? print(io,"\\\\") : c=='\n' ? print(io,"\\n") : c=='\r' ? print(io,"\\r") : c=='\t' ? print(io,"\\t") : Int(c)<32 ? print(io,"\\u",string(Int(c);base=16,pad=4)) : print(io,c)
        end
        print(io,'"')
    elseif x isa Real;isfinite(x) ? print(io,repr(x)) : json(io,string(x))
    elseif x isa NamedTuple || x isa AbstractDict
        print(io,'{');for (i,(k,v)) in enumerate(pairs(x));i>1&&print(io,',');json(io,string(k));print(io,':');json(io,v);end;print(io,'}')
    elseif x isa AbstractMatrix;json(io,[collect(x[i,:]) for i in axes(x,1)])
    elseif x isa AbstractArray && ndims(x)==3;json(io,[x[:,:,i] for i in axes(x,3)])
    elseif x isa AbstractArray || x isa Tuple
        print(io,'[');for (i,v) in enumerate(x);i>1&&print(io,',');json(io,v);end;print(io,']')
    else;error("Unsupported JSON type $(typeof(x))")
    end
end
without_vectors(t)=(; (k=>v for (k,v) in pairs(t) if k!=:V)...)
key(a,b,l)="s$(a)_s$(b)_L$l"
function main(args)
    length(args) in (2,3)||error("usage: export_new_kk.jl PROFILE OUTPUT_JSON [0:0,0:1,...]")
    profile=abspath(args[1]);output=args[2];p=TOML.parsefile(profile);source=p["source_root"];root=p["output_root"]
    output!="-"&&ispath(output)&&error("Refusing existing output")
    selected=length(args)==3 ? [Tuple(parse.(Int,split(x,":"))) for x in split(args[3],",")] : [(a,b) for a in 0:2 for b in a:2]
    originals=Any[];targets=Any[];edges=Any[];projections=Any[];witnesses=Any[]
    run=checked(joinpath(source,"run.ckpt"));basis=checked(joinpath(source,"segment_spaces.ckpt");load=false)
    for (a,b) in selected
        for l in 0:2
            path=joinpath(source,"blocks",key(a,b,l));diag=checked(joinpath(path,"result_h.ckpt"));sha=checked(joinpath(path,"eig.ckpt");load=false)
            push!(originals,(a=a,b=b,L=l,eig_sha=sha,diagnostics=diag))
            wpath=joinpath(root,"compatibility",key(a,b,l)*".toml")
            push!(witnesses,(a=a,b=b,L=l,path=wpath,sha=hashfile(wpath),data=TOML.parsefile(wpath)))
            push!(projections,checked(joinpath(root,"kk/projections",key(a,b,l)*".ckpt")))
            for lf in (l==0 ? [1] : [l-1,l,l+1])
                push!(edges,checked(joinpath(root,"kk/edges",key(a,b,l)*"_to_L$(lf).ckpt")))
            end
        end
        for l in 0:3
            path=joinpath(root,"targets",key(a,b,l)*".ckpt")
            t=checked_metadata(path);small=without_vectors(t)
            push!(targets,(sha=hashes[joinpath(path,"payload.jls")],data=small));t=nothing;GC.gc()
        end
    end
    currentdir=joinpath(source,"blocks",key(0,1,1))
    current=(sha=checked(joinpath(currentdir,"eig.ckpt");load=false),diagnostics=checked(joinpath(currentdir,"result_h.ckpt")))
    code=get(ENV,"N11_AUDIT_CODE_ROOT",normpath(joinpath(@__DIR__,"../production/code")));files=sort([joinpath(d,n) for (d,_,ns) in walkdir(code) for n in ns if endswith(n,".jl")])
    sources=Dict(replace(relpath(f,code),'\\'=>'/')=>hashfile(f) for f in files)
    tree=bytes2hex(sha256(join((replace(relpath(f,code),'\\'=>'/')*":"*hashfile(f) for f in files),"\n")))
    helper=normpath(joinpath(code,"../../migration/CheckpointImport.jl"));helper_sha=hashfile(helper);effective=bytes2hex(sha256(tree*"|import="*helper_sha))
    sem=semantic(p,code);io=IOBuffer();TOML.print(io,sem;sorted=true);semtext=String(take!(io))
    acceptance=if isempty(imports);nothing
    else
        f=p["import_acceptance_manifest"];(path=f,sha=hashfile(f),data=TOML.parsefile(f),text=read(f,String))
    end
    data=(schema="n11-cpu-opt-kk-small-export-v1",N=p["N"],g=p["g"],profile=p,profile_sha=hashfile(profile),source_run=run,
        run_payload_sha256=hashes[joinpath(source,"run.ckpt/payload.jls")],basis_payload_sha256=basis,
        selected_pairs=selected,originals=originals,targets=targets,edges=edges,projections=projections,witnesses=witnesses,
        calibration=checked(joinpath(root,"kk/calibration.ckpt")),calibration_current=current,
        code_sha=effective,code_tree_sha=tree,import_helper_sha=helper_sha,semantic_identity=sem,semantic_canonical_toml=semtext,semantic_sha=bytes2hex(sha256(semtext)),
        import_receipts=imports,metadata_index_sha256=indexes,import_acceptance=acceptance,
        code_files_sha256=sources,checkpoint_sha256=hashes,exporter_sha256=hashfile(@__FILE__))
    if output=="-";json(stdout,data);println()
    else
        mkpath(dirname(abspath(output)));pending=output*".pending";ispath(pending)&&error("Pending output already exists")
        open(pending,"w") do io;json(io,data);println(io);end;mv(pending,output)
    end
end
main(ARGS)
