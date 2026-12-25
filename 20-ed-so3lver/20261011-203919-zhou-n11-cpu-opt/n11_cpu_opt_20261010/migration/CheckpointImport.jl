module CheckpointImport
using SHA,Serialization,TOML,LinearAlgebra
export verify_import_receipt, semantic_sha, acceptance, validate_record, producer_identity
const CACHE=Dict{Any,Bool}()
digest(p)=open(io->bytes2hex(sha256(io)),p)
plain(x::NamedTuple)=Dict(string(k)=>plain(v) for (k,v) in pairs(x))
plain(x::AbstractDict)=Dict(string(k)=>plain(v) for (k,v) in x)
plain(x::Tuple)=[plain(v) for v in x]
plain(x::AbstractVector)=[plain(v) for v in x]
plain(x)=x
function semantic_sha(x)
    io=IOBuffer();TOML.print(io,plain(x);sorted=true);bytes2hex(sha256(take!(io)))
end
function acceptance(p,semantic,consumer_code)
    path=get(p,"import_acceptance_manifest","");isfile(path)||error("Import requires explicit acceptance manifest")
    a=TOML.parsefile(path)
    a["schema"]=="n11-cpu-opt-acceptance-v1"||error("Wrong acceptance schema")
    a["status"]=="passed"&&a["checkpoint_reuse_authorized"]===true||error("Reuse not authorized by passed gates")
    a["candidate_code_sha256"]==consumer_code&&a["semantic_sha256"]==semantic_sha(semantic)||error("Acceptance belongs to another release/physics contract")
    a["source_run_sha256"]==p["source_run_sha256"]&&a["basis_sha256"]==p["basis_sha256"]||error("Acceptance source identity differs")
    isempty(get(a,"accepted_producer_code_sha256",String[]))&&error("No authenticated old producer code")
    isempty(get(a,"accepted_producer_profile_sha256",String[]))&&error("No authenticated old producer profile")
    if semantic.N==11
        a["real_N11_full_solver_performance_pass"]===true&&a["N4_N6_full_scientific_equivalence_pass"]===true||error("Real N11 performance/scientific gates are required")
        for (filekey,shakey) in (("benchmark_receipt_path","benchmark_receipt_sha256"),("scientific_acceptance_path","scientific_acceptance_sha256"))
            isfile(a[filekey])&&digest(a[filekey])==a[shakey]||error("Acceptance evidence missing or changed: $filekey")
        end
    end
    (;path,sha=digest(path),data=a)
end
producer_identity(v,kind)=kind=="kk_edge" ? v.identity : v
function validate_record(v,kind;full_vectors=false)
    if kind in ("target","attempt")
        n=length(v.E);1<=n<=v.dim&&issorted(v.E)&&all(isfinite,v.E)||error("Invalid imported energy window")
        length(v.d.C2)==length(v.d.rh)==length(v.d.rc)==n||error("Imported diagnostic shape")
        all(isfinite,v.d.C2)&&all(isfinite,v.d.rh)&&all(isfinite,v.d.rc)||error("Nonfinite imported diagnostics")
        minimum(v.d.rh)>=0&&maximum(v.d.rh)<=1e-6&&minimum(v.d.rc)>=0&&maximum(v.d.rc)<=1e-6||error("Imported H/C2 residual")
        0<=v.d.orthogonality<=1e-6&&maximum(abs.(v.d.C2-round.(v.d.C2)))<=1e-5||error("Imported C2/orthogonality")
        if full_vectors
            size(v.V)==(v.dim,n)&&eltype(v.V)==Float64&&all(isfinite,v.V)||error("Imported vector shape/type")
            norm(v.V'*v.V-I)<=1e-6||error("Imported actual vectors fail orthogonality")
        end
        if kind=="target"
            v.status=="guarded_lowest_window"||error("Imported target is not accepted")
            (n==v.dim || n>1&&v.E[end]-v.E[end-1]>1e-5&&v.E[end]>v.required_energy+1e-5)||error("Imported target guard")
            v.guard_energy==v.required_energy||error("Imported target guard metadata")
            if v.provenance=="frozen_hash_pinned_unfiltered_lowest_prefix_with_fresh_H_C2_action_check"
                hasproperty(v,:original_eig_sha)||error("Inherited target lacks original payload identity")
            else
                v.provenance in ("exact_dense_all_eigenvalues","unfiltered_SR_random_full_basis")||error("Unknown target solver provenance")
                v.converged>=v.requested&&v.independent_converged>=n&&0<=v.independent_max_energy_error<=1e-7&&v.independent_min_subspace_singular_value>=1-1e-5||error("Imported independent solve proof")
                v.independent_seed==99871+100v.a+10v.b+v.l&&v.independent_provenance in ("exact_dense_all_eigenvalues","unfiltered_SR_random_full_basis")||error("Imported independent seed/provenance")
                0<=v.independent_max_H_residual<=1e-6&&0<=v.independent_max_C2_residual<=1e-6&&0<=v.independent_orthogonality<=1e-6||error("Imported independent residual proof")
            end
        else
            v.provenance in ("exact_dense_all_eigenvalues","unfiltered_SR_random_full_basis")&&v.converged>=v.requested||error("Attempt solver proof")
        end
    elseif kind=="kk_edge"
        ns=length(v.source_E);nt=length(v.target_E)
        all(isfinite,v.source_E)&&all(isfinite,v.target_E)&&issorted(v.source_E)&&issorted(v.target_E)||error("Imported edge energies")
        length(v.source_C2)==ns&&length(v.target_C2)==nt&&size(v.image_gram)==(2,2,ns)||error("Imported edge shapes")
        length(v.overlaps)==2&&all(M->size(M)==(nt,ns)&&all(isfinite,M),v.overlaps)&&all(isfinite,v.image_gram)||error("Imported edge matrices")
        v.lf in (v.li==0 ? [1] : [v.li-1,v.li,v.li+1])||error("Imported angular edge")
        for j in 1:ns
            G=v.image_gram[:,:,j];norm(G-G')<=1e-10&&minimum(eigvals(Hermitian(G)))>=-1e-10||error("Imported image Gram")
            all(sum(abs2,v.overlaps[i][:,j])<=G[i,i]+1e-7*max(1,G[i,i]) for i in 1:2)||error("Imported capture bound")
        end
    else;error("Unsupported import kind")
    end
    true
end
function verify_import_receipt(path,value,p,profile;kind,semantic_identity,execution_policy,code_sha,verified_payload_sha=nothing)
    receipt=joinpath(path,"import_receipt.toml");isfile(receipt)||error("Foreign checkpoint has no import receipt")
    r=TOML.parsefile(receipt);r["schema"]=="zhou-semantic-checkpoint-import-v1"&&r["kind"]==kind||error("Wrong import receipt schema/kind")
    gate=acceptance(p,semantic_identity,code_sha)
    r["acceptance_manifest_sha256"]==gate.sha&&r["semantic_sha256"]==semantic_sha(semantic_identity)&&r["semantic_identity"]==plain(semantic_identity)||error("Import semantic/gate identity")
    r["producer_semantic_identity"]==plain(semantic_identity)||error("Old physical/numerical contract differs")
    r["consumer_code_sha256"]==code_sha&&r["consumer_profile_sha256"]==digest(profile)&&r["consumer_execution_policy"]==plain(execution_policy)||error("Import execution signature differs")
    source=producer_identity(value,kind)
    r["producer_code_sha256"]==source.code_sha&&source.code_sha in gate.data["accepted_producer_code_sha256"]||error("Old producer code is not authenticated")
    r["producer_profile_sha256"]==source.profile_sha&&source.profile_sha in gate.data["accepted_producer_profile_sha256"]||error("Old producer profile is not authenticated")
    r["producer_runner_sha256"]==source.runner_sha&&r["producer_package_sha256"]==source.package_sha==semantic_identity.package_sha||error("Old producer runner/package differs")
    source.runner_sha in gate.data["accepted_producer_runner_sha256"]||error("Old producer runner not authenticated")
    kind=="kk_edge" ? source.generator_sha==semantic_identity.generator_sha||error("Imported generator differs") :
        (value.source_run_sha==p["source_run_sha256"]&&value.basis_sha==p["basis_sha256"]||error("Imported source physics differs"))
    expected_status=kind=="target" ? "passed_import_target_contract" : kind=="attempt" ? "passed_import_attempt_requires_guard" : "passed_import_raw_edge_requires_reprojection"
    r["validation_status"]==expected_status||error("Imported checkpoint validation level differs")
    # Metadata can change independently of a large payload. Always authenticate
    # its receipt binding, including after a successful payload-cache hit.
    index_sha="not_applicable"
    if kind in ("target","attempt")
        index=joinpath(path,"index.jls")
        isfile(index)||error("Imported metadata index missing")
        index_sha=digest(index)
        index_sha==strip(read(joinpath(path,"index.sha256.txt"),String))==r["index_sha256"]||error("Imported metadata index receipt differs")
    end
    payload=joinpath(path,"payload.jls");st=stat(payload);receiptsha=digest(receipt)
    cachekey=(abspath(payload),st.device,st.inode,st.size,st.mtime,st.ctime,st.mode,verified_payload_sha,index_sha,receiptsha,gate.sha)
    if !haskey(CACHE,cachekey)
        actual=verified_payload_sha===nothing ? digest(payload) : verified_payload_sha
        actual==strip(read(joinpath(path,"sha256.txt"),String))==r["payload_sha256"]||error("Imported payload/receipt mismatch")
        validate_record(value,kind)
        if kind=="kk_edge"
            original=joinpath(p["source_root"],"blocks","s$(value.a)_s$(value.b)_L$(value.li)","eig.ckpt","sha256.txt")
            strip(read(original,String))==source.source_sha==r["original_source_eig_sha256"]||error("Imported source gauge differs")
            target=joinpath(p["output_root"],"targets","s$(value.a)_s$(value.b)_L$(value.lf).ckpt","sha256.txt")
            isfile(target)&&strip(read(target,String))==source.target_sha==r["target_payload_sha256"]||error("Imported target gauge differs")
        elseif hasproperty(value,:original_eig_sha)
            original=joinpath(p["source_root"],"blocks","s$(value.a)_s$(value.b)_L$(value.l)","eig.ckpt","sha256.txt")
            strip(read(original,String))==value.original_eig_sha||error("Imported inherited target gauge differs")
        end
        CACHE[cachekey]=true
    end
    true
end
end
