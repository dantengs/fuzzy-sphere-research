using FuzzySphereCore, LinearAlgebra, SparseArrays, Random, TOML, Serialization, Dates, SHA
import O5Vector, SO5DQCP
include("n8_reuse.jl")
include("n8_acceptance.jl")

include("raw_helpers.jl")

const N8_PIPELINE_SCHEMA_VERSION = 2
const N8_OPERATOR_CACHE_SCHEMA_VERSION = 1
const N8_OPERATOR_CACHE_RECORD_TYPE = "o5-native-operator-cache"

function _n8_sha256_files(paths)
    root=normpath(joinpath(@__DIR__,".."))
    files=String[]
    for path in paths
        if isdir(path)
            for (dir,dirs,names) in walkdir(path)
                sort!(dirs)
                for name in sort(names)
                    endswith(name,".jl") && push!(files,joinpath(dir,name))
                end
            end
        elseif isfile(path)
            push!(files,path)
        else
            throw(ArgumentError("required cache-identity source is missing: $path"))
        end
    end
    sort!(unique!(files))
    isempty(files) && throw(ArgumentError("cannot fingerprint an empty source file set"))
    io=IOBuffer()
    for path in files
        relative=replace(relpath(path,root),'\\'=>'/')
        write(io,codeunits(relative));write(io,UInt8(0))
        write(io,read(path));write(io,UInt8(0))
    end
    bytes2hex(sha256(take!(io)))
end

function _n8_file_sha256(path)
    isfile(path) || throw(ArgumentError("required cache environment identity file is missing: $path"))
    bytes2hex(sha256(read(path)))
end

function _o5_operator_cache_identity()
    root=normpath(joinpath(@__DIR__,".."))
    source_fingerprint=_n8_sha256_files((
        joinpath(root,"experiments","n8_pipeline.jl"),
        joinpath(root,"models","O5Vector","src"),
        joinpath(root,"packages","FuzzySphereCore","src")))
    (;julia_version=string(VERSION),
      project_sha256=_n8_file_sha256(joinpath(root,"Project.toml")),
      manifest_sha256=_n8_file_sha256(joinpath(root,"Manifest.toml")),
      o5_project_sha256=_n8_file_sha256(joinpath(root,"models","O5Vector","Project.toml")),
      core_project_sha256=_n8_file_sha256(joinpath(root,"packages","FuzzySphereCore","Project.toml")),
      basis_operator_source_fingerprint=source_fingerprint)
end

function _o5_operator_cache_metadata(;N,L,M,q1,q2,parity,U1,h1,sector_id,identity)
    (;schema_version=N8_PIPELINE_SCHEMA_VERSION,
      operator_cache_schema_version=N8_OPERATOR_CACHE_SCHEMA_VERSION,
      record_type=N8_OPERATOR_CACHE_RECORD_TYPE,model="o5",N,L,M,q1,q2,parity,U1,h1,sector_id,
      julia_version=identity.julia_version,
      project_sha256=identity.project_sha256,manifest_sha256=identity.manifest_sha256,
      o5_project_sha256=identity.o5_project_sha256,core_project_sha256=identity.core_project_sha256,
      basis_operator_source_fingerprint=identity.basis_operator_source_fingerprint)
end

function _o5_operator_cache_record(metadata,H_terms,C2)
    payload_io=IOBuffer()
    serialize(payload_io,(;H_terms,C2))
    payload_bytes=take!(payload_io)
    (;record_type=N8_OPERATOR_CACHE_RECORD_TYPE,
      schema_version=N8_OPERATOR_CACHE_SCHEMA_VERSION,metadata,
      payload_sha256=bytes2hex(sha256(payload_bytes)),payload_bytes)
end

function _decode_o5_operator_cache(record,expected_metadata)
    hasproperty(record,:record_type) && record.record_type==N8_OPERATOR_CACHE_RECORD_TYPE ||
        throw(ArgumentError("operator cache record type is missing or unsupported"))
    hasproperty(record,:schema_version) && record.schema_version==N8_OPERATOR_CACHE_SCHEMA_VERSION ||
        throw(ArgumentError("operator cache schema is missing or unsupported"))
    hasproperty(record,:metadata) && record.metadata==expected_metadata ||
        throw(ArgumentError("operator cache physical/environment/source identity mismatch"))
    hasproperty(record,:payload_bytes) && record.payload_bytes isa Vector{UInt8} ||
        throw(ArgumentError("operator cache serialized payload is missing"))
    hasproperty(record,:payload_sha256) && record.payload_sha256 isa AbstractString ||
        throw(ArgumentError("operator cache payload hash is missing"))
    bytes2hex(sha256(record.payload_bytes))==record.payload_sha256 ||
        throw(ArgumentError("operator cache payload hash mismatch"))
    payload=deserialize(IOBuffer(record.payload_bytes))
    hasproperty(payload,:H_terms) && hasproperty(payload,:C2) ||
        throw(ArgumentError("operator cache payload fields are incomplete"))
    payload
end

function _write_o5_operator_cache(path,metadata,H_terms,C2)
    mkpath(dirname(path))
    record=_o5_operator_cache_record(metadata,H_terms,C2)
    bytes_io=IOBuffer()
    serialize(bytes_io,record)
    record_bytes=take!(bytes_io)
    temporary=path*".tmp.$(getpid()).$(time_ns())"
    committed=false
    try
        open(temporary,"w") do io
            write(io,record_bytes)
            flush(io)
        end
        try
            mv(temporary,path;force=false)
            committed=true
        catch err
            isfile(path) || rethrow()
            @warn "Another O5 worker committed an operator cache; preserving its atomic entry" path=path reason=sprint(showerror,err)
        end
    finally
        isfile(temporary) && rm(temporary;force=true)
    end
    (;record,committed)
end

function _load_o5_operator_cache(path,expected_metadata;validate_payload=(_->nothing))
    isfile(path) || return (;payload=nothing,can_write=true)
    try
        record=open(path,"r") do io
            deserialize(io)
        end
        payload=_decode_o5_operator_cache(record,expected_metadata)
        validate_payload(payload)
        return (;payload,can_write=false)
    catch err
        err isa InterruptException && rethrow()
        reason=sprint(showerror,err)
        archive=path*".invalid.$(getpid()).$(time_ns())"
        try
            mv(path,archive;force=false)
        catch move_error
            @warn "Rejecting invalid O5 operator cache; preserving it because quarantine failed and skipping cache rewrite" path=path reason=reason quarantine_error=sprint(showerror,move_error)
            return (;payload=nothing,can_write=false)
        end
        @warn "Rejecting invalid O5 operator cache; quarantined and rebuilding" path=path archive=archive reason=reason
        (;payload=nothing,can_write=true)
    end
end

dqcp_default_theta(N) = N==10 ? -0.9437 : N==9 ? -0.915 : N==8 ? -0.8904 : N==4 ? -0.7 : -0.915

function request_field(request,key,default)
    isnothing(request) && return default
    request isa Number && return key==:theta ? request : default
    if request isa NamedTuple
        return hasproperty(request,key) ? getproperty(request,key) : default
    elseif request isa AbstractDict
        return get(request,key,get(request,string(key),default))
    end
    error("physical_parameters must be a NamedTuple, dictionary, or (for DQCP) theta value")
end

function normalize_physical_request(model,N,request=nothing)
    if model=="dqcp"
        theta=Float64(request_field(request,:theta,dqcp_default_theta(N)))
        isfinite(theta) || error("DQCP theta must be finite")
        source=request_field(request,:theta_source,isnothing(request) ? "default_by_N" : "explicit")
        return (;schema_version=N8_PIPELINE_SCHEMA_VERSION,model,N,theta,
                theta_source=string(source),hamiltonian_terms=["Hden","Hpair"],
                hamiltonian_coefficients=[1.0,theta])
    elseif model=="o5"
        U1=Float64(request_field(request,:U1,0.197))
        h1=Float64(request_field(request,:h1,-0.0985))
        all(isfinite,(U1,h1)) || error("O5 couplings must be finite")
        source=request_field(request,:parameter_source,isnothing(request) ? "default" : "explicit")
        return (;schema_version=N8_PIPELINE_SCHEMA_VERSION,model,N,U1,h1,
                parameter_source=string(source),hamiltonian_terms=["H0","H1","H2"],
                hamiltonian_coefficients=[1.0,-U1,h1])
    end
    error("model must be dqcp or o5")
end

"""Return the independent q=(1,1) request and legacy-derived-data gate.

The archived nm8 outputs contain q11 solver diagnostics and aggregate K²/OPE
tables, but no q11 per-state H-spectrum rows.  This contract keeps those
evidence levels separate and is intentionally not a PASS by itself.
"""
function dqcp_n8_q11_gate_contract()
    q11_k_ope_request(name,L,P,X) = Dict{String,Any}(
        "sector"=>name,"L"=>L,"two_L"=>2L,"q"=>[1,1],
        "physical_P"=>P,"physical_Ry"=>(-1)^L,
        "compact_characters"=>Dict("C"=>P*(-1)^L,"X1"=>"not_requested",
            "X2"=>"not_requested","X"=>X),
        "requested_C2"=>2,"expected_SO5_representation"=>5,
        "request_scope"=>"exact_L_K_OPE_channel_only")
    global_sector_request(name,P,X,Ry) = Dict{String,Any}(
        "sector"=>name,"q"=>[1,1],"physical_P"=>P,"physical_Ry"=>Ry,
        "compact_characters"=>Dict("C"=>P*Ry,"X1"=>"not_requested",
            "X2"=>"not_requested","X"=>X),
        "requested_C2"=>2,"expected_SO5_representation"=>5,
        "allowed_ell"=>[ell for ell in 0:32 if (-1)^ell==Ry],
        "exact_L_branch_count_required"=>Ry==1 ? 17 : 16,
        "global_reference_state_count_minimum"=>40,
        "global_spectrum_status"=>"not_run")
    global_requests=[
        global_sector_request("q11_global_P+_X+_Ry+",1,1,1),
        global_sector_request("q11_global_P+_X+_Ry-",1,1,-1),
        global_sector_request("q11_global_P+_X-_Ry+",1,-1,1),
        global_sector_request("q11_global_P+_X-_Ry-",1,-1,-1),
        global_sector_request("q11_global_P-_X+_Ry+",-1,1,1),
        global_sector_request("q11_global_P-_X+_Ry-",-1,1,-1),
        global_sector_request("q11_global_P-_X-_Ry+",-1,-1,1),
        global_sector_request("q11_global_P-_X-_Ry-",-1,-1,-1)
    ]
    k_ope_requests=[
        q11_k_ope_request("q11_P-_X-_Ry+_L0",0,-1,-1),
        q11_k_ope_request("q11_P-_X-_Ry-_L1",1,-1,-1),
        q11_k_ope_request("q11_P+_X+_Ry+_L0",0,1,1),
        q11_k_ope_request("q11_P+_X+_Ry-_L1",1,1,1)
    ]
    diagnostics=[
        Dict{String,Any}("sector"=>"q11_P-_X-_Ry+","q"=>[1,1],"P"=>-1,"X"=>-1,"Ry"=>1,
            "archived_diagnostic_subset"=>true,
            "global_sector"=>true,
            "basis_dimension"=>261498,"state_count"=>24,"ncv"=>48,
            "H_nnz"=>24358590,"L2_nnz"=>7492352,"C2_nnz"=>6196054,
            "max_H_residual"=>1.9879625772392134e-10,"seconds"=>12.7184616),
        Dict{String,Any}("sector"=>"q11_P-_X-_Ry-","q"=>[1,1],"P"=>-1,"X"=>-1,"Ry"=>-1,
            "archived_diagnostic_subset"=>true,
            "global_sector"=>true,
            "basis_dimension"=>261498,"state_count"=>40,"ncv"=>80,
            "H_nnz"=>24358590,"L2_nnz"=>7492352,"C2_nnz"=>6196054,
            "max_H_residual"=>1.9676929972621668e-10,"seconds"=>18.803478),
        Dict{String,Any}("sector"=>"q11_P+_X+_Ry+","q"=>[1,1],"P"=>1,"X"=>1,"Ry"=>1,
            "archived_diagnostic_subset"=>true,
            "global_sector"=>true,
            "basis_dimension"=>261498,"state_count"=>24,"ncv"=>48,
            "H_nnz"=>24358590,"L2_nnz"=>7492352,"C2_nnz"=>6196054,
            "max_H_residual"=>1.1813222176793136e-10,"seconds"=>10.3462438),
        Dict{String,Any}("sector"=>"q11_P+_X+_Ry-","q"=>[1,1],"P"=>1,"X"=>1,"Ry"=>-1,
            "archived_diagnostic_subset"=>true,
            "global_sector"=>true,
            "basis_dimension"=>261498,"state_count"=>40,"ncv"=>80,
            "H_nnz"=>24358590,"L2_nnz"=>7492352,"C2_nnz"=>6196054,
            "max_H_residual"=>4.218410736783755e-12,"seconds"=>17.6595871)
    ]
    legacy_k2_modes=[
        Dict("channel"=>"singlet_1","C2"=>0,"mode_index"=>1,"K2"=>0.0,
            "energy"=>11.403806595130606,"energy_variance"=>0.0,
            "dominant_raw_index"=>1,"dominant_raw_weight"=>1.0,"below_threshold"=>true),
        Dict("channel"=>"singlet_1","C2"=>0,"mode_index"=>2,"K2"=>0.0,
            "energy"=>16.335173435662405,"energy_variance"=>0.0,
            "dominant_raw_index"=>2,"dominant_raw_weight"=>1.0,"below_threshold"=>true),
        Dict("channel"=>"vector_5","C2"=>2,"mode_index"=>1,"K2"=>0.0,
            "energy"=>12.40677185646943,"energy_variance"=>0.0,
            "dominant_raw_index"=>1,"dominant_raw_weight"=>1.0,"below_threshold"=>true),
        Dict("channel"=>"vector_5","C2"=>2,"mode_index"=>2,"K2"=>0.09111968363916323,
            "energy"=>18.91136114675773,"energy_variance"=>0.00030514055896446735,
            "dominant_raw_index"=>3,"dominant_raw_weight"=>0.9999466332544524,"below_threshold"=>true),
        Dict("channel"=>"vector_5","C2"=>2,"mode_index"=>3,"K2"=>0.5641735566170099,
            "energy"=>16.52035968490755,"energy_variance"=>0.0003051405589076239,
            "dominant_raw_index"=>2,"dominant_raw_weight"=>0.9999466332544524,"below_threshold"=>false),
        Dict("channel"=>"tensor_14","C2"=>5,"mode_index"=>1,"K2"=>0.0,
            "energy"=>13.90306444244625,"energy_variance"=>0.0,
            "dominant_raw_index"=>1,"dominant_raw_weight"=>1.0,"below_threshold"=>true),
        Dict("channel"=>"tensor_14","C2"=>5,"mode_index"=>2,"K2"=>3.9968028886505635e-15,
            "energy"=>18.944272885116778,"energy_variance"=>0.005545235030979256,
            "dominant_raw_index"=>3,"dominant_raw_weight"=>0.994783775004085,"below_threshold"=>true),
        Dict("channel"=>"tensor_14","C2"=>5,"mode_index"=>3,"K2"=>3.9525543728826356,
            "energy"=>17.921302832628527,"energy_variance"=>0.0055452350310361,
            "dominant_raw_index"=>2,"dominant_raw_weight"=>0.994783775004085,"below_threshold"=>false)
    ]
    legacy_summary=[
        Dict("source"=>"nm8_default/summary.csv","N"=>8,"u"=>1.0,"theta"=>-0.8904,
            "alpha_current"=>0.5810597493114351,"Delta_phi"=>0.5827827433216429,
            "Delta_S"=>2.8654187801221385,"Delta_T"=>1.4522181382258885,
            "Delta_J"=>2.0,"Delta_stress"=>2.99998255572358,
            "generator_coefficients"=>[-524.3028692898554,476.6105759956781],
            "generator_fit_condition"=>5416.66913020644,
            "max_H_residual"=>4.840034632785466e-10,
            "status"=>"dqcp_generator_fit_passed_pending_ope"),
        Dict("source"=>"nm8_projected_ope/summary.csv","N"=>8,"u"=>1.0,"theta"=>-0.8904,
            "alpha_current"=>0.5810597493114534,"Delta_phi"=>0.5827827433216335,
            "Delta_S"=>2.8654187801222215,"Delta_T"=>1.4522181382259116,
            "Delta_J"=>2.0,"Delta_stress"=>2.999982555723606,
            "generator_coefficients"=>[-524.3028692898629,476.61057599568466],
            "generator_fit_condition"=>5416.669130215894,
            "max_H_residual"=>5.026233833887903e-10,
            "status"=>"dqcp_generator_fit_passed_pending_ope")
    ]
    projected_ope=Dict{String,Any}(
        "source"=>"nm8_projected_ope/projected_ope.csv",
        "status"=>"dqcp_projected_ope_validated","nstates"=>24,"target_nstates"=>40,
        "K2_threshold"=>0.25,"selected_generator"=>"fitted_dqcp_generator",
        "F_phi_phi_S_raw"=>0.17821800745581973,"F_phi_phi_S_projected"=>0.1782180074558195,
        "F_phi_phi_J_raw"=>0.7526815585474667,"F_phi_phi_J_projected"=>0.752681558547466,
        "F_phi_phi_T_raw"=>1.1737758951598773,"F_phi_phi_T_projected"=>1.1737758951598762,
        "F_phi_phi_stress_raw"=>0.11389812463246053,"F_phi_phi_stress_projected"=>0.1138981246324606,
        "Delta_Tprime_projected"=>4.381461452150829,
        "Delta_Tprime_raw_candidate"=>0.04529003048578557,
        "Delta_Tprime_raw_partner"=>0.09511461727214197,
        "Delta_Tprime_projected_energy_variance"=>0.005545235031149787,
        "max_K2_subspace_residual"=>1.1148409137953152e-16,
        "max_H_residual"=>5.026233833887903e-10,
        "normalization"=>"paper_unit_2pt")
    Dict{String,Any}(
        "status"=>"supplemental_incomplete",
        "gate_role"=>"independent_supplemental_gate_after_primary_raw240",
        "global_sector_requests"=>global_requests,
        "global_sector_request_count"=>8,
        "global_sector_requests_computed"=>0,
        "global_exact_L_range"=>"ell=0:32 with (-1)^ell=Ry",
        "global_exact_L_branch_count_required"=>132,
        "global_reference_state_count_minimum"=>320,
        "global_spectrum_coverage"=>"0/8 sectors; 0 legacy reference rows; at least 320 required",
        "current_entrypoint_global_q11_status"=>"not_implemented_in_raw240_runner",
        "exact_L_k_ope_requests"=>k_ope_requests,
        "exact_L_k_ope_request_count"=>4,
        "exact_L_k_ope_requests_computed"=>0,
        "legacy_sector_diagnostics_source"=>"nm8_default/sector_diagnostics.csv",
        "legacy_sector_diagnostics_scope"=>"archived four-sector diagnostic subset; not the eight-sector global spectrum reference",
        "legacy_sector_diagnostic_subset_count"=>4,
        "legacy_sector_diagnostics"=>diagnostics,
        "legacy_archived_per_state_H_spectrum_rows_available"=>false,
        "legacy_per_state_H_spectrum_reproducible_from_source"=>true,
        "legacy_per_state_H_spectrum_source"=>"dqcp_k_projection.jl diagonalize_sector levels and run(return_context=true)",
        "legacy_per_state_H_spectrum_export_status"=>"not_generated",
        "legacy_per_state_H_spectrum_comparison_status"=>"not_run_requires_cluster_source_export",
        "legacy_diagnostic_comparison_status"=>"not_run",
        "legacy_k2_modes_source"=>"nm8_projected_ope/k2_spectrum.csv",
        "legacy_k2_modes_are_per_state_H_eigenvalues"=>false,
        "legacy_k2_modes"=>legacy_k2_modes,
        "legacy_k2_derived_comparison_status"=>"not_run",
        "legacy_summary_references"=>legacy_summary,
        "legacy_projected_ope_reference"=>projected_ope,
        "legacy_projected_ope_comparison_status"=>"not_run",
        "comparison_policy"=>[
            "The eight q=(1,1) global sectors are an independent additional gate; the q=(0,0) raw240 gate cannot pass them.",
            "Each q11 global spectrum must enumerate every exact ell=0:32 compatible with its Ry character, then merge and compare at least 40 source states per sector, extending boundary clusters and retaining guards.",
            "The eight q11 global sectors each require at least 40 reference levels and enumerate every exact ell=0:32 compatible with their Ry character; the archived diagnostics below cover only four historical sectors and their old state counts are not the new comparison window.",
            "The four L=0/1 q11 requests below are K/OPE channel targets only; solving those exact-L blocks does not cover the eight global q11 spectra with at least 40 levels each.",
            "Compare applicable q11 basis/residual diagnostics with the archived four-sector diagnostic subset in sector_diagnostics.csv; this solver diagnostic comparison does not replace eight-sector row-level spectral matching.",
            "Compare K2 modes, summary observables, and projected OPE values only after an explicit channel/mode/normalization mapping is recorded.",
            "The archived K2 energies are H expectation values of K2 modes, not q11 bare-sector eigenenergies; they cannot substitute for row-level q11 H-spectrum matching.",
            "The archived CSVs omit q11 per-state H rows, but legacy dqcp_k_projection.jl retains global level energies/states in run(return_context=true); export them on cluster-example and compare exact-L quantum numbers/energy clusters, and compare degenerate vectors as subspaces."
        ],
        "required_comparisons"=>["all-ell global q11 spectra for eight sectors (at least 40 levels each, complete boundary clusters)",
            "four q11 exact-L K/OPE channel targets at L=0/1",
            "legacy source-exported q11 per-state energies/quantum numbers and degenerate-subspace vectors",
            "applicable nm8_default/nm8_projected_ope summary observables",
            "applicable k2_spectrum.csv mode values and energy expectations",
            "applicable projected_ope.csv values with normalization and channel mapping"],
        "required_outputs_for_gate"=>["eight q11 global all-ell verified spectra with exact compact characters",
            "legacy q11 global-level exporter output", "four exact-L L=0/1 K/OPE channel spectra",
            "q11 diagnostic comparison table", "derived K2/OPE comparison table or explicit not_comparable reasons"],
        "q11_supplemental_gate_status"=>"supplemental_incomplete",
        "q11_spectrum_gate_passed"=>false,
        "q11_derived_comparison_gate_passed"=>false,
        "note"=>"Legacy nm8 q11 diagnostics and derived K2/OPE values are archived. The CSV archive lacks row-level q11 H spectra, but the legacy source can reproduce and export them through run(return_context=true). Overall N8 physical acceptance remains not_passed until that export, row-level comparison, and applicable derived-value comparisons complete.")
end

function dqcp_n8_request_inventory(theta,theta_source="default_by_N")
    request(name,L,q1,q2,C,X1,X2,X,c2,legacy_targets) = begin
        ry=(-1)^L
        parity=C*ry
        Dict{String,Any}(
            "sector"=>name,"L"=>L,"two_L"=>2L,"q"=>[q1,q2],
            "compact_characters"=>Dict("C"=>C,"X1"=>isnothing(X1) ? "not_requested" : X1,
                "X2"=>isnothing(X2) ? "not_requested" : X2,
                "X"=>isnothing(X) ? "not_requested" : X),
            "derived_physical_tuple"=>q1==0 && q2==0 ? Dict(
                "particle_hole"=>parity,"cartan_x1"=>X1,"cartan_x2"=>X2,
                "exchange_x"=>isnothing(X) ? 0 : X,"rotation_y"=>ry) :
                "outside_zero_weight_legacy_tuple_table",
            "derived_particle_hole_parity"=>parity,"derived_rotation_y"=>ry,
            "requested_C2"=>c2,"legacy_reference_targets"=>legacy_targets,
            "legacy_state_correspondence"=>"unverified")
    end
    requests=[
        request("scalar",0,0,0,1,1,1,1,[0],
            ["n8_saved_0001: nm8_s01_k0001, Delta=0, rep1, ell=0, C2=0",
             "n8_saved_0009: nm8_s01_k0003, Delta=2.8654187801, rep1, ell=0, C2=0"]),
        request("descendant",1,0,0,-1,1,1,1,[0],
            ["n8_saved_0038: nm8_s02_k0004, Delta=3.9530712557, rep1, ell=1, C2=0",
             "n8_saved_0005: nm8_s06_k0001, Delta=2, rep10, ell=1, C2=3 (independent J target; not this channel)"]),
        request("stress",2,0,0,1,1,1,1,[0],
            ["n8_saved_0012: nm8_s01_k0004, Delta=2.9999825557, rep1, ell=2, C2=0"]),
        request("vector",0,1,1,-1,nothing,nothing,-1,[2],
            ["n8_saved_0002: nm8_s13_k0001, Delta=0.5827827433, rep5, ell=0, C2=2"])
    ]
    k_ope_request(name,L,q1,q2,parity,X1,X2,X,c2) = begin
        ry=(-1)^L
        Dict{String,Any}("sector"=>name,"L"=>L,"two_L"=>2L,"q"=>[q1,q2],
            "physical_P"=>parity,"physical_Ry"=>ry,
            "compact_characters"=>Dict("C"=>parity*ry,
                "X1"=>isnothing(X1) ? "not_requested" : X1,
                "X2"=>isnothing(X2) ? "not_requested" : X2,
                "X"=>isnothing(X) ? "not_requested" : X),
            "requested_C2"=>c2,"status"=>"required_not_run")
    end
    # The six historical K/OPE requests are q00 L=0,1 and q11 with
    # P-/X- and P+/X+ at each of L=0,1.  The L=2 q00 stress request is a
    # separate holdout; it does not replace the q00 L=1 request.
    required_legacy_k_ope=[
        k_ope_request("q00_P+_W+++_Ry+ scalar source",0,0,0,1,1,1,1,0),
        k_ope_request("q00_P+_W+++_Ry- neutral L1 target",1,0,0,1,1,1,1,0),
        k_ope_request("q11_P-_X-_Ry+",0,1,1,-1,nothing,nothing,-1,2),
        k_ope_request("q11_P-_X-_Ry-",1,1,1,-1,nothing,nothing,-1,2),
        k_ope_request("q11_P+_X+_Ry+",0,1,1,1,nothing,nothing,1,2),
        k_ope_request("q11_P+_X+_Ry-",1,1,1,1,nothing,nothing,1,2)
    ]
    additional_spectral_requests=[
        k_ope_request("q00 stress holdout",2,0,0,1,1,1,1,0),
        k_ope_request("SO5 current J",1,0,0,1,1,-1,nothing,3)
    ]
    Dict{String,Any}(
        "model"=>"dqcp","N"=>8,"theta"=>theta,"theta_source"=>string(theta_source),
        "hamiltonian_terms"=>["Hden","Hpair"],"hamiltonian_coefficients"=>[1.0,theta],
        "implemented_requests"=>requests,
        "required_legacy_k_ope_requests"=>required_legacy_k_ope,
        "additional_spectral_requests"=>additional_spectral_requests,
        "required_legacy_scope"=>[
            "K/OPE inventory contains six sectors: two q=(0,0) and four q=(1,1); the latter include P-/X- and P+/X+ for each Ry sign.",
            "The eight q=(1,1) global physical P/X/Ry sectors are a separate gate; match 40 low levels per sector after enumerating all compatible ell=0:32. The four L=0/1 q11 requests are only K/OPE channel targets and do not cover those global spectra.",
            "The legacy dqcp_k_projection.jl run(return_context=true) retains q11 level energies/states, so a cluster-side export can supply the missing row-level reference; archived q11 diagnostics and K2/OPE outputs also require separate comparison.",
            "The independent SO(5) current J request is ell=1, rep10, C2=3, parity=+, PH=+1, Cartan=(+1,-1), X=0, Ry=-1; Atlas row n8_saved_0005 / nm8_s06_k0001.",
            "S, neutral L=1 singlet, stress, phi, and J candidate rows are references only; this pipeline does not prove state-by-state Atlas matches.",
            "The current four requests are not the complete six-request K/OPE inventory; three of the four q=(1,1) requests, the stress holdout, and independent J request remain unrun in this pipeline.",
            "Full N8 raw legacy regression is 20 discrete PH/Cartan/X/Ry sectors × 12 source rows = 240 row-level tuple/multiplicity matches. Atlas 20 × 72 = 1440 remains a separate coverage statistic and is not implied by raw240."
        ],
        "physical_comparison_status"=>"not_passed",
        "physical_comparison_missing"=>[
            "all-ell global spectra for all eight q=(1,1) P/X/Ry sectors (40 reference levels each), compared by tuple, ell, representation, energy cluster, and multiplicity",
            "four exact-L q=(1,1), L=0/1 K/OPE channel target requests and mapped comparisons to available nm8 diagnostics and derived K2/OPE values",
            "q=(1,1) archived CSVs have no per-state H rows; export the reproducible legacy q11 levels from dqcp_k_projection.jl on cluster-example before row-level comparison",
            "six-request K/OPE diagnostics with explicit target-channel mapping",
            "independent J(L=1,C2=3) spectrum request",
            "stress holdout spectrum request",
            "all 20 legacy discrete sectors and 240 source rows with tuple/multiplicity equality"
        ],
        "q11_additional_gate"=>dqcp_n8_q11_gate_contract(),
        "atlas_validation_coverage_status"=>"not_run_separate",
        "legacy_atlas_reference_quantum_numbers"=>[
            Dict("target"=>"vacuum","n8_saved_id"=>"n8_saved_0001","raw_key"=>"nm8_s01_k0001",
                "Delta"=>0.0,"candidate_request"=>"scalar","mapping_status"=>"unverified",
                "so5_rep"=>1,"ell"=>0,"C2"=>0,"parity"=>"+","PH"=>1,
                "Cartan_C1"=>1,"Cartan_C2"=>1,"X"=>1,"Ry"=>1),
            Dict("target"=>"S","n8_saved_id"=>"n8_saved_0009","raw_key"=>"nm8_s01_k0003",
                "Delta"=>2.8654187801219644,"candidate_request"=>"scalar","mapping_status"=>"unverified",
                "so5_rep"=>1,"ell"=>0,"C2"=>0,"parity"=>"+","PH"=>1,
                "Cartan_C1"=>1,"Cartan_C2"=>1,"X"=>1,"Ry"=>1),
            Dict("target"=>"neutral L1 singlet","n8_saved_id"=>"n8_saved_0038","raw_key"=>"nm8_s02_k0004",
                "Delta"=>3.9530712556856105,"candidate_request"=>"descendant","mapping_status"=>"unverified",
                "so5_rep"=>1,"ell"=>1,"C2"=>0,"parity"=>"+","PH"=>1,
                "Cartan_C1"=>1,"Cartan_C2"=>1,"X"=>1,"Ry"=>-1),
            Dict("target"=>"stress holdout","n8_saved_id"=>"n8_saved_0012","raw_key"=>"nm8_s01_k0004",
                "Delta"=>2.999982555723077,"candidate_request"=>"stress","mapping_status"=>"unverified",
                "so5_rep"=>1,"ell"=>2,"C2"=>0,"parity"=>"+","PH"=>1,
                "Cartan_C1"=>1,"Cartan_C2"=>1,"X"=>1,"Ry"=>1),
            Dict("target"=>"phi/high-vector scalar","n8_saved_id"=>"n8_saved_0002","raw_key"=>"nm8_s13_k0001",
                "Delta"=>0.58278274332158264,"candidate_request"=>"vector","mapping_status"=>"unverified",
                "so5_rep"=>5,"ell"=>0,"C2"=>2,"parity"=>"-","PH"=>-1,
                "Cartan_C1"=>1,"Cartan_C2"=>1,"X"=>-1,"Ry"=>1),
            Dict("target"=>"SO5 current J; independent request required","n8_saved_id"=>"n8_saved_0005",
                "raw_key"=>"nm8_s06_k0001","Delta"=>2.0,"candidate_request"=>"none; not computed",
                "mapping_status"=>"not_run",
                "so5_rep"=>10,"ell"=>1,"C2"=>3,"parity"=>"+","PH"=>1,
                "Cartan_C1"=>1,"Cartan_C2"=>-1,"X"=>0,"Ry"=>-1)
        ])
end

function dqcp_n8_legacy_sector_manifest()
    physical_tuples=[(PH=ph,C1=c1,C2=c2,X=x,Ry=ry)
        for ph in (-1,1)
        for (c1,c2,x) in ((-1,-1,-1),(-1,-1,1),(1,-1,0),(1,1,-1),(1,1,1))
        for ry in (-1,1)]
    sectors=[Dict{String,Any}(
        "sector_id"=>"PH$(q.PH)_C1$(q.C1)_C2$(q.C2)_X$(q.X)_Ry$(q.Ry)",
        "PH"=>q.PH,"Cartan_C1"=>q.C1,"Cartan_C2"=>q.C2,"X"=>q.X,"Ry"=>q.Ry,
        "coverage_status"=>"not_passed",
        "legacy_spectrum_rows_required"=>12,"legacy_spectrum_rows_compared"=>0,
        "atlas_validation_states_required"=>72,"atlas_validation_states_compared"=>0,
        "row_fields_required"=>["ell","so5_rep","l2","c2","energy","particle_hole","cartan_x1","cartan_x2","exchange_x","rotation_y","zero_weight_multiplicity"],
        "tuple_and_multiplicity_status"=>"not_run",
        "DQCP_mapping_status"=>"specified_not_run",
        "DQCP_mapping_contract"=>Dict("q"=>[0,0],"two_L"=>"2*ell; enumerate ell=0:32 subject to (-1)^ell=rotation_y",
            "C"=>"particle_hole*rotation_y","rotation_y"=>"(-1)^ell at M=0; only parity-compatible ell belong to this tuple",
            "X1"=>"cartan_x1","X2"=>"cartan_x2",
            "X"=>"exchange_x; omit the X projection when the legacy value is 0"),
        "legacy_ell_values_observed"=>Int[],
        "full_allowed_ell_enumeration_required"=>collect(0:32),
        "per_tuple_allowed_ell_required"=>[ell for ell in 0:32 if (-1)^ell==q.Ry],
        "full_allowed_ell_enumeration_status"=>"not_run"
    ) for q in physical_tuples]
    Dict{String,Any}(
        "legacy_source"=>"n8_spectrum_sector_states.csv (N=8, 20 sectors, 12 low-energy rows per sector)",
        "atlas_source"=>"physical_multiplet_membership.csv (N=8, 20 sectors, 72 validation states per sector)",
        "legacy_discrete_sector_count_required"=>20,
        "legacy_rows_per_sector_required"=>12,
        "legacy_raw_row_count_required"=>240,
        "legacy_raw_row_count_compared"=>0,
        "atlas_states_per_sector_required"=>72,
        "atlas_validation_state_count_required"=>1440,
        "atlas_validation_state_count_compared"=>0,
        "legacy_sector_count_matched"=>0,
        "sector_tuple_fields"=>["PH","Cartan_C1","Cartan_C2","X","Ry"],
        "state_tuple_and_multiplicity_fields"=>["ell","so5_rep","l2","c2","energy","particle_hole","cartan_x1","cartan_x2","exchange_x","rotation_y","zero_weight_multiplicity"],
        "coverage_status"=>"not_passed",
        "required_sectors"=>sectors,
        "pass_criteria"=>"The legacy240 gate passes only when all 20 physical tuples each match all 12 raw rows by quantum tuple and zero-weight multiplicity (240/240 total). Atlas 20x72=1440 is a separate coverage statistic; legacy240 PASS does not imply Atlas comparison or coverage.",
        "current_pipeline_gap"=>"The four-sector diagnostic pipeline does not itself run the 20-tuple all-L regression. The separate experiments/n8_legacy_regression.jl entry point is the required route; its output remains not_run until executed and matched.",
        "extension_plan"=>[
            "Enumerate every q=(0,0), 2L=0:64 exact-L sector for each legacy tuple, derive C=PH*Ry, and use the stored X1/X2/X characters.",
            "For each tuple solve the lowest 12 states across all allowed L, extend the boundary degeneracy cluster, and retain at least two guards or solve that compact operator basis completely.",
            "Independently apply full-space H and full SO(5) C2 to lifted states; compare physical tuples, ell, representation/C2, L2, energy clusters, and multiplicities against the raw rows.",
            "For each of the eight q=(1,1) global P/X/Ry sectors, enumerate every allowed ell=0:32, merge the lowest 40 states, extend boundary clusters, and compare to levels exported from legacy run(return_context=true).",
            "Separately solve the four exact-L q=(1,1), L=0/1 K/OPE channel targets; these targets do not constitute global q11 sector coverage.",
            "Compare the archived q11 diagnostics and mapped K2/OPE derived values against nm8_default and nm8_projected_ope. Do not claim row-level q11 agreement until the legacy source export is available and matched.",
            "Report all 72 Atlas validation states per tuple as a separate coverage count; the 240-row legacy match cannot stand in for the 1440-state Atlas comparison.",
            "Set raw240 comparison to passed only when every required legacy row matches and no tuple, energy cluster, representation, or multiplicity is missing or extra; set overall physical_comparison_status=passed only after the independent q11, six-request K/OPE, J, and stress gates also pass."
        ])
end

function sector_identity(p,model,N,theta,key)
    if model=="dqcp"
        return (;schema_version=N8_PIPELINE_SCHEMA_VERSION,model,N,theta,L=p.L,
            two_L=p.two_L,q=(p.q1,p.q2),compact_characters=p.compact_characters,
            full_dimension=length(p.space),basis_dimension=size(first(p.family.terms),1),
            sector_id=p.sector_id,hamiltonian_terms=["Hden","Hpair"],
            hamiltonian_coefficients=[1.0,theta])
    end
    (;schema_version=N8_PIPELINE_SCHEMA_VERSION,model,N,
      theta=(;U1=theta.U1,h1=theta.h1),
      L=p.L,q=(p.q1,p.q2),parity=p.parity,sector_id=p.sector_id,
      full_dimension=length(p.space),basis_dimension=size(first(p.family.terms),1),
      compact_characters="not_applicable",hamiltonian_terms=["H0","H1","H2"],
      hamiltonian_coefficients=[1.0,-theta.U1,theta.h1])
end

"""Grow this sector through the cutoff, retaining cached guard eigenpairs."""
function cached_window(cache,theta,cutoff;initial=12,maxstates=160,tol=1e-8,atol=1e-7,
                       maxiter=1200,maxspace=nothing)
    n=size(first(cache.family.terms),1); k=min(initial,n,maxstates)
    while true
        requested_maxspace=isnothing(maxspace) ? max(128,8k+32) : maxspace
        s=cached_lowest!(cache,theta;nev=k,tol,atol,maxiter,maxspace=requested_maxspace)
        cutoff_stop=searchsortedlast(s.E,cutoff)
        stop=cutoff_stop
        while 0<stop<length(s.E) &&
              abs(s.E[stop+1]-s.E[stop])<=N8_PHYSICS_ACCEPTANCE.energy_cluster_tol
            stop+=1
        end
        guard_states=length(s.E)-stop
        basis_complete=length(s.E)==n
        guard_satisfied=guard_states>=2
        reached_state_budget=k>=min(n,maxstates)
        budget_exhausted=reached_state_budget && !guard_satisfied && !basis_complete
        if guard_satisfied || basis_complete || budget_exhausted
            gap=0<stop<length(s.E) ? s.E[stop+1]-s.E[stop] : NaN
            boundary_cluster_size=stop==0 || stop==length(s.E) ? 0 :
                count(e->abs(e-s.E[stop])<=N8_PHYSICS_ACCEPTANCE.energy_cluster_tol,s.E)
            state= basis_complete ? :sector_basis_complete :
                    guard_satisfied ? :guarded_low_energy_window : :guard_budget_exhausted
            grade= basis_complete ? :requested_operator_basis_complete :
                   guard_satisfied ? :guard_heuristic_only : :insufficient_boundary_evidence
            info=merge(s.info,(window_cutoff=cutoff,cutoff_state_count=cutoff_stop,
                published_state_count=stop,window_status=state,window_evidence_grade=grade,
                window_closed=false,guard_states,solved_states=length(s.E),
                boundary_gap=gap,boundary_cluster_size,degeneracy_extension=max(0,stop-cutoff_stop),
                state_budget=min(n,maxstates),state_budget_reached=reached_state_budget,
                state_budget_exhausted=budget_exhausted,
                solver_requested=(;method="cached_lowest!",tol,atol,maxiter,
                                  maxspace=requested_maxspace)))
            return take_states(s,1:length(s.E);info)
        end
        k=min(n,maxstates,2k)
    end
end

"""O5 may resume native H/C² from OUTPUT/operators when cache identity matches.
Only sparse matrices and physical/source/environment identity metadata are saved;
fresh shared context/bases are rebuilt. Stale or damaged entries are quarantined
and treated as cache misses automatically.
"""
function model_preparation(model,N;parallel=true,operator_cache=nothing,compressed=false,
                           hw_route=:auto,dense_hw_limit=4096,physical_parameters=nothing)
    physics=normalize_physical_request(model,N,physical_parameters)
    if model=="o5"
        theta=(;U1=physics.U1,h1=physics.h1)
        context=O5Vector.ExactLContext(N)
        hw_report=Dict{String,Any}()
        isnothing(operator_cache) || mkpath(operator_cache)
        cache_identity=isnothing(operator_cache) ? nothing : _o5_operator_cache_identity()
        function prepare_o5(L;vector=false)
            q1=vector ? 1 : 0; q2=0; parity=vector ? 1 : 0; M=0
            sector_id="o5_N$(N)_L$(L)_q$(q1)_$(q2)_p$(parity)"
            metadata=isnothing(cache_identity) ? nothing :
                _o5_operator_cache_metadata(;N,L,M,q1,q2,parity,U1=theta.U1,h1=theta.h1,
                    sector_id,identity=cache_identity)
            path=isnothing(operator_cache) ? nothing :
                joinpath(operator_cache,"o5_L$(L)_q1$(q1)_q2$(q2)_p$(parity).jls")
            cached_space=Ref{Any}(nothing)
            validate_payload = payload -> begin
                terms=payload.H_terms
                (terms isa Tuple || terms isa AbstractVector) && length(terms)==3 ||
                    throw(ArgumentError("O5 operator cache must contain three Hamiltonian terms"))
                all(A->A isa SparseMatrixCSC,terms) && payload.C2 isa SparseMatrixCSC ||
                    throw(ArgumentError("O5 operator cache payload must contain sparse CSC matrices"))
                space=O5Vector.build_exact_l_space(N;L,M,q1,q2,parity,context)
                n=length(space)
                all(A->size(A)==(n,n),terms) && size(payload.C2)==(n,n) ||
                    throw(DimensionMismatch("O5 operator checkpoint dimension does not match its physical sector"))
                cached_space[]=space
                nothing
            end
            cache_state=isnothing(path) ? (;payload=nothing,can_write=false) :
                _load_o5_operator_cache(path,metadata;validate_payload)
            p=if cache_state.payload !== nothing
                stored=cache_state.payload
                space=cached_space[]
                n=length(space)
                family=AffineFamily(stored.H_terms,theta->[1.,-theta.U1,theta.h1])
                L2=spdiagm(0=>fill(Float64(L*(L+1)),n))
                println((stage="operator_checkpoint",event="loaded",path));flush(stdout)
                (;space,family,observables=(;L2,C2=stored.C2),terms=context.terms,context,
                  L,q1,q2,parity,sector_id)
            else
                prepared=O5Vector.prepare_exact_l(N;L,M,q1,q2,parity,context)
                if !isnothing(path) && cache_state.can_write
                    # Save before row-parallel wrapping; no context or angular caches.
                    write_result=_write_o5_operator_cache(path,metadata,prepared.family.terms,prepared.observables.C2)
                    println((stage="operator_checkpoint",
                        event=write_result.committed ? "saved" : "existing_writer_won",
                        path));flush(stdout)
                end
                merge(prepared,(L,q1,q2,parity,sector_id))
            end
            if compressed
                # Phase 1c-b: identical sector, identical analysis, but the
                # sector basis is the flavour-HW isometry of the full exact-L
                # space. Mirrors prepare_flavour_hw while reusing the sector
                # (and its operator checkpoint) instead of reassembling it.
                casimir=vector ? 2.0 : 0.0
                n=length(p.space)
                # Dense C2 diagonalisation is only affordable for small
                # sectors; production N>=8 uses the iterative Chebyshev
                # extraction of experiments/compressed_sector.jl.
                route=hw_route==:auto ? (n<=dense_hw_limit ? :dense : :iter) : hw_route
                route in (:dense,:iter) || error("hw_route must be :auto, :dense or :iter")
                hw=route==:dense ?
                    O5Vector.flavour_hw_isometry(p.space;casimir,C2=p.observables.C2) :
                    O5Vector.flavour_hw_isometry_iter(p.space;casimir,C2=p.observables.C2,
                                                      tol=1e-13)
                W=hw.W
                terms=[begin Ac=W'*(A*W); isreal(Ac) ? real.(Ac) : Ac end
                       for A in p.family.terms]
                family=AffineFamily(terms,p.family.coefficients)
                observables=(;L2=W'*(p.observables.L2*W),C2=W'*(p.observables.C2*W))
                hw_report[string((L,vector))]=Dict{String,Any}("route"=>string(route),
                    "casimir"=>casimir,"full_dim"=>n,"hw_dim"=>size(W,2),
                    "residual"=>hw.residual,"degree"=>get(hw,:degree,0),
                    "probe"=>get(hw,:probe,0),"lamax"=>get(hw,:lamax,NaN))
                println((stage="flavour_hw",sector=(L,vector),casimir,route,
                         full_dim=n,hw_dim=size(W,2),
                         hw_residual=hw.residual));flush(stdout)
                return (;space=p.space,W,dim=size(W,2),hw,hw_report,family,observables,
                        terms=p.terms,context,full=p,L,q1,q2,parity,sector_id)
            end
            if parallel && Threads.nthreads()>1
                family=AffineFamily([RowSparseAction(A;parallel=true) for A in p.family.terms],p.family.coefficients)
                return merge(p,(family=family,))
            end
            p
        end
        return prepare_o5,theta
    end
    function prepare_dqcp(L;vector=false)
        q1=vector ? 1 : 0; q2=vector ? 1 : 0; two_L=2L
        chars=(;C=(vector ? -1 : 1)*(-1)^L,X1=vector ? nothing : 1,
                 X2=vector ? nothing : 1,X=vector ? -1 : 1)
        char_id(x)=isnothing(x) ? "n" : string(x)
        sector_id="dqcp_N$(N)_2L$(two_L)_q$(q1)_$(q2)_C$(chars.C)_X1$(char_id(chars.X1))_X2$(char_id(chars.X2))_X$(chars.X)"
        s=SO5DQCP.build_sector(N;two_L,q1,q2)
        U=SO5DQCP.compact_isometry(s;C=chars.C,X1=chars.X1,X2=chars.X2,X=chars.X)
        family=SO5DQCP.affine_family(s;compact=true,isometry=U,parallel)
        C2=IsometryAction(SO5DQCP.so5_casimir(s;parallel),U)
        (;space=s,U,family,observables=(;C2),L,q1,q2,two_L,
          compact_characters=chars,sector_id,physical_parameters=physics)
    end
    prepare_dqcp,theta
end

function lift_state_columns(U,V)
    lifted=Matrix{promote_type(eltype(U),eltype(V))}(undef,size(U,1),size(V,2))
    for j in axes(V,2)
        mul!(view(lifted,:,j),U,view(V,:,j))
    end
    lifted
end

function full_verification_actions(p,theta,V)
    if hasproperty(p,:U) && !isnothing(p.U)
        # Verify in the uncompressed exact-L basis. This independently checks
        # both the physical H/C² residual and leakage out of the selected
        # discrete-character subspace.
        parallel=hasproperty(p.family,:parallel) ? p.family.parallel : false
        Vfull=lift_state_columns(p.U,V)
        return (;Vfull,H=SO5DQCP.hamiltonian(p.space,theta;parallel),
            C2=SO5DQCP.so5_casimir(p.space;parallel),basis_dimension=length(p.space),
            verification_route="lifted_full_exact_L_actions")
    elseif hasproperty(p,:W) && !isnothing(p.W) && hasproperty(p,:full)
        full=p.full
        Vfull=lift_state_columns(p.W,V)
        return (;Vfull,H=at(full.family,theta),C2=full.observables.C2,
            basis_dimension=length(full.space),verification_route="lifted_full_exact_L_actions")
    end
    (;Vfull=V,H=at(p.family,theta),C2=p.observables.C2,
      basis_dimension=size(first(p.family.terms),1),
      verification_route="native_full_operator_basis")
end

function verify_state_actions(states,p,theta;
        h_tol=N8_PHYSICS_ACCEPTANCE.h_residual_tol,
        c2_tol=N8_PHYSICS_ACCEPTANCE.c2_residual_tol,
        orthogonality_tol=N8_PHYSICS_ACCEPTANCE.gram_tol)
    V=states.V; E=states.E; expected_dim=size(first(p.family.terms),1)
    dimension_ok=size(V,1)==expected_dim && size(V,2)==length(E)
    finite_ok=all(isfinite,E) && all(isfinite,V)
    if !dimension_ok || !finite_ok
        return (;numerical_status=:failed,representation_status=:failed,
            dimension_ok,full_dimension_ok=false,basis_dimension=0,finite_ok,
            verification_route="not_available",norm_errors=Float64[],
            orthogonality_defect=Inf,h_expectation=Float64[],
            h_expectation_difference=Float64[],h_absolute_residuals=fill(Inf,length(E)),
            h_relative_residuals=fill(Inf,length(E)),c2_expectation=Float64[],
            c2_expectation_difference=Float64[],c2_residuals=fill(Inf,length(E)),
            max_h_absolute_residual=Inf,max_h_relative_residual=Inf,max_c2_residual=Inf)
    end
    actions=full_verification_actions(p,theta,V)
    Vf=actions.Vfull; Efull=actions.basis_dimension
    full_dimension_ok=size(Vf,1)==Efull && size(Vf,2)==length(E)
    finite_states=all(isfinite,Vf)
    if !full_dimension_ok || !finite_states
        return (;numerical_status=:failed,representation_status=:failed,
            dimension_ok,full_dimension_ok,basis_dimension=Efull,finite_ok=false,
            verification_route=actions.verification_route,norm_errors=Float64[],
            orthogonality_defect=Inf,h_expectation=Float64[],
            h_expectation_difference=Float64[],h_absolute_residuals=fill(Inf,length(E)),
            h_relative_residuals=fill(Inf,length(E)),c2_expectation=Float64[],
            c2_expectation_difference=Float64[],c2_residuals=fill(Inf,length(E)),
            max_h_absolute_residual=Inf,max_h_relative_residual=Inf,max_c2_residual=Inf)
    end
    HV=apply(actions.H,Vf)
    CV=apply(actions.C2,Vf)
    action_finite=size(HV)==size(Vf) && size(CV)==size(Vf) &&
        all(isfinite,HV) && all(isfinite,CV)
    if !action_finite
        return (;numerical_status=:failed,representation_status=:failed,
            dimension_ok,full_dimension_ok,basis_dimension=Efull,finite_ok=false,
            verification_route=actions.verification_route,norm_errors=Float64[],
            orthogonality_defect=Inf,h_expectation=Float64[],
            h_expectation_difference=Float64[],h_absolute_residuals=fill(Inf,length(E)),
            h_relative_residuals=fill(Inf,length(E)),c2_expectation=Float64[],
            c2_expectation_difference=Float64[],c2_residuals=fill(Inf,length(E)),
            max_h_absolute_residual=Inf,max_h_relative_residual=Inf,max_c2_residual=Inf)
    end
    norms=[norm(view(Vf,:,j)) for j in axes(Vf,2)]
    norm_errors=abs.(norms.-1)
    orthogonality_defect=norm(Vf' * Vf-I)
    hdiag=diag(Vf' * HV); cdiag=diag(Vf' * CV)
    h_expectation=real.(hdiag); c2_expectation=real.(cdiag)
    h_expectation_imaginary=maximum(abs.(imag.(hdiag));init=0)
    c2_expectation_imaginary=maximum(abs.(imag.(cdiag));init=0)
    h_expectation_difference=abs.(h_expectation.-E)
    c2_expectation_difference=abs.(c2_expectation.-states.C2)
    # Residuals use the stored Ritz energy and independently labeled C² value,
    # not the expectation value as a proxy for an eigenvector check.
    h_absolute_residuals=[norm(view(HV,:,j)-E[j]*view(Vf,:,j)) for j in axes(Vf,2)]
    h_relative_residuals=[h_absolute_residuals[j]/max(norm(view(HV,:,j)),
        abs(E[j])*norm(view(Vf,:,j)),eps(Float64)) for j in axes(Vf,2)]
    c2_residuals=[norm(view(CV,:,j)-states.C2[j]*view(Vf,:,j)) for j in axes(Vf,2)]
    finite_actions=all(isfinite,h_expectation) && all(isfinite,c2_expectation) &&
        all(isfinite,h_absolute_residuals) && all(isfinite,h_relative_residuals) &&
        all(isfinite,c2_residuals) && all(isfinite,c2_expectation_difference)
    numerical_ok=finite_actions && h_expectation_imaginary<=h_tol &&
        maximum(norm_errors;init=0)<=orthogonality_tol &&
        orthogonality_defect<=orthogonality_tol && maximum(h_absolute_residuals;init=0)<=h_tol &&
        maximum(h_expectation_difference;init=0)<=h_tol
    representation_ok=finite_actions && c2_expectation_imaginary<=c2_tol &&
        maximum(c2_residuals;init=0)<=c2_tol &&
        maximum(c2_expectation_difference;init=0)<=c2_tol
    (;numerical_status=numerical_ok ? :passed : :failed,
      representation_status=representation_ok ? :passed : :failed,
      dimension_ok,full_dimension_ok,basis_dimension=Efull,
      finite_ok=finite_ok && finite_states && finite_actions,
      verification_route=actions.verification_route,norm_errors,orthogonality_defect,
      h_expectation,h_expectation_imaginary,h_expectation_difference,
      h_absolute_residuals,h_relative_residuals,c2_expectation,
      c2_expectation_imaginary,c2_expectation_difference,c2_residuals,
      max_h_absolute_residual=maximum(h_absolute_residuals;init=0),
      max_h_relative_residual=maximum(h_relative_residuals;init=0),
      max_c2_residual=maximum(c2_residuals;init=0))
end

function verified_channel(states,c;
        expectation_tol=N8_PHYSICS_ACCEPTANCE.c2_residual_tol,
        action_tol=N8_PHYSICS_ACCEPTANCE.c2_residual_tol)
    verification=get(states.info,:action_verification,nothing)
    isnothing(verification) && return Int[]
    verification.numerical_status==:passed && verification.representation_status==:passed ||
        return Int[]
    count=clamp(get(states.info,:published_state_count,length(states.E)),0,length(states.E))
    [i for i in 1:count if abs(states.C2[i]-c)<=expectation_tol &&
        verification.c2_expectation_difference[i]<=expectation_tol &&
        verification.c2_residuals[i]<=action_tol]
end

function independently_verified_labelled(states,p,theta)
    labels=labelled(states,p.observables.C2,at(p.family,theta))
    verification=verify_state_actions(labels,p,theta)
    published_count=clamp(get(states.info,:published_state_count,length(labels.E)),0,length(labels.E))
    info=merge(labels.info,(action_verification=verification,
        published_state_count=published_count,
        numerical_status=verification.numerical_status,
        representation_status=verification.representation_status))
    merge(labels,(;info,action_verification=verification,
        published_indices=collect(1:published_count)))
end

function toml_number_or_status(x)
    isfinite(x) ? Float64(x) : "not_available"
end

function scalar_projection(candidates,s,t,stress,theta,model;threshold=0.25,raw_scale=nothing)
    scalars=verified_channel(s,0); vectors=verified_channel(t,0); stresses=verified_channel(stress,0)
    length(scalars)>=2 && !isempty(vectors) && !isempty(stresses) ||
        error("missing vacuum/S/spin-one/stress Casimir anchors")
    vacuum,singlet=scalars[1:2]; E0=s.E[vacuum]
    alpha=3/(stress.E[first(stresses)]-E0); delta_s=alpha*(s.E[singlet]-E0)
    dims=alpha.*(t.E[vectors].-E0)
    descendant=vectors[argmin(abs.(dims.-(delta_s+1)))]
    elements=[matrix_elements(O,s,t) for O in candidates]
    coefficients=model=="o5" ? [1.,-theta.U1,theta.h1] : [1.,theta]
    raw=sum(c*M for (c,M) in zip(coefficients,elements))
    abs(raw[descendant,singlet])>1e-10 || error("physical scalar descendant calibration vanishes")
    scale=isnothing(raw_scale) ? sqrt(2delta_s)/raw[descendant,singlet] : raw_scale; raw .*=scale
    function project(lambda)
        K=lowering_matrix(lambda[vectors,scalars],t.E[vectors],s.E[scalars])
        K2=k2_operator([K];weights=[3.])
        p=project_small_k(Diagonal(s.E[scalars].-E0),K2;threshold)
        (;K,K2,projection=p,lifted=s.V[:,scalars]*p.states.V)
    end
    # Independent candidate constraints use real physical coefficients and all phases.
    others=filter(!=(descendant),vectors)
    third=isempty(others) ? nothing : others[argmin(abs.(alpha.*(t.E[others].-E0).-(delta_s+3)))]
    rows=[ComplexF64[M[descendant,vacuum] for M in elements],
          ComplexF64[M[descendant,singlet] for M in elements]]
    targets=ComplexF64[0,sqrt(2delta_s)]
    if third!==nothing && length(candidates)>2
        insert!(rows,2,ComplexF64[M[third,vacuum] for M in elements]);insert!(targets,2,0)
    end
    # Each anchor equation has one arbitrary eigenvector phase, common to candidates.
    for (j,r) in enumerate(rows)
        pivot=argmax(abs.(r)); phase=abs(r[pivot])>1e-14 ? exp(-im*angle(r[pivot])) : 1
        rows[j]=r.*phase
    end
    A=reduce(vcat,permutedims.(rows))
    active=findall(x->x>1e-12*max(norm(A),1),[norm(c) for c in eachcol(A)])
    fit=fit_coefficients(A[:,active],targets)
    fitted=zeros(length(candidates));fitted[active]=fit.coefficients
    fitted_lambda=sum(c*M for (c,M) in zip(fitted,elements))
    condition=fit.rank==0 ? Inf : first(fit.singular_values)/fit.singular_values[fit.rank]
    algebraic=fit.rank==length(candidates) && norm(fit.residual)<1e-6 && condition<1e8 &&
        (length(candidates)<3 || (third!==nothing && minimum(dims)<delta_s+3<maximum(dims)))
    used=third===nothing || length(candidates)<3 ? [descendant] : [descendant,third]
    unused=setdiff(vectors,used)
    raw_leak=sum(abs2,raw[unused,vacuum]);fit_leak=sum(abs2,fitted_lambda[unused,vacuum])
    accepted=algebraic && !isempty(unused) && fit_leak<=raw_leak+1e-8
    (;E0,alpha,delta_s,scalars,vectors,vacuum,singlet,descendant,third,
      target_dimensions=dims,raw=project(raw),fit_accepted=accepted,
      fit_coefficients=fitted,fit_residual=norm(fit.residual),fit_rank=fit.rank,
      fit_condition=condition,algebraic_fit_valid=algebraic,
      independent_vacuum_rows=length(unused),raw_unused_vacuum_leakage=raw_leak,
      fitted_unused_vacuum_leakage=fit_leak,
      fitted_calibration=abs(fitted_lambda[descendant,singlet]),
      improved=accepted ? project(fitted_lambda) : nothing,
      raw_scale=scale,raw_calibration=abs(raw[descendant,singlet]))
end

function run_pipeline(model,N,output;compressed=false,hw_route=:auto,dense_hw_limit=4096,
                      op_route=:stream,complete_sectors=compressed,dense_complete_limit=2048,
                      physical_parameters=nothing,tol=1e-8,atol=1e-7,initial_nev=12,
                      maxstates=160,maxiter=1200,maxspace=160,window_maxspace=nothing)
    mkpath(output);BLAS.set_num_threads(1)
    physics=normalize_physical_request(model,N,physical_parameters)
    timings=Dict{String,Float64}(); start=time()
    function measured(f,label)
        println((stage=label,event="start"));flush(stdout)
        t=time();local measured_value=f();timings[label]=time()-t
        println((stage=label,event="done",seconds=timings[label]));flush(stdout);measured_value
    end
    physics_record=Dict{String,Any}("schema_version"=>N8_PIPELINE_SCHEMA_VERSION,
        "model"=>model,"N"=>N)
    if model=="dqcp"
        merge!(physics_record,Dict("theta"=>physics.theta,"theta_source"=>physics.theta_source,
            "hamiltonian_terms"=>physics.hamiltonian_terms,
            "hamiltonian_coefficients"=>physics.hamiltonian_coefficients))
    else
        merge!(physics_record,Dict("U1"=>physics.U1,"h1"=>physics.h1,
            "parameter_source"=>physics.parameter_source,
            "hamiltonian_terms"=>physics.hamiltonian_terms,
            "hamiltonian_coefficients"=>physics.hamiltonian_coefficients))
    end
    expected_physical_status=model=="dqcp" && N==8 ? "not_passed" : "not_evaluated"
    base_summary=Dict{String,Any}("schema_version"=>N8_PIPELINE_SCHEMA_VERSION,
        "model"=>model,"N"=>N,"physical_request"=>physics_record,
        "pipeline_status"=>"running","overall_acceptance"=>"not_accepted",
        "physical_comparison_status"=>expected_physical_status,
        "created"=>string(now()),"timings"=>timings,"states"=>Dict{String,Any}(),
        "legacy_output_compatibility"=>
            "Schema-less legacy .jls results are not imported as verified states. O5 operator caches require matching physical, source, and environment fingerprints; stale or damaged entries are quarantined and regenerated automatically.",
        "scope"=>"Finite-N operator-basis diagnostics only; guarded windows are not a full Hilbert-space spectrum certification.")
    N == 8 && merge!(base_summary, n8_acceptance_record())
    if model=="dqcp" && N==8
        inventory=dqcp_n8_request_inventory(physics.theta,physics.theta_source)
        base_summary["dqcp_n8_physical_request_inventory"]=inventory
        base_summary["n8_legacy_sector_coverage_contract"]=dqcp_n8_legacy_sector_manifest()
        base_summary["physical_comparison_missing"]=inventory["physical_comparison_missing"]
        base_summary["q11_additional_gate_status"]="supplemental_incomplete"
        base_summary["q11_global_spectrum_status"]="not_run_all_ell_entrypoint_required"
        base_summary["q11_global_exact_L_branch_count_required"]=132
        base_summary["q11_global_exact_L_branch_count_computed"]=0
        base_summary["q11_global_reference_state_count_minimum"]=320
        base_summary["q11_global_reference_state_count_matched"]=0
        base_summary["q11_archived_per_state_spectrum_rows_available"]=false
        base_summary["q11_legacy_per_state_spectrum_reproducible_from_source"]=true
        base_summary["q11_legacy_per_state_spectrum_export_status"]="not_generated"
        base_summary["q11_legacy_diagnostic_comparison_status"]="not_run"
        base_summary["q11_legacy_derived_comparison_status"]="not_run"
        base_summary["q11_k_ope_exact_L_requests_required"]=4
        base_summary["q11_k_ope_exact_L_requests_computed"]=0
        base_summary["atlas_validation_coverage_status"]="not_run_separate"
        base_summary["n10_execution_gate"]="blocked_until_n8_raw240_q11_and_required_physical_gates_pass"
        base_summary["physical_comparison_note"]=
            "The four configured sectors are diagnostic requests only. Overall physical comparison remains not_passed until raw240, all eight q11 global all-ell spectra and applicable derived comparisons, the separate L=0/1 q11 K/OPE targets, the six-request channel mapping, independent J, and stress holdout pass. Atlas 1440 is reported separately and is not implied by raw240."
    elseif model=="o5"
        base_summary["scope_note"]="O5 is excluded from the DQCP physical comparison gate."
    end
    function state_summary(v)
        info=v.info; verification=get(info,:action_verification,nothing)
        solver=get(info,:solver_requested,(;method="unknown",tol=NaN,atol=NaN,maxiter=0,maxspace=0))
        verify_value(key,default)=isnothing(verification) ? default : getproperty(verification,key)
        Dict{String,Any}(
            "solved_state_count"=>length(v.E),
            "published_state_count"=>get(info,:published_state_count,length(v.E)),
            "guard_state_count"=>get(info,:guard_states,0),
            "window_status"=>string(get(info,:window_status,:not_windowed_initial)),
            "window_evidence_grade"=>string(get(info,:window_evidence_grade,:not_applicable)),
            "window_cutoff"=>toml_number_or_status(get(info,:window_cutoff,NaN)),
            "boundary_gap"=>toml_number_or_status(get(info,:boundary_gap,NaN)),
            "boundary_cluster_size"=>get(info,:boundary_cluster_size,0),
            "state_budget"=>get(info,:state_budget,0),
            "state_budget_reached"=>get(info,:state_budget_reached,false),
            "state_budget_exhausted"=>get(info,:state_budget_exhausted,false),
            "numerical_status"=>string(get(info,:numerical_status,:unknown)),
            "representation_status"=>string(get(info,:representation_status,:unknown)),
            "dimension_ok"=>verify_value(:dimension_ok,false),
            "full_dimension_ok"=>verify_value(:full_dimension_ok,false),
            "action_verification_route"=>string(verify_value(:verification_route,"not_available")),
            "action_basis_dimension"=>verify_value(:basis_dimension,0),
            "finite_ok"=>verify_value(:finite_ok,false),
            "max_norm_error"=>maximum(verify_value(:norm_errors,Float64[]);init=0),
            "orthogonality_defect"=>verify_value(:orthogonality_defect,NaN),
            "max_H_absolute_residual"=>verify_value(:max_h_absolute_residual,NaN),
            "max_H_relative_residual"=>verify_value(:max_h_relative_residual,NaN),
            "max_C2_full_action_residual"=>verify_value(:max_c2_residual,NaN),
            "H_absolute_residuals"=>verify_value(:h_absolute_residuals,Float64[]),
            "C2_full_action_residuals"=>verify_value(:c2_residuals,Float64[]),
            "energies"=>v.E,"C2_expectations"=>v.C2,
            "solver_requested_method"=>string(get(solver,:method,"unknown")),
            "solver_actual_method"=>string(get(info,:method,:unknown)),
            "requested_tol"=>toml_number_or_status(get(solver,:tol,NaN)),
            "requested_atol"=>toml_number_or_status(get(solver,:atol,NaN)),
            "requested_maxiter"=>get(solver,:maxiter,0),
            "requested_maxspace"=>get(solver,:maxspace,0))
    end
    function write_summary!(status,state_dict=Dict{String,Any}();extra=Dict{String,Any}())
        summary=copy(base_summary)
        summary["pipeline_status"]=string(status)
        summary["timings"]=copy(timings)
        summary["states"]=Dict(k=>state_summary(v) for (k,v) in state_dict)
        summary["total_wall_seconds"]=time()-start
        N == 8 && merge!(summary, n8_acceptance_record())
        merge!(summary,extra)
        open(io->TOML.print(io,summary;sorted=true),joinpath(output,"summary.toml"),"w")
        summary
    end
    write_summary!("running")
    operator_cache=model=="o5" ? joinpath(output,"operators") : nothing
    prepare,theta=try
        measured(()->model_preparation(model,N;operator_cache,compressed,
            hw_route,dense_hw_limit,physical_parameters=physics),"terms")
    catch err
        write_summary!("preparation_failed";extra=Dict("failure"=>sprint(showerror,err)))
        rethrow()
    end
    spaces=Dict{String,Any}()
    sector_specs=(("scalar",0,false),("descendant",1,false),
        ("stress",2,false),("vector",0,true))
    for (name,L,vector) in sector_specs
        spaces[name]=measured(()->prepare(L;vector),"prepare_"*name)
    end
    caches=Dict(k=>SpectrumCache(p.family) for (k,p) in spaces)
    function saved(s,key;filename=key,solver_requested=nothing)
        p=spaces[key]
        labels=independently_verified_labelled(s,p,theta)
        solver=isnothing(solver_requested) ?
            get(s.info,:solver_requested,(;method="cached_lowest!",tol,atol,maxiter,maxspace)) :
            solver_requested
        info=merge(labels.info,(solver_requested=solver,))
        labels=merge(labels,(;info))
        identity=sector_identity(p,model,N,theta,key)
        window=(;status=get(s.info,:window_status,:not_windowed_initial),
            evidence_grade=get(s.info,:window_evidence_grade,:not_applicable),
            cutoff=get(s.info,:window_cutoff,NaN),
            cutoff_state_count=get(s.info,:cutoff_state_count,length(labels.E)),
            published_state_count=get(s.info,:published_state_count,length(labels.E)),
            guard_states=get(s.info,:guard_states,0),
            boundary_gap=get(s.info,:boundary_gap,NaN),
            boundary_cluster_size=get(s.info,:boundary_cluster_size,0),
            state_budget=get(s.info,:state_budget,0),
            state_budget_reached=get(s.info,:state_budget_reached,false),
            state_budget_exhausted=get(s.info,:state_budget_exhausted,false))
        record=(;schema_version=N8_PIPELINE_SCHEMA_VERSION,record_type="n8-sector-spectrum",
            model,N,theta,physical_parameters=physics,physical_identity=identity,
            sector=key,dimension=size(labels.V,1),full_dimension=identity.full_dimension,
            basis_dimension=identity.basis_dimension,hamiltonian_terms=physics.hamiltonian_terms,
            hamiltonian_coefficients=physics.hamiltonian_coefficients,
            solver_requested=solver,solver_actual_method=get(s.info,:method,:unknown),
            window,published_indices=labels.published_indices,E=labels.E,V=labels.V,
            C2=labels.C2,C2_expectation_residuals=labels.C2_residuals,
            H_residuals=labels.residuals,
            H_absolute_residuals=labels.info.absolute_residuals,
            action_verification=labels.action_verification,
            legacy_output_compatibility="Schema-less legacy spectra are not accepted as independently verified inputs.")
        open(joinpath(output,filename*".jls"),"w") do io
            serialize(io,record)
        end
        labels
    end
    initial_states=Dict{String,Any}()
    for key in ("scalar","stress","descendant","vector")
        initial_states[key]=measured("initial_"*key) do
            p=spaces[key];k=min(initial_nev,size(first(p.family.terms),1))
            s=cached_lowest!(caches[key],theta;nev=k,tol,atol,maxiter,maxspace)
            saved(s,key;solver_requested=(;method="cached_lowest!",tol,atol,maxiter,maxspace))
        end
    end
    ss=initial_states["scalar"];st=initial_states["stress"]
    sc=verified_channel(ss,0);tc=verified_channel(st,0)
    if length(sc)<2 || isempty(tc)
        write_summary!("initial_channels_unavailable",initial_states;extra=Dict(
            "failure"=>"Independently verified initial S/stress Casimir channels are incomplete; no physical comparison was attempted."))
        return TOML.parsefile(joinpath(output,"summary.toml"))
    end
    E0=ss.E[first(sc)]; alpha=3/(st.E[first(tc)]-E0)
    deltaS=alpha*(ss.E[sc[2]]-E0)
    delta_target=max(5.5,deltaS+3.5)
    states=Dict{String,Any}()
    for key in ("scalar","descendant","stress","vector")
        if complete_sectors
            n=size(first(spaces[key].family.terms),1)
            method=n<=dense_complete_limit ? :dense : :iterative
            solver_request=(;method=string(method),tol,atol,maxiter=4000,maxspace=max(64,8n))
            raw=cached_lowest!(caches[key],theta;nev=n,tol,atol,method,
                maxiter=4000,maxspace=max(64,8n))
            raw=StateSet(raw.E,raw.V,raw.residuals;info=merge(raw.info,
                (window_status=:sector_basis_complete,
                 window_evidence_grade=:requested_operator_basis_complete,
                 published_state_count=length(raw.E),guard_states=0,
                 state_budget=n,state_budget_reached=true,state_budget_exhausted=false,
                 solver_requested=solver_request)))
            states[key]=measured(()->saved(raw,key;solver_requested=solver_request),"full_"*key)
        else
            cut=E0+(key=="descendant" ? delta_target : 4.5)/alpha
            raw=measured(()->cached_window(caches[key],theta,cut;initial=initial_nev,
                maxstates,tol,atol,maxiter,maxspace=window_maxspace),"window_solve_"*key)
            states[key]=saved(raw,key;solver_requested=raw.info.solver_requested)
        end
    end
    required_counts=Dict("scalar"=>2,"descendant"=>1,"stress"=>1,"vector"=>1)
    missing_channels=[string(key,":C2=",key=="vector" ? 2 : 0) for (key,nrequired) in required_counts
        if length(verified_channel(states[key],key=="vector" ? 2 : 0))<nrequired]
    bad_states=[key for key in keys(states) if
        states[key].info.numerical_status!=:passed ||
        states[key].info.representation_status!=:passed ||
        !(states[key].info.window_status in (:guarded_low_energy_window,:sector_basis_complete))]
    if !isempty(missing_channels) || !isempty(bad_states)
        failure=!isempty(bad_states) ? "window_or_action_validation_incomplete" : "requested_C2_channel_unavailable"
        write_summary!(failure,merge(copy(initial_states),states);extra=Dict(
            "missing_verified_channels"=>missing_channels,
            "states_with_incomplete_evidence"=>string.(bad_states),
            "physical_comparison_status"=>expected_physical_status,
            "failure"=>"No K/OPE analysis or physical acceptance was produced because every requested channel must pass full-action checks and the window evidence gate."))
        return TOML.parsefile(joinpath(output,"summary.toml"))
    end
    candidates=measured(()->physical_candidates(model,spaces["scalar"],spaces["descendant"];
                                                op_route),"generator")
    result=measured(()->scalar_projection(candidates,states["scalar"],states["descendant"],states["stress"],theta,model),"K_projection")
    phi=verified_channel(states["vector"],2)
    O=measured(()->vector_insertion(model,spaces["scalar"],spaces["vector"];op_route),
               "vector_insertion")
    v=states["vector"].V[:,first(phi)];s=states["scalar"]
    ope(a,b)=abs((v'*apply(O,b))/(v'*apply(O,a)))
    original=ope(s.V[:,result.vacuum],s.V[:,result.singlet])
    function matched_projection(r)
        Q=r.raw.lifted
        fv=abs2.(Q'*s.V[:,result.vacuum]);fs=abs2.(Q'*s.V[:,result.singlet])
        iv=argmax(fv);fs[iv]=0;is=argmax(fs)
        fv[iv]>0.5 && fs[is]>0.5 || error("K projection does not retain identified vacuum and S")
        (vacuum=iv,singlet=is,vacuum_fidelity=fv[iv],singlet_fidelity=fs[is])
    end
    matched=matched_projection(result)
    projected=ope(result.raw.lifted[:,matched.vacuum],result.raw.lifted[:,matched.singlet])
    if complete_sectors
        # Complete sectors: the expansion probes are identical by construction,
        # so they are reported as exact zero rather than re-run.
        expanded=states["descendant"];checked=result;matched_expanded=matched
        checked_ope=projected
        expanded_source=states["scalar"];source_checked=result;source_match=matched
        source_checked_ope=projected
        timings["expanded_target_window"]=0.0;timings["expanded_source_window"]=0.0
    else
        expanded=measured(()->saved(cached_window(caches["descendant"],theta,
            E0+(delta_target+1)/alpha;initial=initial_nev,maxstates,tol,atol,maxiter,
            maxspace=window_maxspace),"descendant";filename="descendant_expanded"),
            "expanded_target_window")
        if expanded.info.numerical_status!=:passed || expanded.info.representation_status!=:passed ||
           !(expanded.info.window_status in (:guarded_low_energy_window,:sector_basis_complete))
            write_summary!("expanded_target_window_incomplete",merge(copy(initial_states),states,
                Dict("descendant_expanded"=>expanded));extra=Dict(
                "physical_comparison_status"=>expected_physical_status,
                "failure"=>"Expanded target window failed the action or boundary evidence gate."))
            return TOML.parsefile(joinpath(output,"summary.toml"))
        end
        checked=scalar_projection(candidates,s,expanded,states["stress"],theta,model;raw_scale=result.raw_scale)
        matched_expanded=matched_projection(checked)
        checked_ope=ope(checked.raw.lifted[:,matched_expanded.vacuum],checked.raw.lifted[:,matched_expanded.singlet])
        expanded_source=measured(()->saved(cached_window(caches["scalar"],theta,
            E0+5.0/alpha;initial=initial_nev,maxstates,tol,atol,maxiter,
            maxspace=window_maxspace),"scalar";filename="scalar_expanded"),
            "expanded_source_window")
        if expanded_source.info.numerical_status!=:passed ||
           expanded_source.info.representation_status!=:passed ||
           !(expanded_source.info.window_status in (:guarded_low_energy_window,:sector_basis_complete))
            write_summary!("expanded_source_window_incomplete",merge(copy(initial_states),states,
                Dict("descendant_expanded"=>expanded,"scalar_expanded"=>expanded_source));extra=Dict(
                "physical_comparison_status"=>expected_physical_status,
                "failure"=>"Expanded source window failed the action or boundary evidence gate."))
            return TOML.parsefile(joinpath(output,"summary.toml"))
        end
        source_checked=scalar_projection(candidates,expanded_source,expanded,states["stress"],theta,model;raw_scale=result.raw_scale)
        source_match=matched_projection(source_checked)
        source_checked_ope=ope(source_checked.raw.lifted[:,source_match.vacuum],source_checked.raw.lifted[:,source_match.singlet])
    end
    training,holdouts=model=="o5" ?
        ([(U1=theta.U1+u,h1=theta.h1+h) for (u,h) in
            vcat([(u,h) for u in (-.003,0.,.003) for h in (-.003,0.,.003)],[(.0018,0.),(0.,.0018)])],
         [(U1=theta.U1+u,h1=theta.h1+h) for (u,h) in
            ((.001,-.001),(-.001,.001),(.0014,-.0008),(-.0013,.0006),(.0007,.0011),(-.0017,-.0012))]) :
        (theta.+[-.004,0.,.004],theta.+[-.0015,.0015])
    reuse=measured(()->exercise_reuse(spaces["scalar"].family,training,holdouts;nev=3,
        snapshot_nev=6,tol,atol,maxiter,maxspace),"cache_RBM_holdouts")
    # Track matched Casimir channels, excluding incomplete energy-boundary clusters.
    tracked=Dict{String,Any}()
    reuse_action_checks=Dict{String,Any}()
    if length(reuse.exact_states)>=2
        a=independently_verified_labelled(reuse.exact_states[1],spaces["scalar"],holdouts[1])
        b=independently_verified_labelled(reuse.exact_states[2],spaces["scalar"],holdouts[2])
        reuse_action_checks["holdout_1"]=a.action_verification
        reuse_action_checks["holdout_2"]=b.action_verification
        if a.info.numerical_status==:passed && a.info.representation_status==:passed &&
           b.info.numerical_status==:passed && b.info.representation_status==:passed
          for c in intersect(round.(Int,a.C2),round.(Int,b.C2))
            ia=verified_channel(a,c);ib=verified_channel(b,c)
            n=min(length(ia),length(ib),3)
            n>0 || continue
            # Only pair equal-size energy clusters within the same Casimir channel.
            groups(x,ids)=begin
                out=Vector{Int}[]
                for i in ids
                    if isempty(out) || abs(x.E[i]-x.E[first(last(out))])>
                        N8_PHYSICS_ACCEPTANCE.energy_cluster_tol
                        push!(out,[i])
                    else
                        push!(last(out),i)
                    end
                end
                filter(g->maximum(g)<length(x.E),out)
            end
            ga=groups(a,ia);gb=groups(b,ib)
            pairs=[(x,y) for (x,y) in zip(ga,gb) if length(x)==length(y)]
            isempty(pairs) && continue
            ar=StateSet(a.E,a.V,a.residuals;info=a.info)
            br=StateSet(b.E,b.V,b.residuals;info=b.info)
            alignment=track_subspaces(ar,br,pairs)
            tracked[string(c)]=Dict("principal_overlaps"=>alignment.overlaps,
                "reference_clusters"=>first.(pairs),"current_clusters"=>last.(pairs),
                "energy_matrix_offdiagonal_norm"=>norm(alignment.energy_matrix-Diagonal(diag(alignment.energy_matrix))))
          end
        end
    end
    run_states=merge(copy(initial_states),states)
    if !complete_sectors
        run_states["descendant_expanded"]=expanded
        run_states["scalar_expanded"]=expanded_source
    end
    sector_identities=Dict{String,Any}()
    for (key,p) in spaces
        chars=model=="dqcp" ? Dict("C"=>p.compact_characters.C,
            "X1"=>isnothing(p.compact_characters.X1) ? "not_requested" : p.compact_characters.X1,
            "X2"=>isnothing(p.compact_characters.X2) ? "not_requested" : p.compact_characters.X2,
            "X"=>p.compact_characters.X) : Dict{String,Any}()
        id=sector_identity(p,model,N,theta,key)
        sector_identities[key]=Dict{String,Any}(
            "sector_id"=>string(id.sector_id),"L"=>p.L,
            "two_L"=>model=="dqcp" ? p.two_L : 2*p.L,
            "full_dimension"=>id.full_dimension,"basis_dimension"=>id.basis_dimension,
            "q"=>[p.q1,p.q2],"compact_characters"=>chars,
            "hamiltonian_terms"=>physics.hamiltonian_terms,
            "hamiltonian_coefficients"=>physics.hamiltonian_coefficients)
    end
    summary=write_summary!("diagnostics_completed",run_states;extra=Dict{String,Any}(
        "overall_acceptance"=>"not_accepted",
        "physical_comparison_status"=>expected_physical_status,
        "physical_fit_accepted"=>model=="dqcp" && N==8 ? false : "not_evaluated",
        "fit_accepted"=>result.fit_accepted,
        "diagnostic_fit_accepted"=>result.fit_accepted,
        "fit_acceptance_scope"=>"K/OPE finite-N diagnostic only; it does not imply SO(5)/Atlas physical comparison acceptance.",
        "physical_comparison_missing"=>get(base_summary,"physical_comparison_missing",String[]),
        "theta"=>model=="dqcp" ? theta : string(theta),
        "theta_value"=>model=="dqcp" ? theta : "not_applicable",
        "compressed"=>compressed,"op_route"=>string(op_route),
        "flavour_hw"=>(() -> begin
            report=Dict{String,Any}()
            for p in values(spaces)
                hasproperty(p,:hw_report) && merge!(report,p.hw_report)
            end
            report
        end)(),
        "julia_threads"=>Threads.nthreads(),"blas_threads"=>BLAS.get_num_threads(),
        "dimensions"=>Dict(k=>size(first(p.family.terms),1) for (k,p) in spaces),
        "full_dimensions"=>Dict(k=>length(p.space) for (k,p) in spaces),
        "computed_sector_identities"=>sector_identities,
        "solver_tolerance"=>tol,"solver_absolute_tolerance"=>atol,
        "complete_sectors"=>complete_sectors,
        "source_delta_cut"=>complete_sectors ? "not_applicable" : 4.5,
        "target_delta_cut"=>complete_sectors ? "not_applicable" : delta_target,
        "expanded_target_delta_cut"=>complete_sectors ? "not_applicable" : delta_target+1,
        "vacuum_energy"=>E0,"alpha"=>alpha,"delta_s"=>result.delta_s,
        "energy_scale_convention"=>"alpha=3/(lowest L=2 C2=0 energy-E0); Delta_T=3 is imposed by calibration.",
        "ope_convention"=>"Absolute microscopic ratio abs(<phi|O|S>/<phi|O|vac>); no signed or continuum CFT OPE claim.",
        "fit_coefficients"=>result.fit_coefficients,"fit_residual"=>result.fit_residual,
        "fit_rank"=>result.fit_rank,"fit_condition"=>result.fit_condition,
        "algebraic_fit_valid"=>result.algebraic_fit_valid,
        "independent_vacuum_rows"=>result.independent_vacuum_rows,
        "raw_unused_vacuum_leakage"=>result.raw_unused_vacuum_leakage,
        "fitted_unused_vacuum_leakage"=>result.fitted_unused_vacuum_leakage,
        "fitted_calibration"=>result.fitted_calibration,
        "projection_vacuum_fidelity"=>matched.vacuum_fidelity,
        "projection_singlet_fidelity"=>matched.singlet_fidelity,"K2_threshold"=>0.25,
        "raw_calibration"=>result.raw_calibration,
        "raw_K2_eigenvalues"=>result.raw.projection.k2_eigenvalues,
        "raw_projected_gaps"=>result.raw.projection.states.E,
        "projection_H_residuals"=>result.raw.projection.states.info.absolute_residuals,
        "K2_target_window_difference"=>norm(result.raw.K2-checked.raw.K2),
        "ope_original"=>original,"ope_raw_projected"=>projected,
        "ope_expanded_target"=>checked_ope,
        "expanded_source_delta_cut"=>complete_sectors ? "not_applicable" : 5.0,
        "ope_expanded_source"=>source_checked_ope,
        "source_window_ope_difference"=>abs(source_checked_ope-projected),
        "source_window_singlet_fidelity"=>source_match.singlet_fidelity,
        "expanded_source_states"=>length(expanded_source.E),
        "expanded_target_states"=>length(expanded.E),
        "window_comparison"=>complete_sectors ?
            "Requested operator bases were solved completely; this does not certify the full Hilbert spectrum." :
            "Energy-degenerate clusters are extended and guard eigenpairs are retained; guard counts and boundary gaps are numerical evidence only.",
        "RBM"=>reuse.measurement,"matched_C2_principal_overlaps"=>tracked,
        "reuse_action_checks"=>Dict(k=>Dict("numerical_status"=>string(v.numerical_status),
            "representation_status"=>string(v.representation_status),
            "max_H_absolute_residual"=>v.max_h_absolute_residual,
            "max_C2_full_action_residual"=>v.max_c2_residual) for (k,v) in reuse_action_checks),
        "configured_diagnostic_requests"=>model=="dqcp" && N==8 ? 4 : "not_applicable",
        "legacy_requests_covered_by_verified_match"=>model=="dqcp" && N==8 ? 0 : "not_applicable",
        "legacy_k_ope_sector_requirement"=>model=="dqcp" && N==8 ? 6 : "not_applicable",
        "q11_additional_gate_status"=>model=="dqcp" && N==8 ? "supplemental_incomplete" : "not_applicable",
        "q11_global_sectors_required"=>model=="dqcp" && N==8 ? 8 : "not_applicable",
        "q11_global_sectors_computed"=>model=="dqcp" && N==8 ? 0 : "not_applicable",
        "q11_global_exact_L_branch_count_required"=>model=="dqcp" && N==8 ? 132 : "not_applicable",
        "q11_global_exact_L_branch_count_computed"=>model=="dqcp" && N==8 ? 0 : "not_applicable",
        "q11_global_reference_state_count_minimum"=>model=="dqcp" && N==8 ? 320 : "not_applicable",
        "q11_global_reference_state_count_matched"=>model=="dqcp" && N==8 ? 0 : "not_applicable",
        "q11_global_spectrum_status"=>model=="dqcp" && N==8 ? "not_run_all_ell_entrypoint_required" : "not_applicable",
        "q11_k_ope_exact_L_requests_required"=>model=="dqcp" && N==8 ? 4 : "not_applicable",
        "q11_k_ope_exact_L_requests_computed"=>model=="dqcp" && N==8 ? 0 : "not_applicable",
        "q11_archived_per_state_spectrum_rows_available"=>model=="dqcp" && N==8 ? false : "not_applicable",
        "q11_legacy_per_state_spectrum_reproducible_from_source"=>model=="dqcp" && N==8 ? true : "not_applicable",
        "q11_legacy_per_state_spectrum_export_status"=>model=="dqcp" && N==8 ? "not_generated" : "not_applicable",
        "q11_legacy_per_state_spectrum_comparison_status"=>model=="dqcp" && N==8 ? "not_run_requires_cluster_source_export" : "not_applicable",
        "q11_legacy_diagnostic_comparison_status"=>model=="dqcp" && N==8 ? "not_run" : "not_applicable",
        "q11_legacy_k2_derived_comparison_status"=>model=="dqcp" && N==8 ? "not_run" : "not_applicable",
        "q11_legacy_projected_ope_comparison_status"=>model=="dqcp" && N==8 ? "not_run" : "not_applicable",
        "independent_J_request_computed"=>model=="dqcp" && N==8 ? false : "not_applicable",
        "additional_stress_holdouts_computed"=>model=="dqcp" && N==8 ? false : "not_applicable",
        "legacy_discrete_sector_count_required"=>model=="dqcp" && N==8 ? 20 : "not_applicable",
        "legacy_discrete_sector_count_matched"=>model=="dqcp" && N==8 ? 0 : "not_applicable",
        "legacy_raw_row_count_required"=>model=="dqcp" && N==8 ? 240 : "not_applicable",
        "legacy_raw_row_count_tuple_multiplicity_matched"=>model=="dqcp" && N==8 ? 0 : "not_applicable",
        "atlas_validation_state_count_required"=>model=="dqcp" && N==8 ? 1440 : "not_applicable",
        "atlas_validation_state_count_compared"=>model=="dqcp" && N==8 ? 0 : "not_applicable",
        "atlas_validation_coverage_status"=>model=="dqcp" && N==8 ? "not_run_separate" : "not_applicable",
        "n8_legacy_coverage_gate"=>model=="dqcp" && N==8 ? "not_passed" : "not_applicable",
        "n8_legacy_extension_plan"=>model=="dqcp" && N==8 ?
            dqcp_n8_legacy_sector_manifest()["extension_plan"] : String[],
        "legacy_atlas_state_correspondence"=>"unverified; all rows are candidate references, not matched states.",
        "scope"=>"Native finite-N exact-L diagnostics; not a continuum extrapolation or full Hilbert-space spectrum certification."))
    if result.improved!==nothing
        imatch=matched_projection((raw=result.improved,))
        summary["improved"]=Dict("K2_eigenvalues"=>result.improved.projection.k2_eigenvalues,
            "projected_gaps"=>result.improved.projection.states.E,
            "projection_H_residuals"=>result.improved.projection.states.info.absolute_residuals,
            "vacuum_fidelity"=>imatch.vacuum_fidelity,"singlet_fidelity"=>imatch.singlet_fidelity,
            "ope"=>ope(result.improved.lifted[:,imatch.vacuum],result.improved.lifted[:,imatch.singlet]))
    end
    open(io->TOML.print(io,summary;sorted=true),joinpath(output,"summary.toml"),"w")
    open(joinpath(output,"projection.jls"),"w") do io
        serialize(io,(schema_version=N8_PIPELINE_SCHEMA_VERSION,
            record_type="n8-projection-diagnostics",model,N,theta,physical_parameters=physics,
            sector_identities,solver_tolerances=(;tol,atol),
            solver_actual_methods=Dict(k=>get(v.info,:method,:unknown) for (k,v) in states),
            raw_K=result.raw.K,raw_K2=Matrix(result.raw.K2),
            raw_projected_vectors=result.raw.lifted,projected_gaps=result.raw.projection.states.E,
            expanded_K2=Matrix(checked.raw.K2),source_expanded_K2=Matrix(source_checked.raw.K2),
            improved_K2=result.improved===nothing ? nothing : Matrix(result.improved.K2),
            improved_projected_vectors=result.improved===nothing ? nothing : result.improved.lifted,
            legacy_output_compatibility="Schema-less legacy projections are not imported as verified outputs."))
    end
    println((stage="diagnostics_completed",model,N,physical_comparison_status=expected_physical_status,output));summary
end

if abspath(PROGRAM_FILE)==@__FILE__
    model=ARGS[1];N=length(ARGS)>=2 ? parse(Int,ARGS[2]) : 8
    model in ("dqcp","o5") || error("model must be dqcp or o5")
    output=length(ARGS)>=3 ? abspath(ARGS[3]) : joinpath(@__DIR__,"..","results","n8_"*model)
    mode=length(ARGS)>=4 ? ARGS[4] : "full"
    mode in ("full","compressed") || error("mode must be full or compressed")
    route=length(ARGS)>=5 ? Symbol(ARGS[5]) : :auto
    route in (:auto,:dense,:iter) || error("hw route must be auto, dense or iter")
    ops=length(ARGS)>=6 ? Symbol(ARGS[6]) : :stream
    ops in (:stream,:materialize) || error("operator route must be stream or materialize")
    sectors=length(ARGS)>=7 ? Symbol(ARGS[7]) : (mode=="compressed" ? :complete : :windowed)
    sectors in (:complete,:windowed) || error("sector mode must be complete or windowed")
    run_pipeline(model,N,output;compressed=mode=="compressed",hw_route=route,op_route=ops,
                 complete_sectors=sectors==:complete)
end
