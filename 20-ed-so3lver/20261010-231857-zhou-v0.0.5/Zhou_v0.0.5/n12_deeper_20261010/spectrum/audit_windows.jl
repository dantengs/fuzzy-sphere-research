# Metadata/index audit only: never deserialize the D-by-k eigenvector payloads.
# julia --startup-file=no audit_windows.jl ROOT OUT [expected_nev=40] [allow_lowN=0]
using Serialization, SHA, TOML, Printf
const RUNNER_SHA="b451780d497d28b4275abc69e26e41aec601fb9ed05a1879cf0341e94dfbe41a"
const PACKAGE_SHA="673810c166db112aa57c4ec0f28ed744c65745e77154b250f960d494371db3f1"
const COMP_SHA="93765825d833e466eddbb067b9a3548eb1f9d1fb8f85cf6891d99ccb5f3ce600"
const G=1.0092383457693275
const BLOCKS=vcat([(0,0,l) for l in 0:3],[(0,1,l) for l in 0:2])
hashfile(p)=open(io->bytes2hex(sha256(io)),p)
key(a,b,l)="s$(a)_s$(b)_L$(l)"
function checked_small(dir;index=false)
    filename=index ? "index.jls" : "payload.jls"
    checksum=index ? "index.sha256.txt" : "sha256.txt"
    file=joinpath(dir,filename);h=hashfile(file)
    h==strip(read(joinpath(dir,checksum),String))||error("SHA mismatch: $file")
    (open(deserialize,file),h)
end
function atomic_new(path,text)
    ispath(path)&&error("Refuse audit overwrite: $path")
    mkpath(dirname(path));tmp=tempname(dirname(path));write(tmp,text);mv(tmp,path)
end
function audit(root,out,nev,allow_low)
    root=abspath(root);out=abspath(out)
    (out==root||startswith(out,root*string(Base.Filesystem.path_separator)))&&error("Audit output must be outside immutable spectrum root")
    run,rsha=checked_small(joinpath(root,"run.ckpt"));m=run.meta
    m.nm==12 ? (m.g==G&&nev==40||error("Production audit requires accepted N12 g and minimum40")) :
        (allow_low&&m.nm in (4,6)&&m.g==.95||error("Explicit N4/N6 .95 audit only"))
    m.nev==nev&&m.runner_sha==RUNNER_SHA&&m.package_sha==PACKAGE_SHA&&m.comp_sha==COMP_SHA||error("Run source/minimum identity mismatch")
    m.issymmetric===true&&m.element_type=="Float64"||error("Unexpected numerical contract")
    m.nev_policy=="minimum; terminal-gap retry nev+4 and nev+8 only after numerical gates"||error("Unknown window policy")
    m.basis_origin.g_independent===true||error("Unapproved basis import")
    basis_sha=strip(read(joinpath(root,"segment_spaces.ckpt","sha256.txt"),String))
    basis_sha==m.basis_origin.payload_sha||error("Basis sidecar/origin mismatch")
    witness=TOML.parsefile(joinpath(root,"basis_import.toml"))
    witness["old_eigenstates_imported"]===false&&witness["g_independent_basis_only"]===true||error("Basis witness permits old-state import")
    witness["N"]==m.nm&&witness["new_g"]==m.g&&witness["new_runner_sha256"]==RUNNER_SHA&&witness["original_basis_payload_sha256"]==basis_sha||error("Basis witness identity mismatch")
    blocks=Dict{String,Any}();data=Dict{String,Any}();raw=IOBuffer()
    println(raw,"block,original_index,energy,C2,H_residual,C2_residual,state_norm,eigenpayload_sha256")
    for (a,b,l) in BLOCKS
        k=key(a,b,l);dir=joinpath(root,"blocks",k)
        idx,isha=checked_small(joinpath(dir,"eig.ckpt");index=true)
        diag,dsha=checked_small(joinpath(dir,"result_h.ckpt"))
        dim=idx.dim;E=idx.energy;rows=diag.rows
        idx.meta==(run=m,stage="eig",si=a,sj=b,l=l,dim=dim)||error("Index run/block identity mismatch: $k")
        diag.meta==(run=m,stage="result",si=a,sj=b,l=l,check_h=true)||error("Diagnostic run/block mismatch: $k")
        diag.dim==dim&&idx.vector_shape==(dim,length(E))&&idx.vector_type=="Float64"||error("Vector shape/type contract: $k")
        length(rows)==length(E)&&0<length(E)<=dim&&issorted(E)&&all(isfinite,E)||error("Invalid full saved window: $k")
        all(rows[j].energy==E[j]&&(rows[j].si,rows[j].sj,rows[j].l)==(a,b,l) for j in eachindex(E))||error("Index/diagnostic coordinate mismatch: $k")
        idx.actual_requested==diag.actual_requested&&idx.actual_requested in unique(min.([nev,nev+4,nev+8],dim))||error("Actual requested count mismatch: $k")
        length(E)>=idx.actual_requested||error("Insufficient converged states: $k")
        all(isfinite(r.rh)&&0<=r.rh<=1e-6&&isfinite(r.rc)&&0<=r.rc<=1e-6&&isfinite(r.c2)&&abs(r.c2-round(r.c2))<1e-5&&isfinite(r.norm)&&abs(r.norm-1)<=1e-6 for r in rows)||error("Hard H/C2/norm gate: $k")
        maxh=maximum(r.rh for r in rows);tol=max(1e-6,10maxh)
        gap=length(E)>1 ? E[end]-E[end-1] : Inf;complete=length(E)==dim
        # Numerical quality is a hard gate; incomplete angular coverage below is not.
        complete||gap>tol||error("WINDOW_COVERAGE: saved terminal gap is not closed: $k")
        idx.boundary_gap==gap&&diag.boundary_gap==gap||error("Producer boundary gap mismatch: $k")
        eigenfile=joinpath(dir,"eig.ckpt","payload.jls")
        esha=hashfile(eigenfile)
        esha==strip(read(joinpath(dirname(eigenfile),"sha256.txt"),String))||error("Eigenvector payload SHA mismatch: $k")
        blocks[k]=Dict("dimension"=>dim,"producer_minimum_nev"=>nev,"actual_requested"=>idx.actual_requested,"saved_count"=>length(E),
            "full_Hilbert_space"=>complete,"terminal_gap"=>gap,"terminal_gap_tolerance"=>tol,"maximum_energy"=>maximum(E),
            "maximum_H_residual"=>maxh,"maximum_C2_residual"=>maximum(r.rc for r in rows),"eigenpayload_sha256"=>esha,
            "eigenpayload_bytes"=>filesize(eigenfile),"index_sha256"=>isha,"diagnostic_sha256"=>dsha)
        data[k]=(E=E,rows=rows,maxh=maxh,complete=complete)
        for j in eachindex(E)
            r=rows[j];@printf(raw,"%s,%d,%.17g,%.17g,%.17g,%.17g,%.17g,%s\n",k,j,E[j],r.c2,r.rh,r.rc,r.norm,esha)
        end
    end
    cover=IOBuffer();println(cover,"source_block,original_index,C2,energy,target_block,target_saved_ceiling,guard_padding,guarded_target_frontier,coverage_status,matching_lower_target_count")
    statecounts=Dict("complete"=>0,"unresolved"=>0);scalar=Dict("all_complete"=>0,"all_unresolved"=>0,"nonvacuum_singlet_complete"=>0,"nonvacuum_singlet_unresolved"=>0)
    for (a,b,l) in [(0,0,0),(0,0,1),(0,0,2),(0,1,1)]
        k=key(a,b,l);s=data[k];targets=l==0 ? [1] : collect(l-1:l+1)
        for j in eachindex(s.E)
            closed=true
            for lt in targets
                tk=key(a,b,lt);t=data[tk];padding=max(1e-8,10*(s.maxh+t.maxh))
                frontier=t.complete ? Inf : maximum(t.E)-padding
                ok=t.complete||frontier>s.E[j]+1e-8;closed&=ok
                cnt=count(q->abs(q.c2-s.rows[j].c2)<1e-5&&q.energy<s.E[j]-padding,t.rows)
                @printf(cover,"%s,%d,%.17g,%.17g,%s,%.17g,%.17g,%.17g,%s,%d\n",k,j,s.rows[j].c2,s.E[j],tk,maximum(t.E),padding,frontier,ok ? "complete_saved_lowering_window" : "unresolved_target_energy_frontier",cnt)
            end
            statecounts[closed ? "complete" : "unresolved"]+=1
            if (a,b,l)==(0,0,0)
                scalar[closed ? "all_complete" : "all_unresolved"]+=1
                if abs(s.rows[j].c2)<1e-5&&j!=1;scalar[closed ? "nonvacuum_singlet_complete" : "nonvacuum_singlet_unresolved"]+=1;end
            end
        end
    end
    report=Dict("schema"=>"deeper-k40-index-audit-v1","status"=>"passed_numerical_and_provenance_gates_with_explicit_coverage_statuses",
        "N"=>m.nm,"g"=>m.g,"producer_minimum_nev"=>nev,"run_sha256"=>rsha,"basis_payload_sha256"=>basis_sha,
        "basis_validation_scope"=>"Origin plus sidecar and prepare witness; this audit does not rehash/deserialise basis. Frozen producer prepare performs full basis hash.",
        "eigenvectors_deserialized"=>false,"eigenpayload_full_SHA_checked"=>true,"runner_sha256"=>RUNNER_SHA,"package_sha256"=>PACKAGE_SHA,
        "audit_script_sha256"=>hashfile(@__FILE__),"total_saved_states"=>sum(v["saved_count"] for v in values(blocks)),
        "blocks"=>blocks,"source_state_angular_coverage"=>statecounts,"scalar_coverage"=>scalar,
        "interpretation"=>"Coverage is a necessary saved-window condition, not a primary or CFT certification. Unresolved higher states remain usable for raw OPE; do not put them into certified KK projection. No S-prime names inferred from energy rank.")
    mkpath(out);atomic_new(joinpath(out,"raw_states.csv"),String(take!(raw)));atomic_new(joinpath(out,"angular_coverage.csv"),String(take!(cover)))
    report["raw_states_sha256"]=hashfile(joinpath(out,"raw_states.csv"));report["angular_coverage_sha256"]=hashfile(joinpath(out,"angular_coverage.csv"))
    io=IOBuffer();TOML.print(io,report;sorted=true);atomic_new(joinpath(out,"window_audit.toml"),String(take!(io)))
    println("AUDIT_PASSED saved=",report["total_saved_states"]," scalar_coverage=",scalar," root=",root)
    report
end
if abspath(PROGRAM_FILE)==abspath(@__FILE__)
    length(ARGS) in 2:4||error("Usage: audit_windows.jl ROOT OUT [expected_nev=40] [allow_lowN=0]")
    audit(ARGS[1],ARGS[2],length(ARGS)>=3 ? parse(Int,ARGS[3]) : 40,length(ARGS)>=4&&ARGS[4]=="1")
end
