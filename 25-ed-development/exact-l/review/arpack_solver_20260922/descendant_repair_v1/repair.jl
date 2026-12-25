# Recover only missing directions from immutable accepted checkpoints.
using SHA,Serialization,LinearAlgebra,TOML,Random,Dates
length(ARGS)==5 || error("Usage: repair.jl FROZEN DATA MODE INPUT NEW_OUTPUT")
const FROZEN=abspath(ARGS[1]);const DATA=abspath(ARGS[2]);const MODE=ARGS[3]
const INPUT=abspath(ARGS[4]);const OUT=abspath(ARGS[5])
const PIPELINE_SHA="cf0054e5a1a77eca045b5fbcefd58e218ed0fe131a6639af134574104369dbe8"
const TOWER_SHA="923d06d96356e34e33b9cd5c77f3c49c4e9b33b3dcc68ca74ccce028f2e56299"
hashfile(p)=bytes2hex(open(sha256,p))
pipeline=joinpath(FROZEN,"research/N10_arpack_target_20260922/pipeline.jl")
hashfile(pipeline)==PIPELINE_SHA || error("Frozen pipeline identity changed")
include(pipeline)
INPUT!=OUT || error("Refusing original result directory")
ispath(OUT) && !isempty(readdir(OUT)) && error("Refusing nonempty candidate output")
mkpath(OUT);mkpath(joinpath(OUT,"telemetry"));BLAS.set_num_threads(1)
const DENSE_THREADS=parse(Int,get(ENV,"REPAIR_DENSE_BLAS_THREADS","8"))
const HZ=parse(Float64,read(`getconf CLK_TCK`,String));const PHASES=Dict{String,Any}()
include("helpers.jl")

function saved_chunks(b,target,fp)
    progress=TOML.parsefile(joinpath(INPUT,"basis_progress.toml"))
    progress["target_rank"]==target || error("Checkpoint target differs from branching")
    files=filter(f->occursin(r"^columns_\d+_\d+\.jls$",f),readdir(joinpath(INPUT,"basis_chunks")))
    sort!(files;by=f->parse(Int,match(r"^columns_(\d+)_",f).captures[1]))
    W=zeros(b.dim,target);nextcol=1;manifest=Dict{String,Any}[];factor_sha=hashfile(fp)
    for file in files
        path=joinpath(INPUT,"basis_chunks",file);sha=hashfile(path);chunk=deserialize(path)
        named=match(r"^columns_(\d+)_(\d+)\.jls$",file);named_first,named_last=parse.(Int,named.captures)
        chunk.columns isa UnitRange{Int} && chunk.columns==(named_first:named_last) || error("Checkpoint filename/range is not exact contiguous columns")
        first(chunk.columns)==nextcol || error("Checkpoint ranges have a gap/overlap")
        last(chunk.columns)<=progress["rank_checkpointed"] || error("Uncommitted checkpoint outside progress")
        chunk.source_dimension==b.dim && chunk.target_rank==target && chunk.N==10 && chunk.L==1 || error("Checkpoint sector mismatch")
        chunk.root_factor_sha256==factor_sha || error("Checkpoint root provenance mismatch")
        size(chunk.W)==(b.dim,length(chunk.columns)) || error("Checkpoint block shape mismatch")
        W[:,chunk.columns].=chunk.W;nextcol=last(chunk.columns)+1
        push!(manifest,Dict("file"=>file,"sha256"=>sha,"first"=>first(chunk.columns),"last"=>last(chunk.columns)))
        println("CHUNK_ACCEPTED through=$(nextcol-1)");flush(stdout)
    end
    retained=nextcol-1
    retained==progress["rank_checkpointed"]==23040 || error("Unexpected saved rank; inspect before proceeding")
    target-retained==98 || error("Unexpected missing range")
    W,retained,progress,manifest
end

function context()
    small=MODE=="small"
    if small
        report=TOML.parsefile(joinpath(INPUT,"report.toml"));lift=deserialize(joinpath(INPUT,"lift_payload.jls"))
        b=lift.basis;Q=lift.Q;tp=report["group_tower_path"];fp=joinpath(INPUT,"root_factors_singlet_L1.jls")
        tower=deserialize(tp);original=deserialize(joinpath(INPUT,"reduced.jls"));W=copy(original.W)
        target=size(W,2);retained=target-2;retained>0 || error("Small target too small")
        W[:,retained+1:end].=0;progress=Dict("checks"=>report["checks"]);manifest=Dict{String,Any}[]
        reference=eigvals(Hermitian(original.Hd-.8904*original.Hp))
        hashfile(tp)==report["group_tower_sha256"] && hashfile(fp)==report["group_factor_sha256"] || error("Small provenance mismatch")
    else
        MODE=="repair" || error("Unknown mode")
        smallreport=TOML.parsefile(ENV["REPAIR_SMALL_REPORT"])
        smallreport["status"]=="PASS_SMALL_DESCENDANT_RECOVERY" || error("Small recovery fixture missing")
        smallreport["N"]==6 && smallreport["L"]==1 || error("Wrong small regression sector")
        smallreport["repair_provenance"]["driver_sha256"]==hashfile(@__FILE__) &&
            smallreport["repair_provenance"]["helpers_sha256"]==hashfile(joinpath(@__DIR__,"helpers.jl")) || error("Small pass belongs to different recovery source")
        fp=joinpath(DATA,"root_factors/root_factors_singlet_L1.jls")
        bp=joinpath(DATA,"characters_basis/characters_singlet_L1.jls");b=deserialize(bp)
        tp=joinpath(DATA,"coefficients/tower.jls");qp=joinpath(DATA,"coefficients/coefficients.jls")
        hashfile(tp)==TOWER_SHA==b.report["tower_sha256"] || error("Frozen tower mismatch")
        hashfile(fp)==b.report["factor_sha256"] && hashfile(qp)==b.report["Q_sha256"] || error("Root/Q identity mismatch")
        tower=deserialize(tp);Q=deserialize(qp).Q
        rows=singlet_spectrum(joinpath(FROZEN,"research/N10_group_theory_20260921/local_branching.json"),1,-1)
        target=only(row["multiplicity"] for row in rows if row["casimir"]==0)
        target==23138 && sum(row["multiplicity"] for row in rows)==b.dim || error("Independent character rank mismatch")
        W,retained,progress,manifest=saved_chunks(b,target,fp);reference=Float64[]
        report=Dict{String,Any}("N"=>10,"L"=>1,"C"=>-1,"X"=>1,"target_rank"=>target,
            "sector"=>"descendant","q1"=>0,"q2"=>0,"C2"=>0.,"source_dimension"=>b.dim,
            "group_factor_sha256"=>hashfile(fp),"local_Q_sha256"=>hashfile(qp),
            "group_tower_sha256"=>hashfile(tp),"group_tower_path"=>tp,"root_factor_path"=>fp,
            "character_basis_path"=>bp,"local_Q_path"=>qp,"preflight"=>TOML.parsefile(joinpath(INPUT,"preflight.toml")))
    end
    b.report["N"]==tower.N==(small ? 6 : 10) && b.report["L"]==1 && b.report["C"]==-1 && b.report["X"]==1 || error("Wrong descendant characters")
    K=SingletGram(b,load_root_factors(fp))
    order=if small
        km=zeros(b.dim,b.dim);x=zeros(b.dim);y=similar(x)
        for j=1:b.dim;fill!(x,0);x[j]=1;mul!(y,K,x);km[:,j].=y;end
        norm(km-km')<2e-8 || error("Small K symmetry failed")
        vals=eigvals(Hermitian(km));count(v->abs(v)<1e-8,vals)==target || error("Small root rank mismatch")
        sort!(unique(round.([v for v in vals if v>1e-8];digits=7));rev=true)
    else
        sort!(unique([Float64(row["casimir"]) for row in rows if row["casimir"]>0]);rev=true)
    end
    report["repair_provenance"]=Dict("source_job"=>small ? 2715 : 2721,"source_directory"=>INPUT,
        "retained_rank"=>retained,"missing_rank"=>target-retained,"frozen_pipeline_sha256"=>PIPELINE_SHA,
        "driver_sha256"=>hashfile(@__FILE__),"helpers_sha256"=>hashfile(joinpath(@__DIR__,"helpers.jl")),
        "chunk_manifest"=>manifest,"original_extraction_checks"=>progress["checks"],
        "original_failure"=>"Combined physical root/projector gate; failing final numerical values were not logged")
    !small && (report["repair_provenance"]["checkpoint_progress_sha256"]=hashfile(joinpath(INPUT,"basis_progress.toml")))
    if !small
        report["repair_provenance"]["small_report_path"]=abspath(ENV["REPAIR_SMALL_REPORT"])
        report["repair_provenance"]["small_report_sha256"]=hashfile(ENV["REPAIR_SMALL_REPORT"])
    end
    W,retained,K,b,Q,tower,report,order,reference
end

function normalize_against(Y,W,rank;rank_threshold=1e-10)
    dense() do
        previous=view(W,:,1:rank)
        for _=1:2;Y.-=previous*(previous'*Y);end
        f=svd!(Y;full=false);selected=findall(>(rank_threshold),f.S)
        copy(f.U[:,selected]),copy(f.S[selected])
    end
end

function complete!(W,rank,K,order;batch=16)
    target=size(W,2);rng=MersenneTwister(27210098);records=Dict{String,Any}[];attempts=0
    while rank<target
        attempts+=1;attempts<=32 || error("Bounded missing-direction recovery exhausted")
        # Keep a16-column Gaussian sketch even for the final2 directions.
        # Select the strongest remaining directions before normalized polish.
        width=batch;Y=randn(rng,size(W,1),width);Z=similar(Y)
        for j=1:width;project!(view(Z,:,j),K,view(Y,:,j),order;record=false);end
        V,s=normalize_against(Z,W,rank)
        isempty(s) && continue
        take=min(length(s),target-rank);V=V[:,1:take];s=s[1:take]
        # Once candidate directions have unit norm, remove amplified unwanted
        # representations before a final reorthogonalization/normalization.
        for pass=1:2
            Y=similar(V)
            for j in axes(V,2);project!(view(Y,:,j),K,view(V,:,j),order;record=false);end
            V,sv=normalize_against(Y,W,rank;rank_threshold=.99)
            length(sv)==length(s) || error("Normalized candidate lost target rank during reprojection")
        end
        rr=roots(K,V,collect(axes(V,2)));idem=Float64[];temp=zeros(size(W,1))
        for j in axes(V,2);project!(temp,K,view(V,:,j),order;record=false);push!(idem,norm(temp-view(V,:,j)));end
        maximum(rr)<2e-11 && maximum(idem)<2e-8 || error("Reconstructed columns fail unchanged physical root/projector gates")
        take=size(V,2);W[:,rank+1:rank+take].=V;rank+=take
        push!(records,Dict("rank"=>rank,"root_max"=>maximum(rr),"projector_idempotency_max"=>maximum(idem),"prepolish_singular_min"=>minimum(s)))
        serialize(joinpath(OUT,"new_columns_$(rank-take+1)_$rank.jls"),(columns=rank-take+1:rank,W=V))
        println("RECOVERED rank=$rank target=$target root=$(maximum(rr))");flush(stdout)
    end
    records
end

function main()
    W,retained,K,b,Q,tower,report,order,reference=phase("load_hash_and_reconstruct_checkpoint") do;context();end
    target=size(W,2);small=MODE=="small"
    prefixgram=phase("retained_prefix_Gram_check") do;gram_error(view(W,:,1:retained));end
    prefixgram<2e-8 || error("Saved prefix Gram failed")
    report["repair_provenance"]["retained_prefix_Gram_frobenius"]=prefixgram
    if small
        z=randn(MersenneTwister(27),size(W,1));V=view(W,:,1:retained)
        for _=1:2;z.-=V*(V'*z);end;normalize!(z)
        W[:,retained].=cos(1e-5).*view(W,:,retained).+sin(1e-5).*z
        rootnorm(K,view(W,:,retained))>1e-7 || error("Small fixture failed to inject membership contamination")
    end
    before=phase("every_retained_root_before") do;roots(K,W,collect(1:retained));end
    selected=sort!(unique(vcat(collect(max(1,retained-255):retained),findall(>(2e-11),before))))
    length(selected)<=4096 || error("Retained-basis polish exceeds finite4096-column cap")
    polished=phase("polish_retained_tail_and_outliers") do;polish!(view(W,:,1:retained),K,order,selected);end
    recovered=phase("recover_missing_directions") do;complete!(W,retained,K,order);end
    after=phase("every_complete_basis_root") do;roots(K,W,collect(1:target));end
    maximum(after)<=5e-11 || error("Complete-basis root quality failed")
    gram=phase("full_Gram_check") do;gram_error(W);end;gram<2e-8 || error("Complete Gram failed")
    report["repair"]=Dict("selected_retained_columns"=>selected,"polished_blocks"=>polished,"recovered_blocks"=>recovered,
        "all_root_before_max"=>maximum(before),"all_root_after_max"=>maximum(after),"all_root_after_frobenius"=>norm(after))
    merge!(report,Dict("rank"=>target,"independent_basis_constructed"=>true,"Hamiltonian_constructed"=>false,
        "status"=>"PASS_COMPLETE_TARGET_BASIS","orthogonality_frobenius"=>gram,
        "checks"=>[Dict("rank"=>target,"root_max"=>maximum(after),"scope"=>"Every complete recovered basis column checked")],
        "scope"=>"Complete character rank restored from immutable checkpoints; all-column root and full Gram witnesses refreshed"))
    serialize(joinpath(OUT,"basis.jls"),(W=W,report=report));write_report(OUT,report)
    serialize(joinpath(OUT,"root_witnesses.jls"),(before=before,after=after))
    source=phase("physical_source_setup") do;D.build_sector(tower.N;two_L=2,q1=0,q2=0,tower);end
    if small
        c2max=phase("small_every_column_original_Casimir") do
            C=D.so5_casimir(source;parallel=true);raw=zeros(source.dim);cy=similar(raw);maximum_error=0.
            for j in axes(W,2)
                raw_lift!(raw,source,Q,b,view(W,:,j));abs(norm(raw)-1)<2e-8 || error("Original lift norm failed")
                mul!(cy,C,raw);maximum_error=max(maximum_error,norm(cy))
            end
            maximum_error<2e-8 || error("Independent original Casimir failed");maximum_error
        end
        report["original_exactL_C2_max_column_residual"]=c2max
    end
    phase("unchanged_full_components_ARPACK_original_space_gates") do
        finish_target(OUT,W,report,b,Q,source;coupling=small ? -.8904 : -.9437)
    end
    if small
        p=deserialize(joinpath(OUT,"reduced.jls"));err=maximum(abs.(eigvals(Hermitian(p.Hd-.8904*p.Hp))-reference))
        err<2e-8 || error("Small complete spectrum changed")
        report["repair"]["full_spectrum_error"]=err;report["status"]="PASS_SMALL_DESCENDANT_RECOVERY"
    end
    write_report(OUT,report)
end
try;main();telemetry("PASS");catch err;telemetry("FAIL",sprint(showerror,err));rethrow();end
