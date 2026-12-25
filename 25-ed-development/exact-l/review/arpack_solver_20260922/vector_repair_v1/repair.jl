# Independent candidate: all frozen builders and original vector2722 outputs
# remain read-only. Repair accepted nearly-dependent columns, never rerun the
# original Gaussian range extraction or weaken a physical tolerance.
using SHA,Serialization,LinearAlgebra,TOML,Random,Dates
length(ARGS)>=5 || error("Usage: repair.jl FROZEN_CODE GROUP_DATA MODE INPUT OUTPUT [DIAGNOSTIC_REPORT]")
const FROZEN=abspath(ARGS[1]);const DATA=abspath(ARGS[2]);const MODE=ARGS[3]
const INPUT=abspath(ARGS[4]);const OUT=abspath(ARGS[5])
const PIPELINE_SHA="cf0054e5a1a77eca045b5fbcefd58e218ed0fe131a6639af134574104369dbe8"
const VECTOR_SHA="0a1396c514a12d3b5a714cd579bd2533ff9a5e8e734e70f9ec6ca269deab6f99"
const TOWER_SHA="923d06d96356e34e33b9cd5c77f3c49c4e9b33b3dcc68ca74ccce028f2e56299"
hashfile(p)=bytes2hex(open(sha256,p))
pipeline=joinpath(FROZEN,"research/N10_arpack_target_20260922/pipeline.jl")
hashfile(pipeline)==PIPELINE_SHA || error("Frozen pipeline identity changed")
hashfile(joinpath(dirname(pipeline),"vector_gram.jl"))==VECTOR_SHA || error("Frozen vector Gram changed")
include(pipeline)
INPUT!=OUT || error("Refusing original result directory")
ispath(OUT) && !isempty(readdir(OUT)) && error("Refusing nonempty candidate output")
mkpath(OUT);mkpath(joinpath(OUT,"telemetry"))
BLAS.set_num_threads(1)
const DENSE_THREADS=parse(Int,get(ENV,"REPAIR_DENSE_BLAS_THREADS","8"))
const HZ=parse(Float64,read(`getconf CLK_TCK`,String))
const PHASES=Dict{String,Any}()

function cpu_snapshot()
    s=read("/proc/self/stat",String);fields=split(s[findlast(')',s)+2:end])
    cpu=(parse(Float64,fields[12])+parse(Float64,fields[13]))/HZ
    elapsed=parse(Float64,first(split(read("/proc/uptime",String))))-parse(Float64,fields[20])/HZ
    (cpu_seconds=cpu,wall_seconds=elapsed,peak_rss_bytes=Sys.maxrss())
end
function phase(f,name)
    t=time();before=cpu_snapshot();println("REPAIR_PHASE_START $name");flush(stdout)
    try
        return f()
    finally
        after=cpu_snapshot();PHASES[name]=Dict("wall_seconds"=>time()-t,
            "cpu_seconds"=>after.cpu_seconds-before.cpu_seconds,"peak_rss_bytes"=>after.peak_rss_bytes)
        println("REPAIR_PHASE_END $name ",PHASES[name]);flush(stdout)
    end
end
function dense(f)
    previous=BLAS.get_num_threads();BLAS.set_num_threads(DENSE_THREADS)
    try;f();finally;BLAS.set_num_threads(previous);end
end
jsonstr(s)= "\""*replace(string(s),"\\"=>"\\\\","\""=>"\\\"","\n"=>"\\n")*"\""
function telemetry(status,detail="")
    c=cpu_snapshot();r=Dict("status"=>status,"mode"=>MODE,"wall_seconds"=>c.wall_seconds,
        "cpu_seconds"=>c.cpu_seconds,"peak_rss_bytes"=>c.peak_rss_bytes,"phases"=>PHASES,
        "failed_source_job"=>2722,"failed_source_cpu_lower_bound_seconds"=>72653.18,
        "failed_source_wall_lower_bound_seconds"=>6567.77,"detail"=>detail,
        "scope"=>"Repair process CPU/wall/RSS includes Julia startup; failed job2722 remains an additional cost")
    open(io->TOML.print(io,r),joinpath(OUT,"telemetry/resources.toml"),"w")
    open(joinpath(OUT,"telemetry/resources.json"),"w") do io
        print(io,"{",join([jsonstr(k)*":"*(v isa Number ? string(v) : jsonstr(v)) for (k,v) in r if k!="phases"],","),"}\n")
    end
end

function upto_one(tower,Q,payload)
    u=Dict{NTuple{3,Int},Matrix{Float64}}()
    for k in unique(g.k24 for g in payload.target)
        a,b,J=k;lo=Local.local_layout(tower,k...);mid=Local.local_layout(tower,a+1,b-1,J)
        last=Local.local_layout(tower,a+2,b-2,J)
        if last.dim==0;u[k]=Matrix{Float64}(I,lo.dim,lo.dim)
        else
            A=Local.local_root(tower,mid,last)*Local.local_root(tower,lo,mid)
            f=svd(A;full=true);rank=count(>(1e-10),f.S);rank==last.dim || error("Double-root rank failed")
            u[k]=f.V[:,rank+1:end];norm(A*u[k])<2e-8 || error("Double-root witness failed")
        end
    end
    (Q=Q,Q_upto1=u)
end

function load_context()
    report=TOML.parsefile(joinpath(INPUT,"report.toml"))
    report["independent_basis_constructed"] || error("Original complete basis absent")
    lift=deserialize(joinpath(INPUT,"lift_payload.jls"));b=lift.basis;Q=lift.Q
    small=MODE=="small";tp=small ? report["group_tower_path"] : joinpath(DATA,"coefficients/tower.jls")
    if !small
        sr=TOML.parsefile(ENV["REPAIR_SMALL_REPORT"])
        sr["status"]=="PASS_SMALL_REPAIR_FIXTURE" || error("N6 repair fixture did not pass")
    end
    expected=small ? report["group_tower_sha256"] : TOWER_SHA
    hashfile(tp)==expected || error("Tower provenance mismatch");tower=deserialize(tp)
    fp=small ? joinpath(INPUT,"root_factors_vector_L0.jls") : joinpath(DATA,"root_factors/root_factors_vector_L0.jls")
    hashfile(fp)==report["group_factor_sha256"] || error("Root factor provenance mismatch")
    payload=deserialize(fp)
    coeff=small ? upto_one(tower,Q,payload) : deserialize(joinpath(DATA,"coefficients/coefficients.jls"))
    !small && hashfile(joinpath(DATA,"coefficients/coefficients.jls"))!=report["local_Q_sha256"] && error("Q provenance changed")
    K=WeightedVectorGram(payload,b,coeff,tower)
    basispath=joinpath(INPUT,"basis.jls");basis_sha=hashfile(basispath)
    p=deserialize(basispath);W=p.W
    size(W)==(b.dim,report["target_rank"]) || error("Complete basis shape differs")
    !small && size(W,2)!=22242 && error("Vector target rank must be22242")
    if MODE=="repair"
        length(ARGS)==6 || error("Full repair needs accepted diagnostic report")
        diagnostic=TOML.parsefile(ARGS[6])
        diagnostic["status"]=="PASS_BOUNDED_REPAIR_DIAGNOSTIC" || error("Diagnostic did not pass")
        diagnostic["input_basis_sha256"]==basis_sha || error("Diagnostic/input basis identity changed")
    end
    order=if small
        km=zeros(b.dim,b.dim);x=zeros(b.dim);y=similar(x)
        for j=1:b.dim;fill!(x,0);x[j]=1;mul!(y,K,x);km[:,j].=y;end
        norm(km-km')<2e-8 || error("Small repair Gram is not Hermitian")
        vals=eigvals(Hermitian(km))
        count(v->abs(v)<1e-8,vals)==size(W,2) || error("Small target/root rank mismatch")
        sort!(unique(round.([v for v in vals if v>1e-8];digits=7));rev=true)
    else
        rows=vector_branching(joinpath(FROZEN,"research/N10_group_theory_20260921/local_branching.json"))
        sort!(unique([Float64(row["casimir"]-2) for row in rows if row["casimir"]!=2]);rev=true)
    end
    report["repair_projector_order"]=order
    report["repair_provenance"]=Dict("source_job"=>small ? 2715 : 2722,"source_directory"=>INPUT,
        "input_basis_sha256"=>basis_sha,"frozen_pipeline_sha256"=>PIPELINE_SHA,
        "frozen_vector_gram_sha256"=>VECTOR_SHA,"tower_sha256"=>expected,
        "original_H_status"=>report["Hamiltonian_constructed"],"candidate_source_sha256"=>hashfile(@__FILE__))
    W,K,b,Q,tower,report,order
end

function rootnorm(K,w)
    StructuredCharacters.lift!(K.source,K.basis,w);mul!(K.image,K.root,K.source);norm(K.image)
end
function roots(K,W,cols)
    values=zeros(length(cols))
    for (i,j) in enumerate(cols)
        values[i]=rootnorm(K,view(W,:,j))
        i%2048==0 && (println("ROOT_SCAN $i/$(length(cols))");flush(stdout))
    end
    values
end
function gram_error(W;batch=32)
    dense() do
        total=0.;r=size(W,2)
        for firstcol=1:batch:r
            cols=firstcol:min(r,firstcol+batch-1);G=W'*view(W,:,cols)
            for (j,c) in enumerate(cols);G[c,j]-=1;end
            total+=sum(abs2,G)
        end
        sqrt(total)
    end
end

"""Reproject existing accepted vectors, preserving the dimension. Exclude the
current block when reorthogonalizing against the rest of W, without ever making
a huge noncontiguous copy of W. No thresholds are relaxed and no rank dropped.
"""
function polish!(W,K,order,selected;batch=16)
    records=Dict{String,Any}[]
    for firstcol=1:batch:length(selected)
        cols=selected[firstcol:min(length(selected),firstcol+batch-1)]
        Y=zeros(size(W,1),length(cols))
        for (k,j) in enumerate(cols);project!(view(Y,:,k),K,view(W,:,j),order;record=false);end
        singular=dense() do
            for _=1:2
                C=W'*Y;C[cols,:].=0;mul!(Y,W,C,-1.,1.)
            end
            f=svd!(Y;full=false)
            minimum(f.S)>0.99 || error("Accepted basis directions lost rank during repair")
            for (k,j) in enumerate(cols);W[:,j].=view(f.U,:,k);end
            copy(f.S)
        end
        rr=roots(K,W,cols);maximum(rr)<2e-11 || error("Polished block root residual too large")
        push!(records,Dict("columns"=>cols,"singular_min"=>minimum(singular),"root_max"=>maximum(rr)))
        println("POLISHED $(last(cols)) count=$(length(cols)) root=$(maximum(rr))");flush(stdout)
    end
    records
end

function component_probe(A,b,W,cols;batch=16)
    allnorm=Float64[];parallel=Float64[];character=Float64[]
    localx=zeros(length(b.owner));localy=similar(localx);restored=similar(localx)
    for firstcol=1:batch:length(cols)
        ids=cols[firstcol:min(length(cols),firstcol+batch-1)];Y=zeros(size(W,1),length(ids))
        for (k,j) in enumerate(ids)
            StructuredCharacters.lift!(localx,b,view(W,:,j));mul!(localy,A,localx)
            StructuredCharacters.restrict!(view(Y,:,k),b,localy)
            StructuredCharacters.lift!(restored,b,view(Y,:,k));push!(character,norm(restored-localy))
        end
        dense() do
            coefficients=W'*Y;mul!(Y,W,coefficients,-1.,1.)
            append!(allnorm,[norm(view(Y,:,k)) for k in axes(Y,2)])
            leftover=W'*Y;append!(parallel,[norm(view(leftover,:,k)) for k in axes(leftover,2)])
        end
    end
    Dict("columns"=>cols,"column_leakage"=>allnorm,"leakage_frobenius"=>norm(allnorm),
        "parallel_residuals"=>parallel,"parallel_frobenius"=>norm(parallel),"character_column_leakage"=>character)
end

function main()
    W,K,b,Q,tower,report,order=phase("load_and_pin") do;load_context();end
    n,r=size(W);report["input_basis_sha256"]=report["repair_provenance"]["input_basis_sha256"]
    source=phase("original_source_setup") do;D.build_sector(tower.N;two_L=0,q1=1,q2=1,tower);end
    oldcoords=deserialize(joinpath(INPUT,"source_coordinates.jls"))
    signature(g)=(g.key,g.cluster13_key,g.cluster24_key,g.placements,g.dim13,g.dim24)
    source.channels==oldcoords.channels && signature.(source.groups)==signature.(oldcoords.groups) || error("Original coordinate order changed")
    factors=phase("local_H_factor_setup") do;h_factors(source,Q,b);end
    Ad=LocalFactorAction(factors,0.;component=:density)
    if MODE=="small"
        clean=deserialize(joinpath(INPUT,"reduced.jls"));reference=eigvals(Hermitian(clean.Hd-.8904*clean.Hp))
        z=randn(MersenneTwister(77),n)
        for _=1:2;z.-=W*(W'*z);end;normalize!(z)
        W[:,end].=cos(1e-5).*view(W,:,r).+sin(1e-5).*z
        damaged=rootnorm(K,view(W,:,r));damaged>1e-7 || error("Fixture did not inject root contamination")
        gram_error(W)<2e-8 || error("Damage fixture was not orthonormal")
        records=phase("small_polish") do;polish!(W,K,order,[r]);end
        after=roots(K,W,collect(1:r));maximum(after)<2e-11 || error("Small repair root gate")
        gram=gram_error(W);gram<2e-8 || error("Small repair Gram gate")
        report["repair"]=Dict("damaged_root"=>damaged,"polished_blocks"=>records,"all_root_max"=>maximum(after),"Gram"=>gram)
        report["original_extraction_checks"]=report["checks"]
        report["checks"]=[Dict("rank"=>r,"root_max"=>maximum(after),"scope"=>"Every repaired-basis column checked")]
        report["orthogonality_frobenius"]=gram
        c2max=phase("small_original_C2_every_column") do
            C=D.so5_casimir(source;parallel=true);raw=zeros(source.dim);cy=similar(raw);maximum_error=0.
            for j in axes(W,2)
                raw_lift!(raw,source,Q,b,view(W,:,j));abs(norm(raw)-1)<2e-8 || error("Repaired raw norm gate")
                mul!(cy,C,raw);maximum_error=max(maximum_error,norm(cy-2raw))
            end
            maximum_error<2e-8 || error("Repaired original C2 witness failed");maximum_error
        end
        report["original_exactL_C2_max_column_residual"]=c2max
        phase("small_full_physical_and_ARPACK_gates") do;finish_target(OUT,W,report,b,Q,source;factors);end
        repaired=deserialize(joinpath(OUT,"reduced.jls"));difference=maximum(abs.(eigvals(Hermitian(repaired.Hd-.8904*repaired.Hp))-reference))
        difference<2e-8 || error("Repair changed complete physical spectrum")
        report["repair"]["full_spectrum_error"]=difference;report["status"]="PASS_SMALL_REPAIR_FIXTURE";write_report(OUT,report)
    elseif MODE=="diagnose"
        selected=collect(max(1,r-63):r);controls=unique([1,max(1,r÷4),max(1,r÷2),max(1,3r÷4)])
        cols=sort!(unique(vcat(controls,selected)));before=roots(K,W,cols)
        shifts=Float64[];temp=zeros(n)
        for j in cols;project!(temp,K,view(W,:,j),order;record=false);push!(shifts,norm(temp-view(W,:,j)));end
        oldH=phase("bounded_Hd_before") do;component_probe(Ad,b,W,cols);end
        records=phase("bounded_tail_polish") do;polish!(W,K,order,selected);end
        after=roots(K,W,cols);newH=phase("bounded_Hd_after") do;component_probe(Ad,b,W,cols);end
        maximum(after)<maximum(before)/10 || error("Tail root contamination did not improve by a decade")
        newH["leakage_frobenius"]<oldH["leakage_frobenius"] || error("Tail H leakage did not improve")
        report["diagnostic"]=Dict("columns"=>cols,"root_before"=>before,"projector_shift_before"=>shifts,
            "root_after"=>after,"Hd_before"=>oldH,"Hd_after"=>newH,"polished_blocks"=>records,
            "scope"=>"Tail64 plus4controls only; no full repaired H acceptance claimed")
        report["status"]="PASS_BOUNDED_REPAIR_DIAGNOSTIC";report["Hamiltonian_constructed"]=false;write_report(OUT,report)
        serialize(joinpath(OUT,"polished_tail.jls"),(columns=selected,W=copy(view(W,:,selected)),metadata=report))
    elseif MODE=="repair"
        before=phase("all_column_root_scan_before") do;roots(K,W,collect(1:r));end
        selected=sort!(unique(vcat(collect(max(1,r-255):r),findall(>(2e-11),before))))
        length(selected)<=4096 || error("Repair candidate exceeds4096-column bound; explicit redesign required")
        records=phase("targeted_accepted_basis_polish") do;polish!(W,K,order,selected);end
        after=phase("all_column_root_scan_after") do;roots(K,W,collect(1:r));end
        maximum(after)<=5e-11 || error("All-column root quality gate failed")
        gram=phase("full_Gram_check") do;gram_error(W);end;gram<2e-8 || error("Full Gram gate failed")
        report["repair"]=Dict("selected_columns"=>selected,"selected_count"=>length(selected),
            "all_root_before_max"=>maximum(before),"all_root_after_max"=>maximum(after),
            "all_root_after_frobenius"=>norm(after),"Gram"=>gram,"polished_blocks"=>records,
            "original_H_tolerance_unchanged"=>2e-8,"rank_preserved"=>size(W,2)==22242)
        report["original_extraction_checks"]=report["checks"]
        report["checks"]=[Dict("rank"=>r,"root_max"=>maximum(after),"scope"=>"Every repaired-basis column checked")]
        report["orthogonality_frobenius"]=gram
        serialize(joinpath(OUT,"root_witnesses.jls"),(before=before,after=after,selected=selected))
        serialize(joinpath(OUT,"basis.jls"),(W=W,report=report))
        phase("unchanged_full_Hd_Hp_ARPACK_original_space_gates") do
            finish_target(OUT,W,report,b,Q,source;coupling=-.9437,factors)
        end
        write_report(OUT,report)
    else;error("Unknown mode");end
end

try
    main();telemetry("PASS")
catch err
    telemetry("FAIL",sprint(showerror,err));rethrow()
end
