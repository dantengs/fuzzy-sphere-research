# Bounded projector-action test, not a basis/kernel construction or H solve.
include(joinpath(@__DIR__,"structured_characters.jl"))
include(joinpath(@__DIR__,"factor_root_action.jl"))
using .StructuredCharacters, .FactorRootActions
using LinearAlgebra, Serialization, TOML, Random, SHA
const Local=StructuredCharacters.Local

function branching_spectrum(path)
    text=read(path,String)
    start=findfirst("\"vector_local_L0\"",text)
    start===nothing && error("vector branching section absent")
    # This checked reader intentionally accepts only the flat component objects
    # of the independently generated local_branching.json schema.
    section=SubString(text,last(start)+1)
    rows=Dict{String,Any}[];total=0
    for obj in eachmatch(r"\{[^{}]*\"highest_weight\"[^{}]*\}"s,section)
        field(name)=match(Regex("\\\""*name*"\\\"\\s*:\\s*([0-9.]+)"),obj.match).captures[1]
        hw=match(r"\"highest_weight\"\s*:\s*\[\s*(\d+)\s*,\s*(\d+)\s*\]",obj.match)
        a,b=parse.(Int,hw.captures);branch=parse(Int,field("local_branch_multiplicity"))
        full=parse(Int,field("full_SO5_multiplicity"));minus=parse(Int,field("C_minus_multiplicity"))
        c=parse(Float64,field("SO5_casimir"));total+=branch*full
        c==(a*(a+4)+b*(b+2))/4 || error("Casimir formula mismatch")
        isodd(a) && minus>0 && push!(rows,Dict("a"=>a,"b"=>b,"C2"=>c,"C_minus_multiplicity"=>minus,"local_branch_multiplicity"=>branch))
    end
    total==394570 || error("branching section incomplete or changed: $total")
    sum(r["C_minus_multiplicity"]*r["local_branch_multiplicity"] for r in rows)==99937 || error("selected character dimension mismatch")
    values=sort!(unique(Float64[r["C2"] for r in rows]))
    values==[2,6,9,15,20,28,35,45,54] || error("unexpected independently read Casimir set: $values")
    values,rows
end

function build_weights(payload,coeff,tower)
    weights=Dict{NTuple{3,Int},Matrix{Float64}}();records=Dict{String,Any}[]
    for k in unique(g.k24 for g in payload.target)
        na,nb,J=k;na==nb || error("vector target second cluster is not m=0")
        lo=Local.local_layout(tower,k...);mid=Local.local_layout(tower,na+1,nb-1,J)
        last=Local.local_layout(tower,na+2,nb-2,J)
        q=coeff.Q_upto1[k];raising=Local.local_root(tower,lo,mid)*q
        double_res=norm(Local.local_root(tower,mid,last)*raising)
        W=Matrix{Float64}(I,size(q,2),size(q,2))+raising'*raising
        defect=norm(W-W');vals=eigvals(Symmetric(W));one=count(v->abs(v-1)<2e-10,vals)
        three=count(v->abs(v-3)<2e-10,vals)
        one==size(coeff.Q[k],2) && one+three==length(vals) || error("target W spin0/1 multiplicities incorrect: $k")
        err=maximum(min(abs(v-1),abs(v-3)) for v in vals;init=0.0)
        max(double_res,defect,norm(q'*q-I))<2e-8 || error("incomplete/nonorthogonal physical target: $k")
        weights[k]=W
        push!(records,Dict("key"=>collect(k),"dimension"=>length(vals),"W_eigenvalue_1_multiplicity"=>one,
            "W_eigenvalue_3_multiplicity"=>three,"W_spectral_error"=>err,"double_raising_residual"=>double_res))
    end
    weights,records
end

struct VectorGram
    basis::CharacterBasis
    F::FactorRootAction
    Ft::FactorRootAction
    target::Vector
    W::Dict{NTuple{3,Int},Matrix{Float64}}
    source::Vector{Float64}
    root::Vector{Float64}
    weighted::Vector{Float64}
    rawback::Vector{Float64}
end
function VectorGram(payload,b,weights)
    f=RootFactors(payload);F=FactorRootAction(f)
    VectorGram(b,F,adjoint(F),payload.target,weights,zeros(size(F,2)),zeros(size(F,1)),zeros(size(F,1)),zeros(size(F,2)))
end
function gram!(y,K,x)
    lift!(K.source,K.basis,x);mul!(K.root,K.F,K.source)
    Threads.@threads :dynamic for i in eachindex(K.target)
        g=K.target[i];r=g.offset+1:g.offset+g.dimension
        mul!(reshape(view(K.weighted,r),g.dim24,g.dim13),K.W[g.k24],reshape(view(K.root,r),g.dim24,g.dim13))
    end
    mul!(K.rawback,K.Ft,K.weighted,0.5,0.0)
    restrict!(y,K.basis,K.rawback)
end
function projector!(y,K,x,deltas,work)
    copyto!(y,x);norms=Float64[norm(y)]
    for delta in deltas
        gram!(work,K,y)
        @. y=y-work/delta
        push!(norms,norm(y))
    end
    norms
end
function physical_checks(K,p,work)
    gram!(work,K,p);knorm=norm(work)
    lifted=similar(K.source);lift!(lifted,K.basis,work)
    kclosure=norm(K.rawback-lifted)/max(1.0,norm(K.rawback))
    lift!(K.source,K.basis,p);mul!(K.root,K.F,K.source)
    root=norm(K.root);tmp=similar(K.source)
    apply_generator!(tmp,K.basis,K.source,:C);c=norm(tmp+K.source)
    apply_generator!(tmp,K.basis,K.source,:X);x=norm(tmp+K.source)
    (root=root,K=knorm,C=c,X=x,K_character_closure=kclosure)
end

function main(out,rootdir,coeffdir,chardir,branchfile)
    mkpath(out);BLAS.set_num_threads(parse(Int,get(ENV,"VECTOR_PROJECTOR_BLAS_THREADS","1")))
    started=time();stage(s)=(println("STAGE ",s," unix=",time()," elapsed=",time()-started);flush(stdout))
    stage("load")
    payload=deserialize(joinpath(rootdir,"root_factors_vector_L0.jls"))
    b=deserialize(joinpath(chardir,"characters_vector_L0.jls"))
    coeff=deserialize(joinpath(coeffdir,"coefficients.jls"));tower=deserialize(joinpath(coeffdir,"tower.jls"))
    for (field,path) in (("factor_sha256",joinpath(rootdir,"root_factors_vector_L0.jls")),
                         ("Q_sha256",joinpath(coeffdir,"coefficients.jls")),
                         ("tower_sha256",joinpath(coeffdir,"tower.jls")))
        haskey(b.report,field) && b.report[field]!=bytes2hex(open(sha256,path)) && error("Character payload provenance mismatch: $field")
    end
    b.dim==99937 && b.report["C"]==-1 && b.report["X"]==-1 || error("wrong source character")
    payload.N==10 && payload.L==0 && payload.representation==:vector || error("wrong root payload")
    b.groups==payload.source || error("source group coordinates differ")
    spectra,rows=branching_spectrum(branchfile);deltas=reverse(spectra[2:end].-2)
    stage("local_W")
    weights,wrecords=build_weights(payload,coeff,tower);K=VectorGram(payload,b,weights)
    rng=MersenneTwister(20260922);inputs=[normalize!(randn(rng,b.dim)) for _=1:2]
    outputs=[zeros(b.dim) for _=1:2];work=zeros(b.dim);twice=zeros(b.dim);records=Dict{String,Any}[]
    for i=1:2
        stage("random_$(i)_projector");t=time()
        # Check full raw K image before reprojecting characters, so restrict does
        # not conceal a broken C/X commutator or incomplete target weight.
        before=physical_checks(K,inputs[i],work)
        ns=projector!(outputs[i],K,inputs[i],deltas,work)
        ns2=projector!(twice,K,outputs[i],deltas,work)
        denom=norm(outputs[i]);denom>1e-3 || error("unexpected nearzero random projection")
        idem=norm(twice-outputs[i])/denom;after=physical_checks(K,outputs[i],work)
        push!(records,Dict("random_index"=>i,"output_norm"=>denom,"intermediate_norms"=>ns,
            "second_projection_intermediate_norms"=>ns2,"idempotence_relative"=>idem,
            "root_residual_relative"=>after.root/denom,"K_residual_relative"=>after.K/denom,
            "C_character_relative"=>after.C/denom,"X_character_relative"=>after.X/denom,
            "raw_K_character_closure_before"=>before.K_character_closure,
            "raw_K_character_closure_after"=>after.K_character_closure,"seconds"=>time()-t))
    end
    selfadj=abs(dot(inputs[1],outputs[2])-dot(outputs[1],inputs[2]))
    toler=2e-8
    passed=selfadj<toler && all(maximum(r[k] for k in ("idempotence_relative","root_residual_relative","K_residual_relative","C_character_relative","X_character_relative","raw_K_character_closure_before","raw_K_character_closure_after"))<toler for r in records)
    report=Dict("status"=>passed ? "PASS_VECTOR_PROJECTOR_ACTION_ONLY" : "FAIL_VECTOR_PROJECTOR_ACTION",
        "scope"=>"Finite-product projector action on complete C−X− local source; no independent basis, numerical rank, H or spectrum solve",
        "N"=>10,"L"=>0,"C"=>-1,"X"=>-1,"source_dimension"=>b.dim,"raw_source_dimension"=>length(b.owner),
        "C2_values_from_branching"=>spectra,"branching_selected_rows"=>rows,"target_C2"=>2,"ordered_deltas"=>deltas,
        "theory"=>"K=.5 R†(I+A†A)R=C2−2 on local half/half source; casimir_projector_review.md",
        "branching_sha256"=>bytes2hex(open(sha256,branchfile)),"W_checks"=>wrecords,
        "random_checks"=>records,"projector_selfadjoint_bilinear_absolute"=>selfadj,"acceptance_tolerance"=>toler,
        "julia_threads"=>Threads.nthreads(),"blas_threads"=>BLAS.get_num_threads(),"elapsed_seconds"=>time()-started,
        "process_lifetime_peak_rss_bytes"=>Sys.maxrss(),"W_payload_bytes"=>sum(sizeof,values(weights)),
        "full_work_vector_payload_bytes"=>sum(sizeof,(K.source,K.root,K.weighted,K.rawback)),
        "allocation_note"=>"Character lift/restrict currently allocate temporary source and local products; no global matrix is formed")
    open(joinpath(out,"vector_projector.toml"),"w") do io;TOML.print(io,report);end
    stage("complete "*report["status"]);passed || error("projector validation failed; report saved")
end
if abspath(PROGRAM_FILE)==@__FILE__
    length(ARGS)==5 || error("Usage: vector_projector_test.jl OUTPUT ROOT_FACTORS COEFFICIENTS CHARACTERS LOCAL_BRANCHING_JSON")
    main(ARGS...)
end
