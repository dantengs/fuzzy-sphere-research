# Complete SO5 singlet projector ACTION on saved C/X coordinates. No basis generation.
include(joinpath(@__DIR__,"structured_characters.jl"))
include(joinpath(@__DIR__,"factor_root_action.jl"))
using .StructuredCharacters, .FactorRootActions, LinearAlgebra, Serialization, TOML, Random, SHA

struct SingletGram
    basis::CharacterBasis
    root::FactorRootAction
    adjoint_root::FactorRootAction
    source::Vector{Float64}
    image::Vector{Float64}
    returned::Vector{Float64}
end
function SingletGram(b,f)
    f.representation==:singlet || error("This normalization is singlet-only")
    f.source_dimension==length(b.owner) || throw(DimensionMismatch())
    F=FactorRootAction(f)
    SingletGram(b,F,adjoint(F),zeros(size(F,2)),zeros(size(F,1)),zeros(size(F,2)))
end
function LinearAlgebra.mul!(y,K::SingletGram,x)
    StructuredCharacters.lift!(K.source,K.basis,x)
    mul!(K.image,K.root,K.source);mul!(K.returned,K.adjoint_root,K.image)
    StructuredCharacters.restrict!(y,K.basis,K.returned)
end

"""Read only the flat component records in the existing branching JSON schema.
Recompute spherical Casimir and X parity; never infer ranks from numerical fits.
"""
function singlet_spectrum(path,L,C)
    text=read(path,String);tag="\"singlet_local_L$(L)\""
    loc=findfirst(tag,text);loc===nothing && error("Missing branching sector")
    start=findnext("\"components\"",text,last(loc));left=findnext('[',text,last(start))
    depth=0;right=0
    for i=left:lastindex(text)
        text[i]=='[' && (depth+=1);text[i]==']' && (depth-=1)
        if depth==0;right=i;break;end
    end
    right>left || error("Unclosed component list")
    number(s,key)=parse(Float64,match(Regex("\\\""*key*"\\\"\\s*:\\s*([-+0-9.eE]+)"),s).captures[1])
    rows=Dict{String,Any}[]
    for m in eachmatch(r"\{[^{}]*\}",text[left:right])
        s=m.match;hw=match(r"\"highest_weight\"\s*:\s*\[\s*(\d+)\s*,\s*(\d+)\s*\]",s)
        hw===nothing && error("Unexpected branching schema")
        a,b=parse.(Int,hw.captures);a==b || error("Non-spherical SO5 irrep in spin0×spin0 source")
        number(s,"local_branch_multiplicity")==1 || error("Non-unit spherical multiplicity")
        c=number(s,"SO5_casimir");c==a*(a+3)/2 || error("Casimir convention mismatch")
        iseven(a) || continue # X=+ is (-1)^a on the spherical SO4 scalar.
        count=Int(number(s,C==1 ? "C_plus_multiplicity" : "C_minus_multiplicity"))
        count==0 && continue
        push!(rows,Dict("highest_weight"=>[a,b],"casimir"=>c,"multiplicity"=>count))
    end
    sort!(rows;by=r->r["casimir"])
    isempty(rows) && error("No branching records")
    rows
end

function project!(out,K,x,order;record=true)
    copyto!(out,x);work=similar(out);norms=Float64[norm(out)];started=time()
    for c in order
        mul!(work,K,out)
        @. out=out-work/c
        record && push!(norms,norm(out))
    end
    norms,time()-started
end

function check_vector(K,x,order)
    y=similar(x);z=similar(x);norms,seconds=project!(y,K,x,order)
    project!(z,K,y,order;record=false);idem=norm(z-y)/norm(y)
    mul!(z,K,y);kres=norm(z)/norm(y)
    StructuredCharacters.lift!(K.source,K.basis,y);mul!(K.image,K.root,K.source)
    rootres=norm(K.image)/norm(y)
    StructuredCharacters.apply_generator!(K.returned,K.basis,K.source,:C)
    cres=norm(K.returned-K.basis.report["C"]*K.source)/norm(y)
    StructuredCharacters.apply_generator!(K.returned,K.basis,K.source,:X)
    xres=norm(K.returned-K.source)/norm(y)
    Dict("factor_order"=>order,"intermediate_norms"=>norms,"largest_norm_ratio"=>maximum(norms)/norms[1],
        "projected_norm"=>norm(y),"idempotency_relative"=>idem,"root_residual_relative"=>rootres,
        "compressed_Casimir_residual_relative"=>kres,"C_character_residual_relative"=>cres,
        "X_character_residual_relative"=>xres,"single_projection_seconds"=>seconds),y
end

"""Check the raw F†F image before character restriction can discard leakage."""
function character_leakage(K,x)
    compressed=similar(x);mul!(compressed,K,x) # K.returned retains uncompressed F†F Ux.
    restored=similar(K.returned);StructuredCharacters.lift!(restored,K.basis,compressed)
    residual=norm(K.returned-restored)/norm(K.returned)
    residual<2e-8 || error("Casimir leaves the requested C/X source: $residual")
    residual
end

function run_singlet_projectors(out;data=joinpath(@__DIR__,"cluster"),Ls=0:2)
    mkpath(out);BLAS.set_num_threads(1);reports=Dict{String,Any}[]
    branchpath=joinpath(@__DIR__,"local_branching.json")
    for L in Ls
        started=time();name="singlet_L$(L)";bp=joinpath(data,"characters_basis","characters_$name.jls")
        fp=joinpath(data,"root_factors","root_factors_$name.jls")
        b=deserialize(bp);b.report["factor_sha256"]==bytes2hex(open(sha256,fp)) || error("Character/factor identity mismatch")
        C=L==1 ? -1 : 1;b.report["C"]==C && b.report["X"]==1 || error("Wrong characters")
        rows=singlet_spectrum(branchpath,L,C);sum(r["multiplicity"] for r in rows)==b.dim || error("Independent branching dimension mismatch")
        spectrum=[Float64(r["casimir"]) for r in rows if r["casimir"]!=0]
        expected=L==0 ? [5.,14.,27.,44.,65.] : [5.,14.,27.,44.]
        spectrum==expected || error("Independent branching spectrum differs from supplied hypothesis: $spectrum")
        f=load_root_factors(fp);K=SingletGram(b,f);rng=MersenneTwister(20260922+L)
        inputs=[randn(rng,b.dim) for _=1:2];for x in inputs;x./=norm(x);end
        pre_restriction_leakage=character_leakage(K,inputs[1])
        checks=Dict{String,Any}[];orders=(reverse(spectrum),spectrum);outputs=Vector{Vector{Float64}}[]
        for (oi,order) in enumerate(orders)
            ys=Vector{Float64}[]
            for (vi,x) in enumerate(inputs)
                println("PROJECTOR_START L=$L order=$oi vector=$vi unix=",time());flush(stdout)
                r,y=check_vector(K,x,order);r["random_vector"]=vi;push!(checks,r);push!(ys,y)
                println("PROJECTOR_DONE L=$L order=$oi vector=$vi root=",r["root_residual_relative"]," idem=",r["idempotency_relative"]);flush(stdout)
            end
            push!(outputs,ys)
        end
        selfadj=[abs(dot(inputs[1],ys[2])-dot(ys[1],inputs[2])) for ys in outputs]
        agreement=[norm(outputs[1][i]-outputs[2][i])/norm(outputs[1][i]) for i=1:2]
        worst=maximum(max(r["idempotency_relative"],r["root_residual_relative"],r["compressed_Casimir_residual_relative"],
            r["C_character_residual_relative"],r["X_character_residual_relative"]) for r in checks)
        passed=worst<2e-8 && maximum(selfadj)<2e-8 && maximum(agreement)<2e-8
        report=Dict{String,Any}("status"=>passed ? "PASS_PROJECTOR_ACTION_ONLY" : "FAIL_PROJECTOR_ACTION",
            "N"=>10,"L"=>L,"C"=>C,"X"=>1,"source_dimension"=>b.dim,"branching_components"=>rows,
            "nonzero_Casimir_spectrum"=>spectrum,"checks"=>checks,"selfadjoint_absolute_two_vector"=>selfadj,
            "ordering_agreement_relative"=>agreement,"Julia_threads"=>Threads.nthreads(),"BLAS_threads"=>BLAS.get_num_threads(),
            "pre_character_restriction_leakage_relative"=>pre_restriction_leakage,
            "branching_sha256"=>bytes2hex(open(sha256,branchpath)),"factor_sha256"=>b.report["factor_sha256"],
            "elapsed_seconds"=>time()-started,"target_multiplicity_from_characters"=>only(r["multiplicity"] for r in rows if r["casimir"]==0),
            "scope"=>"Complete finite-Casimir polynomial projector action. No independent target basis, no numerical rank measurement, no H, no dense root/Casimir/QR.")
        open(joinpath(out,"projector_$name.toml"),"w") do io;TOML.print(io,report);end
        push!(reports,report);passed || error("Projector checks failed for L=$L; report retained")
        K=nothing;f=nothing;b=nothing;GC.gc()
    end
    open(joinpath(out,"report.toml"),"w") do io;TOML.print(io,Dict("cases"=>reports));end
    reports
end

"""Supplement completed reports once per sector, without repeating projections."""
function supplement_character_leakage!(out;data=joinpath(@__DIR__,"cluster"))
    BLAS.set_num_threads(1);reports=Dict{String,Any}[]
    for L=0:2
        name="singlet_L$L";path=joinpath(out,"projector_$name.toml");r=TOML.parsefile(path)
        b=deserialize(joinpath(data,"characters_basis","characters_$name.jls"))
        fp=joinpath(data,"root_factors","root_factors_$name.jls")
        b.report["factor_sha256"]==bytes2hex(open(sha256,fp)) || error("Payload identity mismatch")
        K=SingletGram(b,load_root_factors(fp));x=randn(MersenneTwister(20260922+L),b.dim);x./=norm(x)
        r["pre_character_restriction_leakage_relative"]=character_leakage(K,x)
        println("CHARACTER_LEAKAGE L=$L relative=",r["pre_character_restriction_leakage_relative"])
        open(path,"w") do io;TOML.print(io,r);end;push!(reports,r)
        K=nothing;b=nothing;GC.gc()
    end
    open(joinpath(out,"report.toml"),"w") do io;TOML.print(io,Dict("cases"=>reports));end
    reports
end
if abspath(PROGRAM_FILE)==(@__FILE__)
    1<=length(ARGS)<=2 || error("Usage: singlet_projector_test.jl OUTPUT_DIRECTORY [DATA_ROOT]")
    run_singlet_projectors(ARGS[1];data=length(ARGS)==2 ? ARGS[2] : joinpath(@__DIR__,"cluster"))
end
