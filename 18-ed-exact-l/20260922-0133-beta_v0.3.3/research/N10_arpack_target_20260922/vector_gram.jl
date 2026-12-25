# Same validated weighted remaining-root identity as vector_projector_test.jl.
# Shares the current CharacterBasis type and root-action workspace contract.
struct WeightedVectorGram
    basis::CharacterBasis
    root::FactorRootAction
    adjoint_root::FactorRootAction
    target::Vector
    weights::Dict{NTuple{3,Int},Matrix{Float64}}
    source::Vector{Float64}
    image::Vector{Float64}
    weighted::Vector{Float64}
    returned::Vector{Float64}
end

function vector_weights(payload,coeff,tower)
    weights=Dict{NTuple{3,Int},Matrix{Float64}}()
    for k in unique(g.k24 for g in payload.target)
        na,nb,J=k;na==nb || error("Vector target local weight must be zero")
        lo=Local.local_layout(tower,k...);mid=Local.local_layout(tower,na+1,nb-1,J)
        last=Local.local_layout(tower,na+2,nb-2,J)
        q=coeff.Q_upto1[k];raising=Local.local_root(tower,lo,mid)*q
        norm(Local.local_root(tower,mid,last)*raising)<2e-8 || error("Incomplete spin<=1 local target")
        norm(q'*q-I)<2e-8 || error("Nonorthogonal vector target")
        W=Matrix{Float64}(I,size(q,2),size(q,2))+raising'*raising
        vals=eigvals(Symmetric(W))
        count(v->abs(v-1)<2e-10,vals)==size(coeff.Q[k],2) || error("Spin-zero target multiplicity mismatch")
        all(v->min(abs(v-1),abs(v-3))<2e-10,vals) || error("Invalid vector metric spectrum")
        weights[k]=W
    end
    weights
end
function WeightedVectorGram(payload,b,coeff,tower)
    payload.representation==:vector || error("Not a vector root")
    b.groups==payload.source || error("Vector source coordinate order mismatch")
    F=FactorRootAction(RootFactors(payload))
    WeightedVectorGram(b,F,adjoint(F),payload.target,vector_weights(payload,coeff,tower),
        zeros(size(F,2)),zeros(size(F,1)),zeros(size(F,1)),zeros(size(F,2)))
end
function LinearAlgebra.mul!(y,K::WeightedVectorGram,x)
    StructuredCharacters.lift!(K.source,K.basis,x);mul!(K.image,K.root,K.source)
    Threads.@threads :dynamic for i in eachindex(K.target)
        g=K.target[i];r=g.offset+1:g.offset+g.dimension
        mul!(reshape(view(K.weighted,r),g.dim24,g.dim13),K.weights[g.k24],reshape(view(K.image,r),g.dim24,g.dim13))
    end
    mul!(K.returned,K.adjoint_root,K.weighted,.5,0.)
    StructuredCharacters.restrict!(y,K.basis,K.returned)
end

function vector_branching(path)
    text=read(path,String);start=findfirst("\"vector_local_L0\"",text)
    start===nothing && error("Missing vector branching")
    rows=Dict{String,Any}[];total=0
    for obj in eachmatch(r"\{[^{}]*\"highest_weight\"[^{}]*\}"s,SubString(text,last(start)+1))
        field(name)=match(Regex("\\\""*name*"\\\"\\s*:\\s*([0-9.]+)"),obj.match).captures[1]
        hw=match(r"\"highest_weight\"\s*:\s*\[\s*(\d+)\s*,\s*(\d+)\s*\]",obj.match)
        a,b=parse.(Int,hw.captures);branch=parse(Int,field("local_branch_multiplicity"))
        full=parse(Int,field("full_SO5_multiplicity"));minus=parse(Int,field("C_minus_multiplicity"))
        c=parse(Float64,field("SO5_casimir"));total+=branch*full
        c==(a*(a+4)+b*(b+2))/4 || error("Vector Casimir convention changed")
        isodd(a) && minus>0 && push!(rows,Dict("a"=>a,"b"=>b,"casimir"=>c,"multiplicity"=>minus*branch))
    end
    total==394570 || error("Vector branching total mismatch")
    sum(r["multiplicity"] for r in rows)==99937 || error("Vector character multiplicity mismatch")
    only(r["multiplicity"] for r in rows if r["casimir"]==2)==22242 || error("Vector target multiplicity mismatch")
    rows
end
