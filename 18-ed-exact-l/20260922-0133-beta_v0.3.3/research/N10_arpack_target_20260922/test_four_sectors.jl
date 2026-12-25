include("pipeline.jl")
include(joinpath(@__DIR__,"../so5_exactl_reduction_20260921/basis.jl"))
using .ExactLReduction

function all_coefficients(t)
    Q=Dict{NTuple{3,Int},Matrix{Float64}}();Q_upto1=Dict{NTuple{3,Int},Matrix{Float64}}()
    for difference in (0,1,2),nb=0:t.N-difference,J=0:t.N^2
        na=nb+difference;input=Local.local_layout(t,na,nb,J);input.dim==0 && continue
        output=Local.local_layout(t,na+1,nb-1,J);A=Local.local_root(t,input,output)
        q=if output.dim==0
            Matrix{Float64}(I,input.dim,input.dim)
        else
            f=svd(A;full=true);rank=count(>(1e-10),f.S)
            rank==output.dim || error("local root rank mismatch");f.V[:,rank+1:end]
        end
        norm(A*q)<2e-8 && norm(q'*q-I)<2e-8 || error("local coefficient witness failed")
        Q[input.key]=q
        if difference==0
            last=Local.local_layout(t,na+2,nb-2,J)
            if last.dim==0
                Q_upto1[input.key]=Matrix{Float64}(I,input.dim,input.dim)
            else
                twice=Local.local_root(t,output,last)*A;f=svd(twice;full=true);rank=count(>(1e-10),f.S)
                rank==last.dim || error("Double root rank mismatch")
                Q_upto1[input.key]=f.V[:,rank+1:end]
            end
        end
    end
    (N=t.N,Q=Q,Q_upto1=Q_upto1)
end

function small_sector(N,sector,out,tower,coeff,basis_hash)
    mkpath(out);cfg=SECTORS[sector];Q=coeff.Q
    source=D.build_sector(N;two_L=2cfg.L,q1=cfg.q1,q2=cfg.q2,tower)
    U=D.compact_isometry(source;C=cfg.C,X1=cfg.q1==0 ? 1 : nothing,X2=cfg.q2==0 ? 1 : nothing,X=cfg.X)
    C=ExactLReduction.IsometryAction(D.so5_casimir(source;parallel=true),U)
    c=ExactLReduction.dense_columns(C);ce=eigen(Hermitian(c));selected=findall(v->abs(v-cfg.c2)<1e-8,ce.values)
    isempty(selected) && error("No target in small-N sector")
    H=D.CompactAction(D.BlockAction(source,1.,-.8904;parallel=true),U)
    h=ExactLReduction.dense_columns(H);V=view(ce.vectors,:,selected)
    reference=eigvals(Hermitian(V'*h*V));target=length(reference)
    P.run_coefficient_probe(out,tower,Q;N,L=cfg.L,representation=cfg.representation,Q_upto1=coeff.Q_upto1)
    fp=joinpath(out,"root_factors_$(cfg.representation)_L$(cfg.L).jls");payload=deserialize(fp)
    b=StructuredCharacters.build_characters(tower,Q,payload.source;L=cfg.L,C=cfg.C,X=cfg.X)
    K=cfg.representation==:singlet ? SingletGram(b,load_root_factors(fp)) : WeightedVectorGram(payload,b,coeff,tower)
    km=zeros(b.dim,b.dim);x=zeros(b.dim);y=similar(x)
    for j=1:b.dim;fill!(x,0);x[j]=1;mul!(y,K,x);km[:,j].=y;end
    norm(km-km')<2e-8 || error("Small K not Hermitian")
    vals=eigvals(Hermitian(km));count(v->abs(v)<1e-8,vals)==target || error("Root kernel/physical C2 rank mismatch")
    order=sort!(unique(round.([v for v in vals if v>1e-8];digits=7));rev=true)
    W,r=extract_range(K,order,target;cap=target,batch=8,out)
    merge!(r,Dict("sector"=>string(sector),"q1"=>cfg.q1,"q2"=>cfg.q2,"C2"=>cfg.c2,
        "group_factor_sha256"=>bytes2hex(open(sha256,fp)),"character_basis_path"=>"lift_payload.jls",
        "local_Q_path"=>"lift_payload.jls","group_tower_path"=>abspath(joinpath(out,"../basis.jls")),
        "group_tower_sha256"=>basis_hash))
    # Independent physical SO5 Casimir checks every new target basis vector.
    raw=zeros(source.dim);cy=similar(raw);fullC=D.so5_casimir(source;parallel=true);c2max=0.0
    for j in axes(W,2)
        raw_lift!(raw,source,Q,b,view(W,:,j));mul!(cy,fullC,raw)
        c2max=max(c2max,norm(cy-cfg.c2*raw))
    end
    c2max<2e-8 || error("Independent original C2 witness failed")
    r["original_exactL_C2_max_column_residual"]=c2max
    finish_target(out,W,r,b,Q,source)
    p=deserialize(joinpath(out,"reduced.jls"));actual=eigvals(Hermitian(p.Hd-.8904*p.Hp))
    err=maximum(abs.(actual-reference));err<2e-8 || error("Full ordered spectrum oracle mismatch")
    r["full_ordered_spectrum_oracle_error"]=err;r["oracle_energies"]=reference
    r["status"]="PASS_FOUR_SECTOR_SMALL_PHYSICAL_ORACLE";write_report(out,r)
    println("FOUR_SECTOR_PASS N=$N sector=$sector rank=$target C2=$c2max spectrum_error=$err");flush(stdout)
end

N=length(ARGS)>1 ? parse(Int,ARGS[2]) : 6;out=ARGS[1];mkpath(out);BLAS.set_num_threads(1)
tower=D.Tower(N);D.prepare_highest_weights!(tower)
serialize(joinpath(out,"basis.jls"),tower);basis_hash=bytes2hex(open(sha256,joinpath(out,"basis.jls")))
coeff=all_coefficients(tower)
for sector in (:scalar,:stress,:descendant,:vector);small_sector(N,sector,joinpath(out,string(sector)),tower,coeff,basis_hash);end
