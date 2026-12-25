#!/usr/bin/env julia
# Independent ED used ONLY for a Schmidt-tail diagnostic. Never writes the
# eigenvector, an MPS, or a checkpoint usable for DMRG initialization.
using DQCPDMRG, FuzzifiED, KrylovKit, LinearAlgebra, SparseArrays, Random, TOML, SHA, Dates
const D=DQCPDMRG
const ROOT=normpath(joinpath(@__DIR__,".."))
const OUT=joinpath(ROOT,"results","schmidt_N6")
const MAX_DIM=50_000
const MAX_ENTRIES=50_000_000
const MAX_ESTIMATED_BYTES=8*1024^3

function save_summary(report)
    open(io->TOML.print(io,report),joinpath(OUT,"summary.toml.tmp"),"w")
    mv(joinpath(OUT,"summary.toml.tmp"),joinpath(OUT,"summary.toml");force=true)
end

function count_triplets(terms,configs)
    count=0
    for b in configs, term in terms
        D.term_action(b,term.cstr)===nothing && continue
        count+=1
        count<=MAX_ENTRIES || return count
    end
    count
end

function main()
    mkpath(OUT); BLAS.set_num_threads(1)
    Threads.nthreads()<=4 || error("Schmidt diagnostic permits at most four Julia threads")
    N=6; g=.9; target=(12,0,0,0); reference=7.902700042219322
    report=Dict{String,Any}("status"=>"preflight","N"=>N,"g"=>g,
        "target_charges"=>collect(target),"lambda_L"=>5.0,"lambda_C"=>5.0,
        "purpose"=>"independent ED Schmidt tails only; no ED eigenvector or MPS saved or used as DMRG seed",
        "cut_left_modes"=>12,"cut_right_modes"=>12,"cut_left_orbitals"=>3,
        "dimension_limit"=>MAX_DIM,"triplet_limit"=>MAX_ENTRIES,
        "estimated_memory_limit_bytes"=>MAX_ESTIMATED_BYTES,
        "julia_threads"=>Threads.nthreads(),"blas_threads"=>BLAS.get_num_threads(),
        "started"=>string(now()),"reference_TCC_vacuum_energy"=>reference,
        "julia_version"=>string(VERSION),"FuzzifiED_version"=>string(pkgversion(FuzzifiED)),
        "KrylovKit_version"=>string(pkgversion(KrylovKit)))
    report["source_sha256"]=Dict(rel=>bytes2hex(sha256(read(joinpath(ROOT,rel)))) for rel in
        ("src/operator_bridge.jl","src/oracle.jl","scripts/diagnose_schmidt_N6.jl","Project.toml","Manifest.toml"))
    t0=time(); model=D.build_model_terms(N,g)
    configs=D.sector_configs(model.charges,target); dim=length(configs)
    report["Fock_dimension"]=dim; report["basis_seconds"]=time()-t0
    println("PREFLIGHT Fock_dimension=$dim seconds=$(time()-t0)");flush(stdout)
    if dim==0 || dim>MAX_DIM
        report["status"]="stopped_dimension_guard"; save_summary(report); return false
    end
    aux=SimplifyTerms(model.H+5model.L2+5model.C2)
    terms=Dict("auxiliary"=>aux,"H"=>model.H,"C2"=>model.C2,"L2"=>model.L2)
    counts=Dict{String,Int}(); estimates=Dict{String,Int}()
    for name in ("auxiliary","H","C2","L2")
        entries=count_triplets(terms[name],configs)
        # Only one matrix is retained at a time. Allow generous temporary
        # storage for growing triplets, CSC conversion, symmetry checks,
        # Krylov vectors and Julia/runtime overhead.
        estimate=128entries+512*1024^2
        counts[name]=entries; estimates[name]=estimate
        report["triplet_counts"]=counts;report["estimated_peak_bytes"]=estimates
        println("PREFLIGHT $name terms=$(length(terms[name])) entries=$entries estimated_bytes=$estimate");flush(stdout)
        if entries>MAX_ENTRIES || estimate>MAX_ESTIMATED_BYTES
            report["status"]="stopped_sparse_memory_guard";save_summary(report);return false
        end
    end
    report["status"]="guards_passed";save_summary(report)
    t0=time(); A=D.fock_matrix(aux,configs)
    report["auxiliary_nnz"]=nnz(A);report["auxiliary_build_seconds"]=time()-t0
    println("AUXILIARY_BUILT nnz=$(nnz(A)) seconds=$(time()-t0)");flush(stdout)
    rng=MersenneTwister(600326); start=randn(rng,dim);start/=norm(start)
    t0=time(); values,vectors,info=eigsolve(A,start,1,:SR;
        ishermitian=true,krylovdim=80,maxiter=1000,tol=1e-12)
    report["eigensolve_seconds"]=time()-t0;report["converged"]=info.converged
    info.converged>=1 || error("independent sparse ED failed to converge")
    v=vectors[1];v/=norm(v); ea=real(dot(v,A*v))
    report["auxiliary_energy"]=ea;report["auxiliary_residual"]=norm(A*v-ea*v)
    println("EIGENSOLVE energy=$ea residual=$(report["auxiliary_residual"]) seconds=$(time()-t0)");flush(stdout)
    A=nothing;vectors=nothing;GC.gc()
    diagnostics=Dict{String,Any}()
    for (name,label) in (("H",reference),("C2",0.0),("L2",0.0))
        M=D.fock_matrix(terms[name],configs); image=M*v; mean=real(dot(v,image))
        row=Dict("mean"=>mean,"target"=>label,"target_residual"=>norm(image-label*v),
            "eigen_residual"=>norm(image-mean*v),"nnz"=>nnz(M))
        diagnostics[name]=row;println("DIAGNOSTIC $name $row");flush(stdout)
        M=nothing;image=nothing;GC.gc()
    end
    report["diagnostics"]=diagnostics; report["vector_norm_error"]=abs(norm(v)-1)
    energyerror=abs(diagnostics["H"]["mean"]-reference)
    passed=energyerror<1e-8 && all(diagnostics[k]["target_residual"]<1e-8 for k in ("H","C2","L2"))
    report["physical_validation_passed"]=passed;report["energy_error_to_TCC"]=energyerror
    if !passed
        report["status"]="failed_physical_validation";save_summary(report);return false
    end
    # Ascending Fock order places the twelve left modes before the right
    # modes, so this reshape needs no fermion permutation/sign correction.
    groups=Dict{NTuple{4,Int},Vector{Int}}();mask=(UInt64(1)<<12)-1
    for (i,b) in enumerate(configs)
        key=ntuple(a->sum(model.charges[a][j] for j in 1:12 if !iszero(b&(UInt64(1)<<(j-1)));init=0),4)
        push!(get!(groups,key,Int[]),i)
    end
    weights=Float64[]; blockrows=Dict{String,Any}();t0=time()
    for (q,indices) in sort(collect(groups);by=first)
        left=sort(unique(configs[i]&mask for i in indices))
        right=sort(unique(configs[i]>>12 for i in indices))
        li=Dict(b=>j for (j,b) in enumerate(left));ri=Dict(b=>j for (j,b) in enumerate(right))
        coeff=zeros(Float64,length(left),length(right))
        for i in indices; b=configs[i];coeff[li[b&mask],ri[b>>12]]=v[i];end
        s=svdvals(coeff); w=s.^2;append!(weights,w)
        blockrows[join(q,",")]=Dict("left_dimension"=>length(left),"right_dimension"=>length(right),
            "number_singular_values"=>length(s),"total_weight"=>sum(w))
    end
    rawweight=sum(weights);report["Schmidt_norm_error"]=abs(rawweight-1)
    abs(rawweight-1)<1e-10 || error("Schmidt decomposition lost normalization")
    weights./=rawweight;sort!(weights;rev=true)
    tail=zeros(Float64,length(weights)+1)
    for i in length(weights):-1:1;tail[i]=tail[i+1]+weights[i];end
    discarded(k)=tail[min(k,length(weights))+1]
    report["schmidt_seconds"]=time()-t0;report["charge_blocks"]=blockrows
    report["total_schmidt_values"]=length(weights)
    report["numerical_rank_weight_gt_1e-14"]=count(>(1e-14),weights)
    report["numerical_rank_weight_gt_1e-20"]=count(>(1e-20),weights)
    report["entropy_nats"]=-sum(w*log(w) for w in weights if w>0)
    report["entropy_bits"]=report["entropy_nats"]/log(2)
    report["discarded_weight"]=Dict(string(k)=>discarded(k) for k in (256,384,512,768,1024,1536,2048,3072))
    report["chi_for_tail"]=Dict(string(eps)=>findfirst(<=(eps),tail)-1 for eps in (1e-4,1e-6,1e-8))
    report["rank_convention"]="chi is pooled across all left charge blocks; numerical rank thresholds stated explicitly"
    open(joinpath(OUT,"SVweights.csv"),"w") do io
        println(io,"rank,schmidt_weight,discarded_weight_after_rank")
        for i in eachindex(weights);println(io,"$i,$(weights[i]),$(tail[i+1])");end
    end
    report["status"]="passed";report["finished"]=string(now());save_summary(report)
    println("SCHMIDT_N6_PASS ",report["discarded_weight"]," chi_for_tail=",report["chi_for_tail"]," entropy=",report["entropy_nats"])
    # Deliberately do not serialize v or any coefficient matrix.
    true
end
main() || exit(2)
