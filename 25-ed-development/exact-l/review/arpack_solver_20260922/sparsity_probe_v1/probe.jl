using LinearAlgebra, SparseArrays, Serialization, TOML, Random, Statistics
const ROOT=ARGS[1];const OUT=ARGS[2]
ispath(OUT) && error("Refusing existing output")
mkpath(OUT)
BLAS.set_num_threads(1)
function stats(A)
    thresholds=[0.,1e-14,1e-12,1e-10,1e-8]
    counts=zeros(Int,length(thresholds));maxabs=0.;total2=0.
    for a in A
        v=abs(a);isfinite(v)||error("Nonfinite matrix")
        maxabs=max(maxabs,v);total2+=abs2(a)
        for i in eachindex(thresholds);counts[i]+=v>thresholds[i];end
    end
    Dict("rows"=>size(A,1),"columns"=>size(A,2),"entries"=>length(A),
         "thresholds_absolute"=>thresholds,"nonzeros_above_threshold"=>counts,
         "density_above_threshold"=>counts./length(A),"max_abs"=>maxabs,
         "frobenius_norm"=>sqrt(total2),"dense_payload_bytes"=>sizeof(A))
end
function timed(A,x,y)
    mul!(y,A,x)
    median([(@elapsed mul!(y,A,x)) for _=1:7])
end
function one(name,path,g)
    println("START ",name);flush(stdout)
    loadtime=@elapsed p=deserialize(path)
    r=Dict{String,Any}("name"=>name,"input"=>path,"coupling"=>g,"load_seconds"=>loadtime,
        "Hd"=>stats(p.Hd),"Hp"=>stats(p.Hp))
    mergetime=@elapsed H=p.Hd+g*p.Hp
    p=nothing;GC.gc()
    r["H"]=stats(H);r["merge_seconds"]=mergetime
    # sparse() drops exact zeros only. No numerical thresholding is performed.
    converttime=@elapsed S=sparse(H)
    r["sparse_conversion_seconds"]=converttime;r["sparse_nnz"]=nnz(S)
    r["sparse_payload_bytes"]=sizeof(S.nzval)+sizeof(S.rowval)+sizeof(S.colptr)
    r["exact_storage_ratio_sparse_over_dense"]=r["sparse_payload_bytes"]/sizeof(H)
    x=randn(MersenneTwister(42),size(H,1));normalize!(x);yd=similar(x);ys=similar(x)
    BLAS.set_num_threads(1)
    r["dense_matvec_1thread_seconds"]=timed(H,x,yd)
    r["sparse_matvec_1thread_seconds"]=timed(S,x,ys)
    r["action_absolute_error"]=norm(yd-ys)
    r["action_relative_error"]=norm(yd-ys)/max(norm(yd),eps())
    r["action_relative_error"]<1e-12||error("Sparse conversion changed action")
    BLAS.set_num_threads(4);r["dense_matvec_4thread_seconds"]=timed(H,x,yd);BLAS.set_num_threads(1)
    r["scope"]="Saved SO5 target matrices; exact CSC conversion, no threshold truncation. Threshold counts are diagnostic only. Matvec uses Julia SparseArrays, not FuzzifiED OpenMP kernel. No basis construction, H assembly or eigensolve."
    open(io->TOML.print(io,r),joinpath(OUT,name*".toml"),"w")
    println("DONE ",name," density=",r["H"]["density_above_threshold"]," storage_ratio=",r["exact_storage_ratio_sparse_over_dense"]," dense1=",r["dense_matvec_1thread_seconds"]," sparse1=",r["sparse_matvec_1thread_seconds"]);flush(stdout)
end
n8="/nfs/work/researcher/alpha_0.1.0_memory/exactl_so5_irreps_n8_20260921_2142/results"
for name in ("singlet","vector","tensor")
    one("N8_"*name,joinpath(n8,name,"reduced.jls"),-.8904);GC.gc()
end
one("N10_scalar",joinpath(ROOT,"results/N10_scalar_bridge_20260922_v1/reduced.jls"),-.9437);GC.gc()
one("N10_vector",joinpath(ROOT,"results/N10_vector_repair_v1/reduced.jls"),-.9437)
println("ALL_COMPLETE")
