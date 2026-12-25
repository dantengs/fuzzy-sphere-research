# Bounded same-node dense-contraction benchmark using actual immutable N12 bases.
# This measures only the BLAS contraction, not total solver speedup.
using FuzzifiED,FuzzifiED.SO3lver,Serialization,SHA,LinearAlgebra,TOML,Statistics
struct CPUTimeSpec
    sec::Int64
    nsec::Int64
end
function cpu_seconds()
    t=Ref(CPUTimeSpec(0,0))
    ccall(:clock_gettime,Cint,(Cint,Ref{CPUTimeSpec}),2,t)==0||error("CPU clock failure")
    t[].sec+t[].nsec*1e-9
end
sha(p)=open(io->bytes2hex(sha256(io)),p)
source,out=ARGS;mkpath(out)
path=joinpath(source,"segment_spaces.ckpt","payload.jls")
sha(path)==strip(read(joinpath(dirname(path),"sha256.txt"),String))||error("Basis checksum failure")
saved=open(deserialize,path)
saved.meta.nm==12||error("N12 benchmark only")
rows=Dict{String,Any}[]
candidates=[1,4,8,16,32,64]
scores=Dict(t=>0.0 for t in candidates)
FuzzifiED.ElementType=Float64
FuzzifiED.NumThreads=min(64,Threads.nthreads())
FuzzifiED.SilentStd=true
terms=GetDenIntTerms(12,2)
for group in (1,2)
    sp=saved.spaces[group]
    sector=argmax([size(a,1)*size(a,2) for a in sp.sts])
    A=sp.sts[sector]
    # Full target basis and Fock-row dimension; restrict only probe source width.
    # Input columns are copied once, outside timed intervals.
    width=min(128,size(A,2))
    B=copy(A[:,1:width]);C=zeros(size(A,2),width)
    op=OpMat(Operator(sp.bs[sector],sp.bs[sector],terms);num_th=64,disp_std=false)
    BLAS.set_num_threads(1)
    Y=*(op,B;num_th=1)
    mul!(C,A',Y);reference=copy(C)
    for pass in ("forward","reverse"),nt in (pass=="forward" ? candidates : reverse(candidates))
        GC.gc(true)
        BLAS.set_num_threads(1)
        probe=*(op,B;num_th=nt) # warm native sparse-times-multiple-RHS path
        nw=Float64[];nc=Float64[]
        for repeat in 1:3
            c0=cpu_seconds();t0=time_ns();probe=*(op,B;num_th=nt)
            push!(nw,(time_ns()-t0)/1e9);push!(nc,cpu_seconds()-c0)
        end
        nerr=norm(probe-Y)/max(norm(Y),eps())
        nerr<1e-10||error("Native worker-count numerical disagreement")
        push!(rows,Dict("kernel"=>"OpMat_times_basis_columns","pass"=>pass,"group_spin"=>group-1,
            "sector"=>sector,"fock_rows"=>size(A,1),"target_columns"=>size(A,2),
            "source_probe_columns"=>width,"worker_threads"=>nt,"blas_threads"=>1,
            "wall_seconds"=>nw,"CPU_seconds"=>nc,"median_wall_seconds"=>median(nw),
            "average_busy_cores"=>sum(nc)/sum(nw),"relative_error_vs_one_thread"=>nerr))
        println("NATIVE_BENCH pass=$pass group=$(group-1) nt=$nt median_s=$(median(nw)) busy=$(sum(nc)/sum(nw))");flush(stdout)
        BLAS.set_num_threads(nt);@assert BLAS.get_num_threads()==nt
        mul!(C,A',Y) # warm dense contraction, fixed physical input
        wall=Float64[];cpu=Float64[]
        for repeat in 1:3
            c0=cpu_seconds();t0=time_ns();mul!(C,A',Y)
            push!(wall,(time_ns()-t0)/1e9);push!(cpu,cpu_seconds()-c0)
        end
        err=norm(C-reference)/max(norm(reference),eps())
        err<1e-10||error("BLAS thread-count numerical disagreement")
        med=median(wall);scores[nt]+=med
        push!(rows,Dict("kernel"=>"basis_adjoint_times_operator_image","pass"=>pass,
            "group_spin"=>group-1,"sector"=>sector,"fock_rows"=>size(A,1),
            "target_columns"=>size(A,2),"source_probe_columns"=>width,"blas_threads"=>nt,
            "wall_seconds"=>wall,"CPU_seconds"=>cpu,"median_wall_seconds"=>med,
            "average_busy_cores"=>sum(cpu)/sum(wall),"relative_error_vs_blas1"=>err))
        println("BLAS_BENCH pass=$pass group=$(group-1) nt=$nt median_s=$med busy=$(sum(cpu)/sum(wall))");flush(stdout)
    end
end
best=minimum(values(scores))
# Prefer fewer threads within5% of fastest measured aggregate, reducing overhead.
selected=minimum(t for t in candidates if scores[t]<=1.05best)
receipt=Dict("N"=>12,"basis_sha256"=>sha(path),"candidate_threads"=>candidates,
    "selected_threads"=>selected,"measurements"=>rows,"aggregate_median_seconds"=>Dict(string(k)=>v for (k,v) in scores),
    "scope"=>"actual N12 full-row/full-target segment-basis local-density action and contraction with128 source columns; separate native-worker/BLAS sweeps, not an end-to-end speedup claim",
    "selection"=>"smallest thread count within5percent of fastest summed median")
open(joinpath(out,"blas_benchmark.toml"),"w") do io;TOML.print(io,receipt;sorted=true);end
write(joinpath(out,"selected_threads.txt"),string(selected)*"\n")
println("SELECTED_BLAS_THREADS=$selected")
