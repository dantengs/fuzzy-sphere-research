# Read-only frozen-source allocation diagnosis; all outputs stay beside script.
using FuzzifiED,FuzzifiED.SO3lver,KrylovKit,LinearAlgebra,Random,Profile,SHA,TOML,Serialization
const ROOT=abspath(joinpath(@__DIR__,"..",".."))
include(joinpath(ROOT,"code","so5_g_scan.jl"))
const OUT=get(ENV,"ALLOC_OUT",@__DIR__)
mkpath(OUT)
sha(p)=open(io->bytes2hex(sha256(io)),p)
comp=joinpath(dirname(pathof(FuzzifiED)),"so3lver","core","comp_operator.jl")
repair=joinpath(dirname(pathof(KrylovKit)),"eigsolve","lockedlanczos.jl")
@assert sha(comp)==get(ENV,"ALLOC_COMP_SHA","192f119b53be56e71b0e2069b149779e08f2fc70e9a00cd0373e8cbebaf9e0da")
@assert sha(repair)=="7ce6141ce43453d25eb35f0ec287a89b7b5bb9fa46e9581cadcf2b73a8ddebad"
FuzzifiED.ElementType=Float64;FuzzifiED.SilentStd=true;FuzzifiED.NumThreads=Threads.nthreads();BLAS.set_num_threads(1)
function summary(t)
    Dict("wall_seconds"=>t.time,"allocated_bytes"=>t.bytes,"gc_seconds"=>t.gctime)
end
function profile_summary(result)
    a=Dict{Tuple{String,String},Tuple{Int,Int}}()
    for r in result.allocs
        frame="external"
        for f in r.stacktrace
            file=string(f.file)
            if occursin("comp_operator.jl",file)||occursin("KrylovKit",file)||occursin("orthonormal",file)
                frame="$(f.func)@$(basename(file)):$(f.line)";break
            end
        end
        k=(string(r.type),frame);count,bytes=get(a,k,(0,0));a[k]=(count+1,bytes+r.size)
    end
    sorted=sort(collect(a);by=x->-x[2][2])
    [Dict("type"=>k[1],"frame"=>k[2],"sampled_count"=>v[1],"sampled_bytes"=>v[2]) for (k,v) in first(sorted,min(40,length(sorted)))]
end
function main()
    N=8
    setup=@timed begin
        qnd=[GetNeQNDiag(2N),GetLz2QNDiag(N,2),GetFlavQNDiag(N,2,[1,-1])]
        sec=stack([[n,((N+1)*n)%2,0] for n in 0:2N])
        segment_file=get(ENV,"ALLOC_SEGMENT_FILE","")
        seg=if isempty(segment_file)
            Random.seed!(20261005)
            sg=only(BuildSegSpaces(2N,sec,qnd,GetLzLpTerms(N,2),GetC2Terms(N,2,:SU),[Float64[0.]]))
            open(io->serialize(io,sg),joinpath(OUT,"segment.jls"),"w");sg
        else
            @assert sha(segment_file)==ENV["ALLOC_SEGMENT_SHA"]
            open(deserialize,segment_file)
        end
        space=BuildCompSpace([seg,seg],[2N,0,0],0)
        nn,dd,cc=ZhouGScan.build_terms(N)
        (H=BuildCompOperator(space,nn-.9437*dd),C=BuildCompOperator(space,cc))
    end
    H=setup.value.H;C=setup.value.C;D=H.cpspd.dim;x=normalize(randn(MersenneTwister(20261005),D))
    println("PREPARED N8 L0 s00 dim=$D");flush(stdout)
    y=H*x;preserved=copy(y);z=H*(.37*x);@assert y!==z && y==preserved && isapprox(z,.37*y;rtol=1e-13)
    actions=[summary(@timed H*x) for _ in 1:21]
    for seed in (20261005,20261006)
        input=normalize(randn(MersenneTwister(seed),D))
        for (name,output) in (("x",input),("Hx",H*input),("Cx",C*input))
            open(io->write(io,output),joinpath(OUT,"$(name)_$(seed).f64"),"w")
        end
    end
    Profile.Allocs.clear()
    Profile.Allocs.@profile sample_rate=0.02 begin
        for _ in 1:10;H*x;end
    end
    action_profile=profile_summary(Profile.Allocs.fetch());Profile.Allocs.clear()
    alg=LockedLanczos(krylovdim=16,maxiter=300,tol=1e-9,tol_lock=1e-11,verbosity=0)
    eigsolve(v->H*v,x,8,:SR,alg) # warm compilation before allocation accounting
    calls=Ref(0);bytes=Ref(0);wall=Ref(0.);gc=Ref(0.)
    function action(v)
        t=@timed H*v;calls[]+=1;bytes[]+=t.bytes;wall[]+=t.time;gc[]+=t.gctime;t.value
    end
    timed=@timed eigsolve(action,x,8,:SR,alg)
    E,V,info=timed.value
    @assert calls[]==info.numops && info.converged>=8
    residuals=[norm(H*v-e*v) for (e,v) in zip(E,V)]
    @assert maximum(residuals)<1e-7 && norm(hcat(V...)'*hcat(V...)-I)<1e-7
    ordinary=eigsolve(v->H*v,x,8,:SR,Lanczos(krylovdim=32,maxiter=300,tol=1e-9,verbosity=0))
    Eo,Vo,io=ordinary
    @assert io.converged>=8 && maximum(abs.(sort(E)[1:8]-sort(Eo)[1:8]))<1e-7
    ordinary_residuals=[norm(H*v-e*v) for (e,v) in zip(Eo,Vo)]
    @assert maximum(ordinary_residuals)<1e-7 && norm(hcat(Vo...)'*hcat(Vo...)-I)<1e-7
    open(io->write(io,hcat(V...)),joinpath(OUT,"locked_vectors.f64"),"w")
    open(io->write(io,hcat(Vo...)),joinpath(OUT,"ordinary_vectors.f64"),"w")
    Profile.Allocs.@profile sample_rate=0.005 eigsolve(v->H*v,x,8,:SR,alg)
    eig_profile=profile_summary(Profile.Allocs.fetch());Profile.Allocs.clear()
    maxblk=maximum(p[i+1]-p[i] for p in H.cpspf.ptr_st for i in 1:length(p)-1)
    result=Dict("N"=>N,"g"=>.9437,"dimension"=>D,"scope"=>"single ground s00L0 block; no production timing inference",
        "threads"=>Threads.nthreads(),"blas_threads"=>BLAS.get_num_threads(),"julia_version"=>string(VERSION),
        "segment_sha256"=>sha(get(ENV,"ALLOC_SEGMENT_FILE",joinpath(OUT,"segment.jls"))),
        "output_freshness_and_previous_result_preserved"=>true,
        "comp_sha256"=>sha(comp),"locked_sha256"=>sha(repair),"setup_inclusive_JIT"=>summary(setup),
        "actions"=>actions,"action_profile_sample_rate"=>.02,"action_profile_calls"=>10,"action_profile"=>action_profile,
        "eigsolve"=>summary(timed),"H_callback_calls"=>calls[],"H_callback_allocated_bytes"=>bytes[],
        "H_callback_wall_seconds"=>wall[],"H_callback_gc_seconds"=>gc[],
        "eig_noncallback_allocated_bytes"=>timed.bytes-bytes[],"eig_noncallback_wall_seconds"=>timed.time-wall[],
        "eig_profile_sample_rate"=>.005,"eig_profile"=>eig_profile,"max_original_H_residual"=>maximum(residuals),
        "locked_energies"=>E,"ordinary_energies"=>Eo,"ordinary_max_H_residual"=>maximum(ordinary_residuals),
        "locked_orthogonality"=>norm(hcat(V...)'*hcat(V...)-I),"ordinary_orthogonality"=>norm(hcat(Vo...)'*hcat(Vo...)-I),
        "worklist_entries"=>length(H.wklist),"destination_sectors"=>size(H.cpspf.idsec,2),"largest_output_channel"=>maxblk,
        "fresh_output_bytes"=>8D,"output_scratch_lower_bound_bytes"=>8maxblk*Threads.nthreads())
    open(io->TOML.print(io,result;sorted=true),joinpath(OUT,"profile_n8_results.toml"),"w")
    println("DONE ",summary(timed)," H_alloc=",bytes[]," noncallback_alloc=",timed.bytes-bytes[])
end
main()
