using Serialization,SHA,LinearAlgebra,TOML
sha(p)=open(io->bytes2hex(sha256(io)),p)
function loadck(p)
    f=joinpath(p,"payload.jls")
    sha(f)==strip(read(joinpath(p,"sha256.txt"),String))||error("SHA mismatch $p")
    open(deserialize,f)
end
source,target=ARGS[1:2]
meta=loadck(joinpath(source,"run.ckpt")).meta
N=meta.nm
expected12=Dict((0,0,0)=>10806640,(0,0,1)=>32155445,(0,0,2)=>53036905,
    (0,0,3)=>72944177,(0,1,0)=>18626026,(0,1,1)=>55612834,(0,1,2)=>91573232)
source_ceiling=Dict{Tuple{Int,Int},Float64}()
for (a,b,ls) in ((0,0,0:2),(0,1,1:1))
    energies=Float64[]
    for l in ls
        r=loadck(joinpath(source,"blocks","s$(a)_s$(b)_L$l","result_h.ckpt"))
        append!(energies,[v.energy for v in r.rows])
    end
    source_ceiling[(a,b)]=maximum(energies)
end
checks=Dict{String,Any}[];allguard=true
for (a,b,l) in sort(collect(keys(expected12)))
    key="s$(a)_s$(b)_L$l";path=joinpath(target,"blocks",key)
    r=loadck(joinpath(path,"result_h.ckpt"));e=loadck(joinpath(path,"eig.ckpt"))
    r.meta.run==e.meta.run||error("Mixed eig/result identity")
    all(getproperty(meta,k)==getproperty(e.meta.run,k) for k in (:nm,:g,:package_sha,:runner_sha,:c2_phase_sha))||error("Different physical model")
    N==12 && e.dim!=expected12[(a,b,l)] && error("Dimension mismatch")
    k=length(e.energy);k>=min(e.meta.run.nev,e.dim)||error("Missing states")
    all(isfinite,e.energy)&&issorted(e.energy)||error("Invalid energies")
    h=maximum(x.rh for x in r.rows);c=maximum(x.rc for x in r.rows)
    h<1e-6&&c<1e-6||error("H/C2 residual failure")
    norm(e.vectors'*e.vectors-I)<1e-6||error("Orthogonality failure")
    gap=k>1 ? e.energy[end]-e.energy[end-1] : 0.0
    complete=k==e.dim
    guard=complete || (maximum(e.energy)>source_ceiling[(a,b)]+1e-6 && gap>1e-6)
    global allguard &= guard
    push!(checks,Dict("block"=>key,"dim"=>e.dim,"states"=>k,"H_residual"=>h,"C2_residual"=>c,
        "energy_ceiling"=>maximum(e.energy),"required_ceiling"=>source_ceiling[(a,b)],
        "terminal_gap"=>gap,"complete_finite_Hilbert_space"=>complete,"global_guard"=>guard,
        "eig_sha"=>sha(joinpath(path,"eig.ckpt","payload.jls"))))
    e=nothing;r=nothing;GC.gc(true)
end
open(joinpath(target,"target_audit.toml"),"w") do io
    TOML.print(io,Dict("N"=>N,"g"=>meta.g,"status"=>allguard ? "PASS" : "WINDOW_EXTENSION_NEEDED","checks"=>checks);sorted=true)
end
allguard||exit(32)
println("TARGET_AUDIT_PASS")
