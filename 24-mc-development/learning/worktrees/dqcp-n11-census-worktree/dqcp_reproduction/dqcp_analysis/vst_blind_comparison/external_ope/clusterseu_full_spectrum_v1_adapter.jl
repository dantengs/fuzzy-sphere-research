#!/usr/bin/env julia

"""Fail-closed ResearchCluster reader for ``dqcp-full-spectrum-kk/v1``.

This adapts the actual producer contract in
``dqcp_full_spectrum_kk_shard_20260905_v1.jl``: serialized schema-v1 named
tuples, `zero_generalized`, five Cartan labels, and full vectors in `levels`.
The exact basis is rebuilt as `Basis(Confs(4N,[2N,0,0,0],dqcp_qnd(N)), labels,
dqcp_qnf(N))`.  It deliberately does no diagonalization and retains signed
complex K†K coefficients from `k2_modes.csv`.

Current N9/N10 manifests only bind the zero-weight G tensor component.  A
second state from that cache is *not* automatically H: degeneracy/energy is
not an SO(5) component identity.  The adapter therefore permits schema/leg
inspection, but refuses a scientific worker until two probe-validated G/H or
F/G component legs are manifest-bound.
"""

include(joinpath(@__DIR__, "external_ope_cache_core.jl"))
using .ExternalOPECacheCore
const DQCP_SOURCE_ROOT=get(ENV,"DQCP_SOURCE_ROOT",get(ENV,"DQCP_PROJECT_ROOT",normpath(joinpath(@__DIR__,"..","..",".."))))
const KPROJ_SOURCE=joinpath(DQCP_SOURCE_ROOT,"dqcp_k_projection","dqcp_k_projection.jl")
isfile(KPROJ_SOURCE) || error("missing dqcp_k_projection source under DQCP_SOURCE_ROOT")
include(KPROJ_SOURCE)
using Serialization, TOML, LinearAlgebra, SHA

const ADAPTER_SCHEMA = "dqcp-full-spectrum-kk/v1"
const ADAPTER_MODEL = "so5_dqcp_sp4_half_filled"
const PAYLOAD_KEYS = (:schema_version,:model_id,:cache_kind,:nm,:nf,:ne,:u0,:v0,:sector,:basis_dim,:state_count,:levels)
const LEVEL_KEYS = (:state_index,:operator_id,:energy,:ell,:l2,:c2,:h_residual,:l2_residual,:c2_residual,:state)

sha(path) = sha256_file(path)
function csvrows(path)
    lines=readlines(path); length(lines)>=2 || error("empty CSV: $path")
    names=Symbol.(split(first(lines), ','))
    [NamedTuple{Tuple(names)}(Tuple(split(line, ',';keepempty=true))) for line in lines[2:end] if !isempty(line)]
end
field(row,key)=hasproperty(row,key) ? getproperty(row,key) : error("missing CSV column $key")
ints(x)=isempty(x) ? Int[] : parse.(Int,split(x,';'))
function signed_coefficients(row)
    hasproperty(row,:coefficient_real) && hasproperty(row,:coefficient_imag) || error("abs2-only KK artifact")
    re=parse.(Float64,split(row.coefficient_real,';')); im=parse.(Float64,split(row.coefficient_imag,';'))
    length(re)==length(im) || error("coefficient columns mismatch")
    c=ComplexF64.(re .+ im.*1im); abs(sum(abs2,c)-1)<=1e-10 || error("KK coefficient norm failed")
    c
end
function rebuilt_basis(nm,labels)
    cfs=Confs(4nm,[2nm,0,0,0],dqcp_qnd(nm))
    Basis(cfs,collect(labels),dqcp_qnf(nm))
end
function basis_digest(nm,labels,dim)
    bytes2hex(sha256("dqcp-full-spectrum-kk/v1|$(nm)|$(join(labels,','))|$(dim)"))
end
function read_cache(entry,nm)
    path=String(entry["path"]); isfile(path) || error("missing cache: $path")
    sha(path)==lowercase(String(entry["sha256"])) || error("cache SHA mismatch: $path")
    p=open(deserialize,path)
    all(k->hasproperty(p,k),PAYLOAD_KEYS) || error("incomplete v1 payload")
    p.schema_version==1 && p.model_id==ADAPTER_MODEL && p.cache_kind=="zero_generalized" || error("wrong v1 payload identity")
    p.nm==nm && p.nf==4 && p.ne==2nm && p.u0==1.0 && p.v0==-TUNED_V_OVER_U[nm] || error("wrong model/filling/coupling")
    labels=(Int(p.sector.particle_hole),Int(p.sector.cartan_x1),Int(p.sector.cartan_x2),Int(p.sector.exchange_x),Int(p.sector.rotation_y))
    b=rebuilt_basis(nm,labels); b.dim==p.basis_dim || error("basis dimension mismatch")
    basis_digest(nm,labels,b.dim)==lowercase(String(entry["basis_sha256"])) || error("basis identity digest mismatch")
    p.state_count==length(p.levels) || error("state count mismatch")
    for (i,l) in enumerate(p.levels)
        all(k->hasproperty(l,k),LEVEL_KEYS) || error("bad level schema")
        Int(l.state_index)==i && length(l.state)==b.dim && abs(norm(l.state)-1)<=1e-8 || error("cache level identity/norm failed")
    end
    (path=path,payload=p,basis=b,labels=labels,cache_sha256=lowercase(String(entry["sha256"])),basis_hash=lowercase(String(entry["basis_sha256"])))
end
function cache_map(m)
    result=Dict{String,Any}()
    for e in m["cache_files"]
        haskey(result,String(e["path"])) && error("duplicate cache path")
        result[String(e["path"])]=read_cache(e,Int(m["nm"]))
    end
    result
end
function role(m,caches,name)
    haskey(m,"state_roles") && haskey(m["state_roles"],name) || error("missing state role $name")
    s=m["state_roles"][name]
    for k in ("k2_modes_path","k2_modes_sha256","channel_id","mode_index","source_cache")
        haskey(s,k) || error("role $name lacks $k")
    end
    sha(s["k2_modes_path"])==lowercase(String(s["k2_modes_sha256"])) || error("k2_modes hash mismatch")
    rows=csvrows(s["k2_modes_path"])
    hit=filter(r->parse(Int,field(r,:nm))==Int(m["nm"]) && field(r,:channel_id)==s["channel_id"] && parse(Int,field(r,:mode_index))==Int(s["mode_index"]),rows)
    length(hit)==1 || error("ambiguous signed K2 mode for $name")
    cache=get(caches,String(s["source_cache"]),nothing); cache===nothing && error("undeclared source cache for $name")
    r=only(hit); idx=ints(field(r,:raw_state_indices)); c=signed_coefficients(r)
    length(idx)==length(c) && all(1<=i<=cache.payload.state_count for i in idx) || error("raw state index mismatch")
    raw=[ComplexF64.(cache.payload.levels[i].state) for i in idx]
    leg=projected_leg(name,"$(s["channel_id"]):$(s["mode_index"])",["$(cache.path)#$(i)" for i in idx],raw,c,cache.cache_sha256,cache.basis_hash;k2=parse(Float64,field(r,:k2)),energy=parse(Float64,field(r,:energy)),energy_variance=parse(Float64,field(r,:energy_variance)))
    replay=sum((c[i].*raw[i] for i in eachindex(c));init=zeros(ComplexF64,length(leg.state)))
    norm(replay-leg.state)<=1e-11 || error("complex KK replay failed")
    return leg,cache
end
function scalar_candidates(nm)
    spec=dqcp_model_spec(nm,1.0,-TUNED_V_OVER_U[nm]); assert_dqcp_model(spec); FuzzifiED.ObsNormRadSq=nm
    d=GetDensityObs(nm,NF_DQCP); p=GetPairingObs(nm,NF_DQCP,spec.omega;mom_incr=false)
    (StoreComps(d'*d),StoreComps(p'*p),spec)
end
function op(basis,observable,l)
    Operator(basis,SimplifyTerms(GetComponent(observable,l,0.0)))
end
function load_external_ope_adapter(m)
    get(m,"cache_bundle","")==ADAPTER_SCHEMA || error("wrong cache bundle")
    nm=Int(m["nm"]); nm in 6:10 || error("unregistered N")
    FuzzifiED.NumThreads=Threads.nthreads(); caches=cache_map(m)
    vacuum,c0=role(m,caches,"vacuum"); singlet,c1=role(m,caches,"singlet"); stress,c2=role(m,caches,"stress")
    c0.basis.dim==c1.basis.dim==c2.basis.dim && c0.labels[5]==1 || error("singlet role bases/source orientation mismatch")
    max(vacuum.k2,singlet.k2,stress.k2)<=0.25+1e-10 || error("KK cutoff failed")
    # Do not identify a second T state by energy/degeneracy.  The required
    # component labels must be frozen independently of all continuum targets.
    rs=get(m,"tensor_components",String[]); rs isa Vector && length(rs)>=2 || error("BLOCKED_TENSOR_COMPONENTS: N9 and N10 have only one validated zero-weight G leg; need cache-bound G/H or validated charged F/G leg")
    tensor=first.(role.(Ref(m),Ref(caches),String.(rs)))
    all(x->x.k2<=0.25+1e-10,tensor) || error("tensor KK cutoff failed")
    all(x->x.id != tensor[1].id,tensor[2:end]) || error("tensor component legs may not be duplicated")
    # The remainder is intentionally concrete only after the manifest carries
    # probe terms/normalizers.  There is no safe generic choice of H or F.
    haskey(m,"tensor_probes") || error("BLOCKED_TENSOR_PROBES: frozen G/H or F/G probe table is absent")
    error("BLOCKED_TENSOR_PROBES: no site-validated probe implementation was supplied; refusing unverified tensor contractions")
end
function inspect(path)
    m=TOML.parsefile(path); get(m,"cache_bundle","")==ADAPTER_SCHEMA || error("wrong cache bundle")
    cs=cache_map(m); println("PASS schema=$(ADAPTER_SCHEMA) N=$(m["nm"]) cache_count=$(length(cs))")
    for (_,c) in sort(collect(cs);by=x->x[1]); println("CACHE labels=$(join(c.labels,',')) dim=$(c.basis.dim) states=$(c.payload.state_count) sha=$(c.cache_sha256)") end
    if haskey(m,"state_roles")
        for name in ("vacuum","singlet","stress")
            l,_=role(m,cs,name); println("ROLE $name k2=$(l.k2) energy=$(l.energy) norm=$(norm(l.state))")
        end
    else
        println("ROLE_MAP absent: cache schema/identity inspection only")
    end
    println("INSPECT_ONLY no contractions/bootstrap/output/submission")
end
if abspath(PROGRAM_FILE)==abspath(@__FILE__)
    length(ARGS)==2 && ARGS[1]=="--inspect" || error("usage: $(@__FILE__) --inspect TASK.toml")
    inspect(ARGS[2])
end
