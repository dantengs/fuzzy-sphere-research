#!/usr/bin/env julia
# N6--N9 cache-backed scientific adapter.
#
# The manifest binds v7 full-spectrum pair01/pair07/pair13 provenance and the
# two newly produced charged endpoint shards (F_01_02 and V_07_08). State roles
# are selected only by signed K2 rows declared in the manifest. This replaces
# the legacy full-spectrum adapter as the production N6--N9 entry point.
if !isdefined(Main, :ExternalOPECacheCore)
    Base.include(Main, joinpath(@__DIR__, "external_ope_cache_core.jl"))
end
module N6N9CachedScientificAdapter
using TOML, Serialization, SHA, LinearAlgebra
# The generic worker constructs and checks these records in Main.  Import its
# single cache-core module rather than creating a nested, nominally distinct
# copy whose CacheContract/ProjectedLeg types cannot dispatch in the worker.
using ..ExternalOPECacheCore
const DQCP_SOURCE_ROOT=get(ENV,"DQCP_SOURCE_ROOT",get(ENV,"DQCP_PROJECT_ROOT",normpath(joinpath(@__DIR__,"..","..",".."))))
const KPROJ_SOURCE=joinpath(DQCP_SOURCE_ROOT,"dqcp_k_projection","dqcp_k_projection.jl")
isfile(KPROJ_SOURCE) || error("missing dqcp_k_projection under DQCP_SOURCE_ROOT")
include(KPROJ_SOURCE)
export load_external_ope_adapter,inspect
sha(path)=sha256_file(path)
basis_contract_hash(nm,labels)=bytes2hex(SHA.sha256("model=so5_dqcp_sp4_half_filled|nm=$(nm)|labels=$(join(labels,','))"))
function payload_labels(payload)
 s=getproperty(payload,:sector); s isa Tuple ? Int.(s) : Int.(Tuple(values(s)))
end
function rows(path)
 lines=readlines(path); length(lines)>1 || error("empty signed K2 CSV")
 names=Symbol.(split(first(lines),',')); [NamedTuple{Tuple(names)}(Tuple(split(x,',';keepempty=true))) for x in lines[2:end] if !isempty(x)]
end
function coeff(row)
 re=parse.(Float64,split(String(row.coefficient_real),';')); im=parse.(Float64,split(String(row.coefficient_imag),';'))
 c=ComplexF64.(re .+ im .* 1im); length(re)==length(im) && abs(sum(abs2,c)-1)<=1e-10 || error("signed coefficient contract failed"); c
end
function cache(entry,nm)
 path=String(entry["path"]); isfile(path) && sha(path)==String(entry["sha256"]) || error("cache path/SHA mismatch: $path")
 p=open(deserialize,path); getproperty(p,:nm)==nm && hasproperty(p,:levels) && hasproperty(p,:basis_dim) || error("cache payload identity mismatch")
 length(p.levels)==getproperty(p,:state_count) || error("cache state-count mismatch")
 all(x->length(x.state)==p.basis_dim && abs(norm(x.state)-1)<=1e-8,p.levels) || error("cache norm/basis mismatch")
 basis_contract_hash(nm,payload_labels(p))==String(entry["basis_sha256"]) || error("cache basis-contract hash mismatch")
 return (path=path,digest=String(entry["sha256"]),basis_hash=String(entry["basis_sha256"]),payload=p)
end
function role(name,role_spec,caches,nm)
 source=caches[String(role_spec["source_cache"])]
 if get(role_spec,"selection_rule","")=="exact_ell_c2_fixed_ordinal"
  spin=Int(role_spec["spin"]); c2=Float64(role_spec["c2"]); ordinal=Int(role_spec["ordinal"])
  candidates=filter(x->Int(x.ell)==spin && abs(Float64(x.c2)-c2)<=1e-8,source.payload.levels)
  sort!(candidates;by=x->Float64(x.energy)); length(candidates)>=ordinal || error("missing exact quantum-number role $name")
  level=candidates[ordinal]; raw=ComplexF64.(level.state)
  return projected_leg(name,"exact_ell$(spin)_c2$(c2):ordinal$(ordinal)",["$(source.path)#$(level.state_index)"],
   [raw],ComplexF64[1],source.digest,source.basis_hash;k2=Float64(role_spec["k2"]),energy=Float64(level.energy),energy_variance=0.0)
 end
 mode_rows=rows(String(role_spec["k2_modes_path"])); digest=String(role_spec["k2_modes_sha256"])
 sha(String(role_spec["k2_modes_path"]))==digest || error("signed K2 artifact SHA mismatch")
 hit=only(filter(r->parse(Int,r.nm)==nm && String(r.channel_id)==String(role_spec["channel_id"]) && parse(Int,r.mode_index)==Int(role_spec["mode_index"]),mode_rows))
 idx=parse.(Int,split(String(hit.raw_state_indices),';')); c=coeff(hit)
 length(idx)==length(c) && all(i -> 1 <= i <= source.payload.state_count,idx) || error("role raw-index mismatch")
 raw=[ComplexF64.(source.payload.levels[i].state) for i in idx]
 projected_leg(name,"$(hit.channel_id):$(hit.mode_index)",["$(source.path)#$(i)" for i in idx],raw,c,source.digest,source.basis_hash;k2=parse(Float64,hit.k2),energy=parse(Float64,hit.energy),energy_variance=parse(Float64,hit.energy_variance))
end
function inspect(manifest_path)
 m=TOML.parsefile(manifest_path); nm=Int(m["nm"]); nm in 6:9 || error("N6--N9 only")
 caches=Dict(String(x["id"])=>cache(x,nm) for x in m["cache_provenance"])
 println("PASS N=$nm cache_count=$(length(caches)) source-only inspection")
 for name in ("vacuum","S","stress","T_G","T_F","V")
  haskey(m["state_roles"],name) || error("missing role $name")
  leg=role(name,m["state_roles"][name],caches,nm); println("ROLE $name id=$(leg.id) k2=$(leg.k2) variance=$(leg.energy_variance)")
 end
end
function load_external_ope_adapter(m)
 nm=Int(m["nm"]); nm in 6:9 || error("N6--N9 only")
 get(m,"protocol_id","")=="dqcp-vst-blind-comparison/v1" || error("wrong protocol")
 caches=Dict(String(x["id"])=>cache(x,nm) for x in m["cache_provenance"])
 required=Set(("zero_pair01","zero_pair07","zero_pair13","F_source","F_target","V_source","V_target"))
 required<=Set(keys(caches)) || error("BLOCKED_CACHE_GAP: required cache IDs=$(join(sort(collect(required)),',')); have=$(join(sort(collect(keys(caches))),','))")
 roles=Dict(name=>role(name,m["state_roles"][name],caches,nm) for name in ("vacuum","S","stress","T_G","T_F","V"))
 all(x->x.k2<=0.25+1e-10 && x.energy_variance<=Float64(get(m,"max_energy_variance",1e-8)),values(roles)) || error("KK role gate failed")
 # The common contraction kernel must receive actual sparse actions, not
 # numbers supplied by TOML.  The manifest therefore names a locally deployed
 # action factory; its SHA is checked before include and it must return the
 # complete generic-worker adapter bundle after these cache legs are injected.
 f=String(m["action_factory_path"]); isfile(f) && sha(f)==String(m["action_factory_sha256"]) || error("action-factory path/SHA mismatch")
 include(f); isdefined(@__MODULE__,:build_n6_n9_actions) || error("action factory omitted build_n6_n9_actions")
 return Base.invokelatest(build_n6_n9_actions,m,caches,roles)
end
end
const load_external_ope_adapter=N6N9CachedScientificAdapter.load_external_ope_adapter
if abspath(PROGRAM_FILE)==abspath(@__FILE__)
 length(ARGS)==2 && ARGS[1]=="--inspect" || error("usage: $(@__FILE__) --inspect MANIFEST.toml")
 N6N9CachedScientificAdapter.inspect(ARGS[2])
end
