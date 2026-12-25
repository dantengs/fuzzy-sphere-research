# Independently execute candidate common on the real N11 profile; no physics pass.
include(joinpath(@__DIR__,"../production/code/common.jl"))
length(ARGS)==2||error("export_identity.jl N11_PROFILE OUTPUT.toml")
profile,out=abspath.(ARGS);p=load_profile(profile);p["N"]==11||error("N11 identity required")
sem=semantic_identity(p);io=IOBuffer();TOML.print(io,Dict(string(k)=>v for (k,v) in pairs(sem));sorted=true)
text=String(take!(io));bytes2hex(sha256(text))==semantic_digest(p)||error("Semantic digest disagreement")
write_toml(out,Dict("status"=>"identity_only_not_scientific_acceptance","candidate_code_sha256"=>code_sha(),
    "semantic_sha256"=>semantic_digest(p),"semantic_toml"=>text,"semantic_identity"=>Dict(string(k)=>v for(k,v)in pairs(sem)),
    "profile_path"=>profile,"profile_sha256"=>hashfile(profile),"exporter_sha256"=>hashfile(@__FILE__)))
println("N11_IDENTITY_EXPORTED ",out)
