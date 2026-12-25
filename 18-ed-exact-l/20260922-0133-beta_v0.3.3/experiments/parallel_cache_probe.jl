using FuzzySphereCore,Statistics,TOML,Test
const AM=FuzzySphereCore.AngularMomentum
function original_lookup(cache,key)
    AM._cached(()->1.0,cache,key)
end
function extracted_lookup(cache,key)
    shard=Int(mod(hash(key),UInt(32)))+1
    dict=cache.shards[shard];mutex=cache.locks[shard]
    lock(()->get!(() -> 1.0,dict,key),mutex)
end
function trial(f,keys)
    cache=AM.CoefficientCache()
    for k in keys;f(cache,k);end
    result=0.0
    for _ in 1:1000,k in keys;result+=f(cache,k);end
    result
end
keys=[(7,m,7,-m,k,0) for m in -7:2:7 for k in 0:2:14]
r=Dict{String,Any}()
for (name,f) in (("current",original_lookup),("extracted",extracted_lookup))
    trial(f,keys)
    data=[@timed trial(f,keys) for _ in 1:3]
    @test all(t.value==64000 for t in data)
    @test all(t.bytes<1024^2 for t in data)
    r[name]=Dict("seconds"=>[t.time for t in data],"bytes"=>[t.bytes for t in data])
end
function real_cg_trial(keys)
    value=0.0
    for _ in 1:1000,key in keys;value+=AM.cg(key...);end
    value
end
real_cg_trial(keys)
data=[@timed real_cg_trial(keys) for _ in 1:3]
@test all(t.bytes<1024^2 for t in data)
r["production_CG"]=Dict("seconds"=>[t.time for t in data],"bytes"=>[t.bytes for t in data])
TOML.print(stdout,r)
if !isempty(ARGS)
    open(io->TOML.print(io,r),ARGS[1],"w")
end
