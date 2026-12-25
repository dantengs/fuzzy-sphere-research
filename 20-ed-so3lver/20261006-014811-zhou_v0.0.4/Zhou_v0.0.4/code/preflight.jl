using FuzzifiED,KrylovKit,SHA,TOML
sha(p)=open(io->bytes2hex(sha256(io)),p)
root=dirname(@__DIR__)
repair=joinpath(dirname(pathof(KrylovKit)),"eigsolve","lockedlanczos.jl")
@assert startswith(abspath(repair),joinpath(root,"KrylovKit.jl"))
@assert sha(repair)=="7ce6141ce43453d25eb35f0ec287a89b7b5bb9fa46e9581cadcf2b73a8ddebad"
@assert sha(joinpath(dirname(pathof(FuzzifiED)),"so3lver","core","comp_operator.jl"))=="192f119b53be56e71b0e2069b149779e08f2fc70e9a00cd0373e8cbebaf9e0da"
@assert Meta.parseall(read(joinpath(@__DIR__,"locked_g_scan.jl"),String)) isa Expr
@assert Meta.parseall(read(joinpath(@__DIR__,"performance.jl"),String)) isa Expr
println("PREFLIGHT_PASS Julia=",VERSION," FuzzifiED=",pathof(FuzzifiED)," KrylovKit=",pathof(KrylovKit))
