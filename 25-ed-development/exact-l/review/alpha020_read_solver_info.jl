using FuzzySphereCore, Serialization, TOML
s=deserialize(ARGS[1])
i=s.info
r=Dict("dimension"=>size(s.V,1),"states"=>length(s.E),"method"=>string(i.method),
    "iterations"=>i.iterations,"restarts"=>get(i,:restarts,0),"matvecs"=>i.matvecs,
    "orthogonalization"=>string(i.orthogonalization),
    "maximum_relative_residual"=>maximum(s.residuals),
    "maximum_absolute_residual"=>maximum(i.absolute_residuals),
    "phase_seconds"=>Dict(string(k)=>v for (k,v) in pairs(i.phase_seconds)))
TOML.print(stdout,r;sorted=true)
