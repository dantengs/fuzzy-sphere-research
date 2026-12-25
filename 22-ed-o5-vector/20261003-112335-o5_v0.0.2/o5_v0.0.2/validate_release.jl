# Run after the final source is in place; final n6 receipt then becomes the
# exact file hashed by the independent oracle coverage comparison.
include(joinpath(@__DIR__,"validate_native.jl"))
include(joinpath(@__DIR__,"oracle","audit_nonzero_sectors.jl"))
