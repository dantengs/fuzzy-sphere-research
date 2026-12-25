using Pkg
Pkg.offline(true)
Pkg.develop([PackageSpec(path=joinpath(@__DIR__, "..", "packages", "FuzzySphereCore")),
             PackageSpec(path=joinpath(@__DIR__, "..", "models", "SO5DQCP"))])
Pkg.instantiate()
