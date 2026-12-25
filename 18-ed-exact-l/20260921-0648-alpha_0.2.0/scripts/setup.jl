using Pkg
Pkg.activate(normpath(joinpath(@__DIR__, "..")))
Pkg.develop([PackageSpec(path=joinpath(@__DIR__,"..","packages","FuzzySphereCore")),
             PackageSpec(path=joinpath(@__DIR__,"..","models","SO5DQCP")),
             PackageSpec(path=joinpath(@__DIR__,"..","models","O5Vector"))])
Pkg.instantiate()
