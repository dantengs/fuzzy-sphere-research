using Pkg
Pkg.offline(true)
root=normpath(joinpath(@__DIR__,".."))
Pkg.develop([PackageSpec(path=joinpath(root,p)) for p in
    ("packages/FuzzySphereCore","models/SO5DQCP","models/O5Vector")])
Pkg.instantiate()
