using Pkg
isempty(Pkg.Registry.reachable_registries()) && Pkg.Registry.add("General")
Pkg.instantiate()
Pkg.status()
