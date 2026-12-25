# Use the ordinary project environment prepared by scripts/setup.jl.
# No dependency on a donor worktree or a copied model source directory.
let root = normpath(joinpath(@__DIR__, ".."))
    root in LOAD_PATH || pushfirst!(LOAD_PATH,root)
end
