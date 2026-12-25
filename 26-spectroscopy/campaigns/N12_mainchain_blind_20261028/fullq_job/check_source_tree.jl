using SHA
include(ENV["TCC_XY_TCC_SOURCE"])
using .Tcc
got=Tcc.tree_digest(dirname(ENV["TCC_XY_TCC_SOURCE"]))
got==ENV["TCC_EXPECTED_TREE_SHA"] || error("frozen Tcc source-tree mismatch")
println("SOURCE_TREE_PASS ",got)
