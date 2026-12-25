using Test
length(ARGS)==1 || error("usage: driver DEPLOY")
const DEPLOY=abspath(ARGS[1])
module ExporterLoad
include(joinpath(Main.DEPLOY,"experiments","legacy_n8_q11_export.jl"))
end
module JointRefinementTests
include(joinpath(Main.DEPLOY,"test","test_legacy_q11_joint_refinement.jl"))
end
module AcceptanceMatcherTests
include(joinpath(Main.DEPLOY,"test","test_n8_acceptance_match.jl"))
end
module Q11ContractTests
include(joinpath(Main.DEPLOY,"test","test_n8_q11_eight_sector_contract.jl"))
end
