module FuzzySphereSingleGPUValidation

"""
Phase 0 is an application-style validation harness.  The package module stays
intentionally empty so `Pkg.precompile()` can validate the project identity
without introducing a second CUDA implementation or an implicit backend.
"""
const CLAIM_STATUS = :computed_unvalidated

end
