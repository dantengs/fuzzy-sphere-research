# N=2 ED v3 receiver source handoff

CLEAN. Commit ad4add66cf162b5f6d77c128ed166e865a1fa5f2 in experiments/ising_af_gk_reference/.
SHA256SUMS SHA-256 e00657227c06612cc83594486bb594a42411a7b6398ce1c9e760c866dc30b1ef.
Contract SHA-256 62585602a637daeec346c02c49b21888b6c85c6760a08b30a76eec0e18afbf0d.
Julia driver SHA-256 f31cb15898d96581bc434eaa1d1a9713a355922d3621d545b4b5aebb527e0e5b.
Receiver SHA-256 b89db96ac4a959c01666d5bf9d99ff8b7f4efffa28dd483c7c7cb929d00693e9.

All 35 synthetic tests passed. The Julia driver and common contract remain
byte-identical. No physics or Julia execution by the ED author.
See ED_RUNTIME_INTERFACE.md for the exact test command, manifest-bound
environment and private rejected-record handling. The receiver rejects
inconsistent histories before promotion. A failed attempt cannot certify.
Snapshots remain volatile until sealing. Private evidence retention
depends on the monitored supervisor pipe.

FuzzifiED 2.0.1 and standard LinearAlgebra only. No JSON.jl or JSON3.jl.
Retain --compiled-modules=no. Bind the final compatible Julia runtime
from independently verified inventory. Pending independent receiver review,
infrastructure verification, joint freeze and allocated-node preflight.
