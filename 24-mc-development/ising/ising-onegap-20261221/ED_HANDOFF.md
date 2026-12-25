# Independent ED source handoff

CLEAN. No relevant MC/ED outcomes, errors, trends or prior review conclusions in initial or automatically supplied inputs. No external memory, private MC materials or historical results consulted. Source only. No Julia execution, numerical validation or submission.

Branch codex/ising-onegap-fuzzified from 58f44b35f02e865319e8653f6f7ba7d528c1aece
Commit 0f02ab686aa56bfeb524eeb5f88b6025b29b9630
Standalone ONEGAP_CONTRACT.md v1 SHA-256 A44F2D47D6242FB23070F7E46E8E5BF1A17552641E7C59B4B43CCE2A8C47327A

Root verifies pins against actual files before staging. Snapshot only onegap.jl and unchanged model.jl from experiments/ising_fuzzified_benchmark plus the shared contract in isolated ED storage. The program records declared pins. Freeze inputs, command, runtime hashes and unique attempt before each run. No random sampling, fitting or truncation.

## Plan and checks

At N=Ne=5 use h=3.160, V0=9.5, V1=2.0. Ordered up/down pairs occur once. The normalized symmetric binomial vector and its antisymmetric (i-j) multiple give orthogonal projectors at each pair sum. model.jl checks the kernel with down annihilation index third. No background or half factor. In the fully up determinant the diagonal vanishes and a local flip costs matrix element -h. Moving the lone down from orbital 0 to 1 exchanges fermions, giving minus the pair off-diagonal (V0-V1)/2. These assembled checks test the absolute convention and signs.

All fixed-number determinants enter the global minimum. Exchange swaps adjacent flavor bits with one minus per double occupation. The kernel of L²+I+F selects exactly L=0 and F=-1 by positivity. Check involution, Hermiticity, commutators, kernel isolation and basis residuals. Diagonalize the entire kernel independently of overlap. D has equal amplitudes on singly occupied strings. Each replacement contributes its local up/down sign so their normalized sum includes all cross terms. Check orthonormality, L², exchange and X. Both projections use full spectral half evolution and independent dense exponential residuals.

Float64 diagnostics are numerical estimates. Group energies within 2 eta of minimum, require external separation above 4 eta, and estimate projector amplitude uncertainty by orthogonality defect plus 2 eta/(separation-2 eta). eta includes full-space residual, asymmetry and scale-weighted orthogonality and roundoff. A cluster need not be exactly degenerate. Missing sector, ambiguous isolation, absent or unresolved overlap, and cluster-only support block acceptance. Preserve partial estimates without treating them as verified. No replacement state.

## Allocated sequence

Independent review and root authorization first. ResearchCluster normal, constraint epyc9755, one task and one thread. Reuse Julia 1.11.7, FuzzifiED 2.0.1 and existing stdlibs LinearAlgebra and Random. From the staged source directory with fresh absolute OUT and STAGE set by coordinator, capture both streams privately from launch.

    R=/scratch/researcher/ising_af_gk_v3_20261220_ops/fuzzified
    export JULIA_DEPOT_PATH="$R/depot-r4" OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1
    "$R/runtime/julia-1.11.7/bin/julia" --startup-file=no --threads=1 --project="$R/project-r4" onegap.jl "$OUT" 0f02ab686aa56bfeb524eeb5f88b6025b29b9630 "$STAGE"

First run check only for versions, assembly, symmetry and trials. Require zero exit and check pass plus independently passed MC physical-path checks before authorizing 0.5. Require complete row and zero exit for physical stages. Only after representative pilot acceptance consider 1 then 2 individually. MC dt=0.025 with 0.0125 only at beta=2 uses the same continuous reference. Stop on failure, preserve every attempt including launch errors and timeouts. No automatic retries or expansion. Expose process status only. Lock outputs independently before authorized comparison. Never send states or energies to MC.

## Private reference.csv rows in order

    meta,source,contract_sha256,julia,fuzzified,stage,N,Ne,h,V0,V1,energy_convention,even_trial,odd_trial,split
    assembly,odd_dimension,max_sign_error,max_asymmetry,max_commutator
    check,pass
    global|odd,energy,dimension,multiplicity,width,separation,residual,orth,eta,weight,low,high,state
    gap,odd_minus_global,eta_sum
    finite,beta,theta,Zeven,Eeven,reven,Zodd,Eodd,rodd,odd_minus_even
    complete
    failure,phase,message

check ends before spectral rows. Z is squared norm and r relative vector discrepancy. Weight is squared trial projection with estimated low/high bounds. Infinite separation denotes no outside level. Failure replaces completion and can precede any remaining rows. Missing file or incomplete output also fails.
 
## B1 supplement • supersedes original pin and finite schema for refresh only

Continued CLEAN. Original source 0f02ab686aa56bfeb524eeb5f88b6025b29b9630 and all attempts remain preserved. New source 4b38d211788554bb598158ecfc089fcd439865bc. Same standalone contract and runtime. See ED_REFERENCE_SCHEMA.md for the authoritative interface and derivation. Append u_beta_even,u_beta_odd,u_beta_gap in total energy units. These are conditional numerical estimates. Propagate projection differences with u_beta + u_infinity. Missing or invalid estimates stop progression.

After independent delta review and root approval, operations only on ResearchCluster normal epyc9755. Use the environment and isolated staging above. One fresh deterministic invocation per required authorized beta (STAGE 0.5, 1 or 2), retaining built-in checks. No separate check invocation or dt repeats. Fresh OUT each time. Seal both streams and outputs separately, verify pins, retain prior attempts unchanged.

    "$R/runtime/julia-1.11.7/bin/julia" --startup-file=no --threads=1 --project="$R/project-r4" onegap.jl "$OUT" 4b38d211788554bb598158ecfc089fcd439865bc "$STAGE"

Static source inspection and git diff --check only. No numerical validation or execution by author.

