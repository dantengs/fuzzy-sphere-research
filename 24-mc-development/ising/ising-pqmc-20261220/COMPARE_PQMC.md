# PQMC comparison use

This ordinary post-lock script implements PLAN_PQMC.md's finite-projection
screen. Review and freeze it together with the final MC plan/source before
physical outputs are read. It imports the frozen pqmc.py/pqmc_table.py constants
and existing local/contrast criteria; use that exact source directory below.
The inspected MC source is 10239e1b6725f15158a75beafc50f62f5274be70;
ED source is 391fabf42864a9ccbd32f00177e7c0b97cfab908. PLAN_PQMC.md SHA256
is f6fb2925e7c057f6e75a4fef0c71471fa36e5170f35256973e553f1127f22afc.

After all MC tasks terminate (including failures), run the author's collector
once. After both final role outputs are locked and comparison is authorized:

    python -B /frozen/mc/pqmc_table.py /mc/results
    python -B compare_pqmc.py /mc/results /ed/results /fresh/report --source-dir /frozen/mc

The report preserves 216 chain tasks, three groups, 2592 level/gap rows and
20736 normalized matrix entries. It writes comparison.csv, matrices.csv,
diagnostics.csv, changes.csv, spread.csv, gates.json and report.md. Missing
tasks stay explicit. Chains are never pooled; existing half/chain/dt/spread
checks are reused. Beta changes and discrepancies from true sector minima
are descriptive. Only full chains receive the frozen ED agreement gates;
the author's local precision and mixing checks apply to every group.

G/T and K/T use the same positive sum of the four reference G diagonals.
No partial trace, fitted shift, rescaling, or ground-state gate is introduced.
`screen_passed` reports this screen only. `groundstate_converged` and
`enlargement_permitted` are always false; N10 needs a separate reviewed study.

The preparation check is syntax only. No scientific output was read or
processed while this script was written. Final independent source review
must bind this comparison script to the completed PLAN and author modules
before freezing the script. A contrast marked ok never overrides any local
chain flag. ED failure flags and all four finite-time trace dependencies are
required for a pass; neither matrix is normalized by a partial trace.
