# Pending mixed Python/Julia infrastructure contract

Formal ED is FuzzifiED.jl; Python supplies sealing and transport. The auxiliary Python reference implementation is excluded from the production ED snapshot. No scientific algorithm, parameter, sample budget or acceptance criterion is supplied here.

Known source interface: independent `sealed.py`, `formal.py`, `formal.jl`, `sector_contract.py`, `CONTRACT.md`; shared supervisor is infrastructure. The current exporter supports those exact flat assets and verifies the common contract bytes. Import preflight and custodian checks distinguish Python module origins from complete asset hashes. New synthetic regression filenames and the wrapper's dummy transport API must be confirmed by its author before final freeze.

The runtime agent will publish `fuzzified-runtime-inventory/1` with Julia executable/hash/version, exact project and Manifest bytes, registry and FuzzifiED identity/tree, complete runtime/package/artifact file inventory, library/BLAS origins, exact allowed environment and a metadata-only import command. Runtime plan currently uses Julia 1.10.10 and FuzzifiED 2.0.1. These labels are not substitutes for final file hashes or installed-tree verification.

Required final binding steps, still pending runtime inventory:

1. Freeze the exact backend inventory and any referenced absolute-file digest list as independent evidence, including the project/Manifest and source provenance. Reject incomplete or mutable origins; do not resolve packages at production launch.
2. Bind backend evidence into ED manifest and preparation metadata. Verify executable/environment/project/depot bytes before launch and again in post-lock custody. MC and ED remain isolated source roots and keys.
3. The shared supervisor reconstructs worker environment. It must explicitly accept only the reviewed hash-bound ED variables; merely exporting them in a Slurm script will not propagate them. Do not inherit arbitrary parent environment. Required variables are `ED_JULIA`, `ED_PROJECT`, `JULIA_DEPOT_PATH`, `JULIA_LOAD_PATH=@:@stdlib`, `JULIA_PKG_OFFLINE=true`, `JULIA_NUM_THREADS=1`, plus the three BLAS/OpenMP thread limits. Source authors must review this shared supervisor extension.
4. Julia command uses startup/history disabled, one thread, explicit project and `--compiled-modules=no`; the runtime agent recommends disabling cache generation/use and keeping package auto-precompile off. The independent author must adopt the exact reviewed command. Julia receives no key and closed stdin. Entire-process-group failure cleanup and private stdout/stderr custody remain mandatory.
5. Compute preflight may run only the reviewed metadata/package-import command and synthetic transport/fault fixtures. It must not execute `formal.jl`, build model operators, or call physical routines. Preserve the exact backend identity in sealed preflight evidence, then bind it through node selection and custody. The actual selected `epyc9755` node becomes this campaign's production/replay node.

The current example has `ed_backend.freeze_blocked=true`, enforced by the exporter. Do not clear that flag until the missing runtime/source interface implementation has independent exact-byte review. Existing v2 report replay retains its original node and files.
