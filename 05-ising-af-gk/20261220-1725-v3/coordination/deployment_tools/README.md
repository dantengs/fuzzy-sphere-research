# Prospective campaign infrastructure

This v3 directory preserves previous campaigns unchanged. It is not a scientific freeze or authorization to submit. Source pins, common contract, all production resources, package evidence and independent reviews must be supplied before freezing. The current example explicitly blocks freeze while the mixed Python/Julia ED runtime interface is incomplete.

Python runtime is read from the explicit inventory, including the executable byte digest. Preflight selects an available `epyc9755` allocation; its exact node-selection record is independently registered. Production and audit then pin that same physical node. No previous campaign node is inherited. Separate Slurm jobs do not imply one retained allocation.

Formal ED assets are `sealed.py`, `formal.py`, `formal.jl`, `sector_contract.py`, `CONTRACT.md`, plus the common infrastructure supervisor. `reference.py` is excluded. The exported ED contract bytes must equal the shared reference. The independent role whitelist is Git-commit-bound and flat. Python import origins are checked separately from the complete source/asset digest inventory, so Julia/text assets are also bound.

FuzzifiED is the formal independent backend. The Julia environment and installed files require their own frozen inventory, exact environment/command and nonphysical import preflight; see `MIXED_BACKEND_BINDING.md` in the parent directory. These interfaces are pending the runtime agent's final inventory and the source authors' sealed-wrapper/test interface. The current tool revision must not be used to freeze or run a Python-only fallback.

General command sequence, after all interfaces and reviews are complete: `freeze_bundle.py --spec SPEC --output FRESH_BUNDLE`; separately authorized upload; `render_preflight.py` to render an explicit-budget, private, no-requeue job; actual preflight; independent node-selection registration; `prepare_remote.py` to prepare a fresh run. These tools never submit jobs. Observer/capture and one-use custodian steps remain separate and preserve all failed attempts.

Schema numbers describe data formats, not campaign generations: `custodian-config/2`, `ising-af-gk-pre-execution/2`, `capture-lock/2`, `opaque-role-lock/1`, `isolated-role-bundle/1` and `compute-preflight-selection/1` remain their existing versions while their structures remain unchanged. A v3 campaign must not automatically rename them to `/3`. The reviewed nested registration adapter is included from the start.

Synthetic checks: `test_deployment_tools.py`, `test_campaign_infrastructure.py`, and `../custodian_tools/test_registration_compat.py` (Linux `python3 -B -E -s`). They construct dummy bytes and identities. No actual new source wrapper, Julia model or scientific audit is exercised by those fixtures. Final wrapper transport/fault tests and compute-node preflight are additional gates after reviewed source pins exist.
