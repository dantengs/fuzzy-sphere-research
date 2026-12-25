# Proposed shared-supervisor backend binding

Scope: infrastructure only. Base is MC commit `fa231542e3ffe3f41847def7455c721e24f9fd2c`, `experiments/ising_af_gk/supervisor.py`. This proposal does not modify either source branch, invoke Julia, select physical inputs, or authorize a run. The clean source owner applies and reviews the patch before a new source pin exists.

For MC, omit `ed_backend`; supplying one is rejected. Existing MC child environment remains unchanged. For formal ED, require exactly this object in the already SHA-bound role manifest:

```json
{
  "schema": "ed-julia-backend/1",
  "runtime_inventory": {"path": "REQUIRED_CANONICAL_ABSOLUTE_INVENTORY_JSON", "sha256": "REQUIRED_LOWERCASE_SHA256"},
  "file_manifest": {"path": "REQUIRED_CANONICAL_ABSOLUTE_RUNTIME_FILES_JSON", "sha256": "REQUIRED_LOWERCASE_SHA256"},
  "env": {
    "ED_JULIA": "REQUIRED_JULIA_ROOT/bin/julia",
    "ED_PROJECT": "REQUIRED_CANONICAL_ABSOLUTE_PROJECT_DIRECTORY",
    "JULIA_DEPOT_PATH": "REQUIRED_CANONICAL_ABSOLUTE_DEPOT_DIRECTORY",
    "JULIA_LOAD_PATH": "@:@stdlib",
    "JULIA_PKG_OFFLINE": "true",
    "JULIA_NUM_THREADS": "1",
    "JULIA_PKG_PRECOMPILE_AUTO": "0"
  },
  "argv": ["REQUIRED_ED_JULIA", "--startup-file=no", "--history-file=no", "--compiled-modules=no", "--threads=1", "--project=REQUIRED_ED_PROJECT", "REQUIRED_SOURCE_ROOT/formal.jl"],
  "assets": {"sealed.py": "REQUIRED_SHA256", "formal.py": "REQUIRED_SHA256", "formal.jl": "REQUIRED_SHA256", "sector_contract.py": "REQUIRED_SHA256", "CONTRACT.md": "REQUIRED_SHA256"}
}
```

All placeholder values must be replaced by independently reviewed metadata. The ED executable source root contains exactly those five assets plus `supervisor.py`; auxiliary reference, tests and documentation belong outside the executable source root. `assets` equals the matching entries of manifest `sources`; actual file bytes are checked. The command must exactly match the author-specified shell-free Julia command above. No arbitrary environment is inherited. The existing common `OPENBLAS_NUM_THREADS`, `OMP_NUM_THREADS` and `MKL_NUM_THREADS` remain fixed to `1`; `LD_PRELOAD`, user load-path overrides and extra backend fields are rejected.

The raw runtime inventory has schema `fuzzified-runtime-inventory/1` and a `file_manifest` object exactly equal to the role binding. Its pinned bytes carry the full upstream/package/tree/version/registry/library/BLAS provenance approved by the runtime reviewer. The generic supervisor validates fingerprints, not scientific claims in that evidence.

The file index has exactly `{schema, files, symlinks}`, with schema `runtime-file-bindings/1`. `files` maps canonical resolved absolute regular-file paths to lowercase SHA256. `symlinks` maps absolute link paths with canonical parents to exact literal link targets. Every regular target of a link is indexed; directory-link targets must stay within the declared Julia/project/depot roots. The supervisor streams every indexed file hash, verifies links, requires the Julia executable and Project/Manifest files, and compares the complete current file/link inventories of those three disjoint roots. Extra, missing, altered or special entries fail. Explicit loaded system-library targets outside these roots are still byte-checked through `files`. Inventory files themselves should live outside the three indexed roots to avoid self-reference.

After successful validation, the existing `starting` receipt event gains `ed_backend` evidence: schema `ed-julia-backend-checked/1`, SHA256 of canonical compact sorted JSON for the complete role backend object, runtime inventory SHA, file-index SHA, file count and link count. Event count remains unchanged. The future custodian must compare this evidence to the frozen manifest/preflight binding. No private numerical data is printed.

Only env/runtime/assets are implemented in this first proposal. The original supervisor's unbounded `communicate()` and absence of a process-group wall timer are not represented as resolved here. The independent source review requests those guards too. Their explicit nonphysical `process_limits` contract or author-owned formal-child guard must be settled and reviewed before execution; no new scientific wall/sample budget is chosen by this proposal.

Synthetic evidence: `test_supervisor_backend.py` uses inert fake Julia/package bytes and never executes Julia. It checks exact env/args/assets, full runtime inventory, mutation/extra-file/symlink rejection, duplicate fields, actual shared supervisor plus dummy worker/fd3/private receipts, MC environment invariance, and failure before worker start. Only ephemeral synthetic Fernet keys are used for established-library interoperability; no production key or ciphertext is accessed.
