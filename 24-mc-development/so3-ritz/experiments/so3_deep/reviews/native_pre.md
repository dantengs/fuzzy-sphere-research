# Independent review of the compiled workers

**PASS — proceed with rs3 and us1 within their frozen scope.** No blocking defect or evidence of numerical input leakage was found.

| Stage | Archive SHA-256 | Status |
|---|---|---|
| rs3 | `d55d0a7b2d16df3adf87c4f6da44ee3f634a8ed9ab8c8d5daed278ffd5a74816` | PASS |
| us1 | `e6a154baee633b99efb09133bcd79aa8f411bab27fa592689b89be0bf8ca5eef` | PASS |

- Independently verified all 25 archive members and reproduced all six job pins. Both snapshots bind commit `5d118e4`.
- Both libraries match the native receipt, archived C++ source hashes, compiler flags and expected ELF symbols. Workers verify hashes before loading and require no compiler.
- All six jobs have empty input maps. Campaigns retain the separate verification gates and source bindings.

**Limitations:** Compute-node compatibility with `GLIBCXX_3.4.29`, POPCNT and executable library mappings remains untested. The double-build claim rests on the builder and receipt. Git ancestry relies on dispatcher verification. No historical comparison, execution, decryption or physical-result inspection occurred.

Independent of this archive review, Slurm job 29931 on one compute node loaded each pinned library and entered each routine's invalid-size branch. See the technical record (`abi1.json`). The loader check makes no claim for all other nodes or physical paths. The [extended failed-run check](../../../../../04-so3-ritz/20261215-ising/experiments/so3_deep/residual/failures/rs2_runtime.py) verified both failed workers' task and freeze hashes, node, single thread, lack of metrics, and exact internal membership. Archived rs2 SHA-256 remains 44fa0591e4c002f225230e59dc77b48ac5b8003be63904cfff5e4efe936ce5f9.
