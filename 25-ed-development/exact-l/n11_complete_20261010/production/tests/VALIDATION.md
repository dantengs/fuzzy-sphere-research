# Compute-node validation status

The root controller reported the following actual Slurm smoke outcomes in this session:

- **3258**: N4 passed all 73 numerical tests. N6 stopped because the initially supplied tuning fixture had only anchor blocks and lacked `s0_s0_L1`. No numerical failure was reported.
- **3259**: N4 passed 73 tests and N6 passed 79 tests using the complete N6 source at `/nfs/work/researcher/Zhou005_N12Gstar_20261008/smoke/integer_N6`. Both sizes passed adaptive target generation, frozen-vector H/C2 checks, full saved pair00 source coverage, exact rank-one magnetic CG sums, actual reverse actions involving L2 and L1/L2/L3, and projection algebra.
- The final shell aggregation in 3259 selected the system `python3`, whose version lacked `tomllib`. `smoke.sh` now selects `${PYTHON:-python3}`, allowing the root-pinned Python 3.13.15. This shell-only repair does not change the Julia code tree or require repeating the successful eigensolves. The root integration job will regenerate combined acceptance from the retained N4/N6 `acceptance.toml` files and run the independent exporter/auditor.

The Julia production code remains unchanged from the successful 3259 numerical snapshot. The parent job's scheduler receipts and stdout are the primary evidence; this file is a status pointer, not a replacement acceptance receipt. N11 production and its independent all-six-pair audit are separate stages and have not been completed by this worker.
