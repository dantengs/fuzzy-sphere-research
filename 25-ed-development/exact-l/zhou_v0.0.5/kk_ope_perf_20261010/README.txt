Completed KK/OPE performance diagnosis and controlled small-scale optimization.

Job3243 spent3775.747s (68.821% of5486.300s) in two KK operator constructions.
The source rebuilt identical candidate terms and segment operators for each
direction. Matrix action occupied5.683%; basis/spectrum load occupied13.376%.
The unassigned491.900s includes smoke/verification, terms, explicit GC and
other work; it is not labelled entirely as I/O or JIT.

Candidate code shares exact terms/SG objects across directions, constructs
direction-specific composite operators, keeps actions serial and releases
the shared SG before Gamma stages. The physical package/kernel is unchanged.

Validation completed: N6 full KK/OPE90CSV comparison,8 negative gates,
Linux compatibility, N8/N10 ABBA and thread scans on both machines, and
cross-node full-array replay (maximum scaled difference6.692e-18).
Jobs3260(EPYC) and3261(Xeon) both ended with exit0.

N10 warm matching compute plus explicit cleanup GC, seconds:
                     current8/64       shared8/64       shared tuned
EPYC (2-run medians)  92.296243          45.784204         25.206892 (8/16)
Xeon (2-run medians) 106.925152          50.909689         26.176374 (4/32)
Tuned columns are single-alternative observations, not medians or confidence
intervals. EPYC8/16 and8/32 (25.214539s) are effectively tied. Matrix action
remained64 threads. These are N10 core-path measurements, not N12 job speedups.

The old N12 task/cgroup peak158.804GiB supports a bounded same-window serial
increment on EPYC350GiB, subject to first-run monitoring. See the recommended
profile for resource/thread settings and explicit scope. No new N12 task was
submitted. Existing production code and results remain unchanged.

Detailed diagnosis: analysis/accounting_3243.json and recommendations.txt.
Measured comparisons: analysis/cluster_summary/benchmark_summary.txt/.json.
Cross-node independent replay: receipts/cross_node_replay.json.
Implementation: benchmark/candidate_extended_ope.jl with its separate verifier.
