# EPYC9755 128/256-physical-core diagnostic plan

This is a new, isolated operational benchmark, not a continuation of the old
parwave or c24/c48 workers.  It targets only immutable snapshot
`fitz_f7e1013`, Julia `1.11.7`, FuzzifiED `1.3.0`, N=6/7 and sector `00m`.
Every record remains `diagnostic_only=true` and `physical_accepted=false`.

The held transaction creates fresh roots for eight solves: N6/N7 at c128 and
c256, each at `anchor_nstates=112` and `128`. It performs four comparison
edges per N (eight total), then indexes all eight comparison receipts. The eight solves have no
interdependencies; the three exclusive EPYC lanes bound active solves to three
(and requested solve memory to 96 GiB). Each solve requests 32 GiB; each
comparison and the index request 4 GiB. Every job uses one task, one node and
`--threads-per-core=1`.

Before any solve the worker checks all-node EPYC 9755 topology (two sockets,
128 physical cores/socket, two SMT threads/core, 256 physical cores) and
checks that task affinity contains exactly 128 or 256 distinct physical cores.
`c256` must span both sockets.  Actual submission runs `sbatch --test-only`
for every planned job before held jobs are created; any failure cancels the
new held job IDs and the pending name.  No `example-node-384-4` route exists.

Legacy c24/c48 results are outside this DAG. They may be included later only
as a read-only report-level comparison; this profile never writes their roots,
operations directories, manifests, or caches.
