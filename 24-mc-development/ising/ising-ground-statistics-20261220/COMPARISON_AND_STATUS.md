# r2 comparison and status commands

Both wrappers are uploaded under
/scratch/researcher/ising_ground_n5_20261220_r2/. Shell syntax and uploaded
hashes match. No comparison was submitted or executed.

- compare.sbatch SHA256: d537a25ef1e1a739c3af7e281bca1696e204520db455e1f3f80cd3fdb18ae0a8
- snapshot_status.sh SHA256: a6507659db91cba12286b9207f90b1869cf7254e2cad81aadc341eccd269a683
- Unchanged comparator SHA256: 4d21d76245d1323351faf2a58b919be76dfb17eadf095690dbb9a4bba0fa8839

After the coordinator locks all final MC and ED results, submit comparison:

```sh
ssh ResearchCluster 'umask 077; sbatch /scratch/researcher/ising_ground_n5_20261220_r2/compare.sbatch'
```

It uses normal/epyc9755, one CPU, 4G, 15 minutes, the existing pinned
Python runtime and single-thread BLAS controls. It compares mc/results
and ed/results into a fresh comparison directory. Both streams go to
comparison-logs/%j.out and %j.err. The comparator hash is checked before
execution. Neither input files nor comparison source are changed.

For a single read-only status observation:

```sh
ssh ResearchCluster 'bash /scratch/researcher/ising_ground_n5_20261220_r2/snapshot_status.sh'
```

The script records job 32845 using expanded squeue rows and full scontrol
job records. Each timestamped status directory contains their stdout,
stderr and exit codes plus names/sizes/counts of files in mc/results,
mc/logs and ed/results. It never opens those files. It is not a resident
monitor. Run it promptly after completion to preserve terminal records
before Slurm purges them; a purged record is retained as a failed query,
not inferred completion.

One observation was taken at 2026-12-20 13:48:09 UTC and copied locally to
status/20261220T134809.946096350Z. Both scheduler queries exited 0;
scontrol contains 288 JobId records. At that instant all 288 were RUNNING,
183 on example-node-384-0 and 105 on example-node-384-1. MC results had zero files;
MC logs had 576 files totaling zero bytes. These are snapshot observations.

- Saved scontrol.txt SHA256: f0902a66e9ac4d13af4297d07c623232dd55bf80c1b43a3e2497de34602a4f0e
- Saved squeue.txt SHA256: 91c4850ae4bc6776abd19a1fd32f94a1faf83236be668b27c51bdb6177f82c1a

No scientific output content was read. Further monitoring and lock timing
remain with the coordinator.
