# submit_commands.sh -- submission order for the stfig5 parallel scheme v2 (NOT executed automatically).
# Run from /nfs/work/researcher/Tcc_v0.0.1_20261011/review/st_supp_20261025 after the user approves each step.
R=/nfs/work/researcher/Tcc_v0.0.1_20261011/review/st_supp_20261025; cd $R; mkdir -p logs

# step 0: binding probes, two per epyc node (socket0 / socket1), ~2 min each
sbatch --nodelist=example-node-384-1 -J stf_probe_E1a stf_probe.sbatch
sbatch --nodelist=example-node-384-1 -J stf_probe_E1b stf_probe.sbatch
sbatch --nodelist=example-node-384-3 -J stf_probe_E3a stf_probe.sbatch
sbatch --nodelist=example-node-384-3 -J stf_probe_E3b stf_probe.sbatch

# step 1 (after the probes confirm one socket per job and local pages):
sbatch --nodelist=xeon8474c-512-0 -J stf_X0  stf_N12X.sbatch
sbatch --nodelist=xeon8474c-512-1 -J stf_X1  stf_N12X.sbatch
sbatch --nodelist=example-node-384-1  -J stf_E1a stf_N12L.sbatch
sbatch --nodelist=example-node-384-1  -J stf_E1b stf_N12L.sbatch
sbatch --nodelist=example-node-384-3  -J stf_E3a stf_N12L.sbatch
sbatch --nodelist=example-node-384-3  stf_E3b.sbatch
