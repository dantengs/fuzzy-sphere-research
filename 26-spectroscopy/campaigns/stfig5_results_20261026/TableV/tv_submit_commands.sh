# tv_submit_commands.sh -- Table V parallel scheme A (NOT executed automatically).
# Run from /nfs/work/researcher/Tcc_v0.0.1_20261011/review/tableV_20261026 after the user approves.
R=/nfs/work/researcher/Tcc_v0.0.1_20261011/review/tableV_20261026; cd $R; mkdir -p logs
B2a=$(sbatch --parsable --nodelist=example-node-384-3 -J tv_B2a tv_B2_epyc.sbatch)                      # trial g=1 first
B2c=$(sbatch --parsable --nodelist=xeon8474c-512-1 tv_B2_xeon.sbatch)
B2b=$(sbatch --parsable --nodelist=example-node-384-1 --dependency=afterany:5647 -J tv_B2b tv_B2_epyc.sbatch)   # after T05b V4L
S0=$(sbatch --parsable --nodelist=epyc7j13-256-0 tv_S0.sbatch)
L1=$(sbatch --parsable --nodelist=epyc7j13-256-1 -J tv_L1 tv_L_7j13.sbatch)
L2=$(sbatch --parsable --nodelist=epyc7j13-256-2 -J tv_L2 tv_L_7j13.sbatch)
scontrol update JobId=5650 ReqNodeList=epyc7j13-256-0                                               # T05b V1 off xeon-1
echo "B2a=$B2a B2b=$B2b B2c=$B2c S0=$S0 L1=$L1 L2=$L2"
