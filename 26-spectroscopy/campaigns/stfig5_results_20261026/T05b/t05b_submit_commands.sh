# t05b_submit_commands.sh -- submission order for T05b (NOT executed automatically).
# Run from /nfs/work/researcher/Tcc_v0.0.1_20261011/review/t05b_20261026 after the user approves.
R=/nfs/work/researcher/Tcc_v0.0.1_20261011/review/t05b_20261026; cd $R; mkdir -p logs
V4B=$(sbatch --parsable --nodelist=example-node-384-3 t05b_V4B.sbatch)
V4L=$(sbatch --parsable --nodelist=example-node-384-1 t05b_V4L.sbatch)     # socket0 of epyc-1
sleep 2
V3=$(sbatch --parsable --nodelist=example-node-384-1 t05b_V3.sbatch)       # socket1 of epyc-1
V2=$(sbatch --parsable --nodelist=xeon8474c-512-1 t05b_V2.sbatch)
V1=$(sbatch --parsable --nodelist=xeon8474c-512-1 --dependency=afterany:$V3:$V4B:$V4L t05b_V1.sbatch)
echo "V4B=$V4B V4L=$V4L V3=$V3 V2=$V2 V1=$V1"
