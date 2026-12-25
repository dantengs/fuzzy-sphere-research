# tv2_submit_commands.sh -- Table V follow-up on example-node-384-1/3 and xeon8474c-512-1 (NOT executed automatically).
R=/nfs/work/researcher/Tcc_v0.0.1_20261011/review/tableV_20261026; cd $R
La=$(sbatch --parsable --nodelist=example-node-384-1 -J tv2_La tv2_L_9755.sbatch)    # socket0
sleep 2
Lb=$(sbatch --parsable --nodelist=example-node-384-1 -J tv2_Lb tv2_L_9755.sbatch)    # socket1
Bg=$(sbatch --parsable --nodelist=example-node-384-3 tv2_B2g.sbatch)
X=$(sbatch --parsable --nodelist=xeon8474c-512-1 tv2_xeon.sbatch)
echo "La=$La Lb=$Lb Bg=$Bg X=$X"
