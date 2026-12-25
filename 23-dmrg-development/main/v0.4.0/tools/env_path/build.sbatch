#!/bin/bash
#SBATCH --partition=normal
#SBATCH --nodelist=example-node-384-3
#SBATCH --nodes=1
#SBATCH --ntasks=1
#SBATCH --cpus-per-task=1
#SBATCH --mem=2G
#SBATCH --hint=nomultithread
#SBATCH --output=logs/build-%j.out
set -euo pipefail
umask 077
ulimit -c 0
cd "$SLURM_SUBMIT_DIR"
scontrol show job -o "$SLURM_JOB_ID" >"logs/$SLURM_JOB_ID.start"
test "$SLURM_JOB_NODELIST" = example-node-384-3
test "$SLURM_CPUS_PER_TASK" = 1
mkdir tmp
export TMPDIR="$PWD/tmp" OMP_NUM_THREADS=1
sha256sum -c --quiet staged.sha256
lscpu |grep -E '^(Architecture|Model name|Flags):' > logs/cpu
g++ --version
source=/usr/lib64/libpython3.9.so.1.0
sha256sum "$source" > logs/libpython.sha256
test ! -e walk.so
set -x
g++ -std=c++17 -march=x86-64 -O3 -Wall -Wextra -fPIC -shared -Wl,-z,defs \
    -I/usr/include/python3.9 v0.4.0/tools/env_path/walk.cpp "$source" -o walk.so
set +x
ldd walk.so |tee logs/links
! grep -q 'not found' logs/links
sha256sum v0.4.0/tools/env_path/walk.cpp walk.so > build.sha256
cat staged.sha256 build.sha256 > inputs.sha256
sha256sum -c --quiet inputs.sha256
cat build.sha256
echo "FINISHED $SLURM_JOB_ID"
