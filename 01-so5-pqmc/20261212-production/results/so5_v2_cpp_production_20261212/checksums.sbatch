#!/bin/bash
#SBATCH --partition=normal
#SBATCH --nodes=1
#SBATCH --ntasks=1
#SBATCH --cpus-per-task=1
#SBATCH --mem=1G
#SBATCH --time=00:05:00
set -euo pipefail
{
    sha256sum *.tar.gz libdqcp_v2_layer.so candidate/lib*.so release/lib*.so distribution/dqcp_v2/native/lib*.so
    sha256sum *.py *.sbatch precision_*.json absolute_*.json worst_*.json
    find full releasecheck current -type f ! -name comparison.json ! -name '*.lock' -print0 | sort -z | xargs -0 sha256sum
} > sources.sha256
tar czf job_logs.tar.gz base-*.log full*.log releasecheck*.log current-*.log short*.log distribution*.log absolute*.log precision*.log tensor*.log verify*.log full/*/comparison.json
wc -l sources.sha256
