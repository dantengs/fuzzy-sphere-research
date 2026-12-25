#!/usr/bin/env bash
#SBATCH --job-name=dqcp_prod_spec
#SBATCH --partition=normal
#SBATCH --nodelist=xeon8474c-512-0
#SBATCH --exclude=example-node-384-4
#SBATCH --nodes=1
#SBATCH --ntasks=1
#SBATCH --cpus-per-task=96
#SBATCH --threads-per-core=1
#SBATCH --exclusive
#SBATCH --mem=400G
#SBATCH --time=12:00:00
#SBATCH --no-requeue
#SBATCH --chdir=/nfs/work/researcher/fuzzy_sphere_so5_dqcp_20260830/project
#SBATCH --output=/nfs/work/researcher/fuzzy_sphere_so5_dqcp_20260830/logs/clusterseu_prod_spec_%j.out
#SBATCH --error=/nfs/work/researcher/fuzzy_sphere_so5_dqcp_20260830/logs/clusterseu_prod_spec_%j.err

# Export SECTOR=14..20 and a brand-new RUN_ROOT. For 15..20 also export
# PREV_RUN_ROOT and submit with --dependency=afterok:<previous_job_id>.
set -euo pipefail
helper=/nfs/work/researcher/fuzzy_sphere_so5_dqcp_20260830/project/dqcp_analysis/clusterseu_20260904_common.sh
expected_helper_sha=1324b1e3eaf8ebb527a57b6a266b777734de989db048619b16b4236eaa577efd
[[ -f "$helper" && ! -L "$helper" && "$(sha256sum "$helper" | awk '{print $1}')" == "$expected_helper_sha" ]] || { echo "Untrusted common helper" >&2; exit 2; }
source "$helper"
production_main spectrum
