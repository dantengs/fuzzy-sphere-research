#!/usr/bin/env bash
# N11 Job-2946 -> pinned KK backend. Run on cluster-example; default is read-only.
set -euo pipefail
HERE=$(cd -- "$(dirname -- "${BASH_SOURCE[0]:-$0}")" && pwd)
BASE=/nfs/work/researcher/ZhouN11KKFollowup_20260927
SCRIPT="$BASE/n11_kk_l01_epyc.sbatch"
JOB_NAME=N11KKL01

check() {
    sha256sum --check "$HERE/SHA256SUMS.remote"
    echo 'PASS pinned launcher, KK sources, package core files and spectrum table'
    echo 'This does not validate all eigenvector payloads or certify KK physics.'
}

status() {
    date -u +%FT%TZ
    squeue --user="$(id -un)" --name="$JOB_NAME" -o '%.18i %.12T %.24N %.12M'
    for kind in scalar_l0 spin1_l1; do
        root="$BASE/$kind"
        if [[ -f "$root/summary.ckpt/payload.jls" && -f "$root/summary.ckpt/sha256.txt" ]]; then
            echo "$kind summary=present_not_yet_independently_validated"
        else
            echo "$kind summary=absent_or_incomplete"
        fi
    done
    # Count only committed directories with both expected files. This is a census,
    # not a checksum or physics audit; temporary .kk-pending-* dirs do not count.
    for spec in 'scalar_l0/pairs 6' 'spin1_l1/components 18'; do
        read -r sub expected <<< "$spec"
        count=0
        for ckpt in "$BASE/$sub"/*.ckpt; do
            if [[ -f "$ckpt/payload.jls" && -f "$ckpt/sha256.txt" ]]; then
                count=$((count + 1))
            fi
        done
        echo "$sub committed=$count expected=$expected"
    done
}

case "${1:-plan}" in
    plan)
        printf '%s\n' \
          'Profile: N=11, g=0.9753477137817606; frozen Job 2946 inputs.' \
          'Compute: six scalar L0->L1 pairs, then eighteen L1->L0/1/2 components.' \
          'Resources: normal / example-node-384-4 / exclusive / 64 CPUs / mem=0 / 24h.' \
          "Existing output: $BASE; original job: 3043." \
          "Submit command: sbatch --parsable $SCRIPT" \
          'Next: independent N11 audit -> state identity -> OPE -> multi-N fits.' \
          'N11 audit adapter is pending; N10-only validators must not be used as N11 acceptance.' \
          'No job submitted. Commands: plan | check | status | submit'
        ;;
    check) check ;;
    status) status ;;
    submit)
        [[ -d "$BASE" ]] || { echo "Missing deployment: $BASE" >&2; exit 1; }
        # Serializes submissions from this wrapper. The original launcher has no
        # lock: do not submit it separately against the same output directories.
        exec 9>"$BASE/.pipeline-submit.lock"
        flock -n 9 || { echo 'Another submission is in progress.' >&2; exit 1; }
        active=$(squeue -h --user="$(id -un)" --name="$JOB_NAME" -o '%i')
        [[ -z "$active" ]] || { echo "Existing active job(s): $active; no duplicate submitted." >&2; exit 1; }
        check
        if [[ -d "$BASE/scalar_l0/summary.ckpt" && -d "$BASE/spin1_l1/summary.ckpt" ]]; then
            echo 'Both summaries exist: proceed to N11 validation; no computation submitted.'
            exit 0
        fi
        mkdir -p "$BASE/submission_receipts"
        receipt=$(mktemp "$BASE/submission_receipts/submission-XXXXXXXX.txt")
        {
            date -u +%FT%TZ
            echo "script=$SCRIPT"
            sha256sum "$SCRIPT" "$HERE/SHA256SUMS.remote" "$HERE/pipeline.sh"
            echo 'stage=submitting'
        } > "$receipt"
        if raw_id=$(sbatch --parsable "$SCRIPT"); then
            printf 'sbatch_response=%s\n' "$raw_id" | tee -a "$receipt"
            job_id=${raw_id%%;*}
            [[ "$job_id" =~ ^[0-9]+$ ]] || {
                echo "Unexpected sbatch reply; inspect $receipt and queue before retrying." >&2
                exit 1
            }
            printf 'job_id=%s\n' "$job_id" >> "$receipt"
            echo "receipt=$receipt"
            squeue -j "$job_id" -o '%.18i %.12T %.24N %.12M'
        else
            echo 'stage=submit_failed_or_unconfirmed_check_queue_before_retry' >> "$receipt"
            exit 1
        fi
        ;;
    *) echo 'Usage: bash pipeline.sh [plan|check|status|submit]' >&2; exit 2 ;;
esac
