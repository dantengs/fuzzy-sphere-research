#!/bin/bash
set -u
umask 077
root=$1
cd -- "$root" || exit
for n in 8 9 10 11; do
    log="$root/logs/TccRestoreLogin-N$n.out"
    if test -s "$root/restore/N$n/config.verified" || nice -n 10 ionice -c2 -n7 bash "$root/jobs/restore_saved_login.sh" "$root" "$n" > "$log" 2>&1; then
        if ! test -s "$root/restore/N$n/config.verified"; then printf 'RESTORE_MISSING_VERIFICATION N%s\n' "$n"; continue; fi
        case "$n" in
            8) cpus=16; mem=32G; wall=04:00:00;;
            9) cpus=24; mem=64G; wall=08:00:00;;
            10) cpus=40; mem=144G; wall=1-00:00:00;;
            11) cpus=48; mem=232G; wall=2-00:00:00;;
        esac
        dest="$root/submission/cert_N${n}_restored.id"
        if ! test -e "$dest"; then
            (set -o noclobber; sbatch --parsable --partition=normal --nodes=1 --ntasks=1 --cpus-per-task="$cpus" --hint=nomultithread --mem="$mem" --time="$wall" --job-name=TccCertN$n --output="$root/logs/%x-%j.out" "$root/jobs/certify_restored.sbatch" "$root" "$n" archived > "$dest")
            rc=$?
            if ((rc != 0)); then printf 'CERT_SUBMISSION_FAILED N%s status=%s\n' "$n" "$rc"; continue; fi
        fi
        printf 'CERT_SUBMITTED N%s ' "$n"; cat "$dest"
    else
        rc=$?
        printf 'RESTORE_FAILED N%s status=%s %s\n' "$n" "$rc" "$log"
    fi
done
printf 'RESTORE_BATCH_FINISHED\n'
