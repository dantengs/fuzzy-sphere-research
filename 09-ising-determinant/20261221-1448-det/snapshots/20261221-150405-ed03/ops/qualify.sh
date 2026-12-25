# Run manually after release. The command requires all three seals and a qualified N5 report.
set -euo pipefail
umask 077
cd /nfs/work/researcher/afdet_20261221
id="$1"
[[ "$id" =~ ^[a-z0-9_]+$ && ! -e locks/allow6 ]]
read -r m cpu N role <"jobs/${id}cmp/config"
[[ "$N" = 5 && "$role" = compare && "$m" =~ ^[a-z0-9_]+$ ]]
bash src/$m/ops/verify.sh "${id}mc" "${id}ed" "${id}cmp"
P=/nfs/work/researcher/ising_af_gk_v3_20261220_ops/runtime/bin/python
"$P" -I -B -S src/$m/ops/qualify.py "$id"
chmod 400 locks/allow6
sha256sum -c --quiet locks/allow6
sha256sum locks/allow6
