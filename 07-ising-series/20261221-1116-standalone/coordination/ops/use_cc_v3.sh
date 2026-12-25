# Source in the private Slurm compilation attempt only, never during timing.
set -eu
(cd "$R/staging" && sha256sum --quiet -c gcc11.sha256)
T=$(mktemp -d "${SLURM_TMPDIR:-/tmp}/in-$SLURM_JOB_ID-XXXXXXXX")
trap 'case "$T" in "${SLURM_TMPDIR:-/tmp}/in-$SLURM_JOB_ID-"????????) find "$T" -xdev -depth -delete;; esac' EXIT
"$P" -I -B -W error -m tarfile --filter=data -e "$R/staging/gcc11.tar" "$T"
mkdir "$T/extra" "$T/bin"
cp -L "$T/usr/lib64/libmpc.so.3" "$T/extra/"
ln -s usr/lib64 "$T/lib64"
for lib in libc.so.6 libm.so.6 libmvec.so.1 ld-linux-x86-64.so.2; do
    ln -s "/lib64/$lib" "$T/usr/lib64/$lib"
done
printf '#!/bin/bash\nexec env LD_LIBRARY_PATH="%s/extra" "%s/usr/bin/g++" --sysroot="%s" "$@"\n' "$T" "$T" "$T" > "$T/bin/g++"
chmod 700 "$T/bin/g++"
export PATH="$T/bin:$T/usr/bin:$PATH"
