# Compiler environment only, starts in the private Slurm attempt.
source "$R/staging/use_cc_v3.sh"
(cd "$R" && sha256sum --quiet -c snapshots/numpy-link.sha256 && sha256sum --quiet -c snapshots/ssl-headers.sha256)
test -r /usr/lib64/libcrypto.so.3
ln -s /usr/lib64/libz.so.1 "$T/usr/lib64/libz.so.1"
ln -s /usr/lib64/libcrypto.so.3 "$T/usr/lib64/libcrypto.so"
ln -s "$R/snapshots/ssl-headers/openssl" "$T/usr/include/openssl"
export PYTHON="$P" PYTHON_INCLUDE="$INC" PYTHON_PLATINCLUDE="$INC"
