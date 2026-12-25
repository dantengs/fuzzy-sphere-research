#!/bin/bash
# Build an isolated compiler *input archive* only. Compilation stays on Slurm.
set -euo pipefail
umask 077
out=$PWD/staging
test ! -e "$out/gcc11.tar"
rpm -q gcc gcc-c++ libstdc++ libstdc++-devel glibc glibc-devel make libmpc > "$out/gcc11.versions"
cd /
{
  rpm -ql glibc-headers kernel-headers glibc-devel libstdc++-devel |
    sed -n 's@^/\(usr/include/.*\)@\1@p' | while read -r f; do
      if [[ -f $f || -L $f ]]; then printf '%s\n' "$f"; fi
    done
  printf '%s\n' usr/bin/{g++,make} usr/libexec/gcc/x86_64-redhat-linux/11/{cc1plus,collect2,liblto_plugin.so,lto-wrapper} \
      usr/lib64/{libc.so,libc_nonshared.a,libm.so,libmvec.so,crt*.o,libmpc.so.*,libstdc++.so.6*,libgcc_s*.so.1}
  printf '%s\n' usr/lib/gcc/x86_64-redhat-linux/11/{crt*.o,libgcc*,libstdc++.so,include}
} | LC_ALL=C sort -u > "$out/gcc11.list"
tar -cf "$out/gcc11.tar" -T "$out/gcc11.list"
cd "$out" && sha256sum gcc11.tar gcc11.versions > gcc11.sha256
