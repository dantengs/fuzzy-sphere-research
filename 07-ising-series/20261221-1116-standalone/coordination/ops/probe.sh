printf '%s\n' probe > phase
hostname
printf 'PATH=%s\n' "$PATH"
cat /etc/os-release | head -n 3
for cmd in g++ g++-11 c++ clang++ gcc cc as ld cmake make module rpm apptainer; do command -v "$cmd" || :; done
ls -ld /opt/* /usr/bin/*g++* /usr/bin/*gcc* /usr/lib/gcc/*/*/libstdc++* /usr/include/c++* /usr/include/stdlib.h /usr/lib64/{libmpc,libstdc++,libmpfr,libgmp}* /nfs/cluster/* /nfs/share/* 2>/dev/null | head -n 40 || :
if command -v rpm >/dev/null; then
  rpm -q glibc glibc-devel libstdc++ libstdc++-devel gcc gcc-c++ binutils make libmpc mpfr || :
fi
printf '%s\n' probe_ok > phase
