set -eu
umask 077
test "$(cat "$R/attempts/deps01/phase")" = environment_ok
"$P" -I -B -W error -c 'import os,scipy; assert len(os.sched_getaffinity(0))==1 and scipy.__version__=="1.13.1"'
D="$R/snapshots/profiler/driver.py"
printf '%s\n' profile > phase
rc=0
"$P" -I -B -W error "$D" profile boundary pilot "$R/snapshots/reference" "$A/private" >launch.out 2>launch.err || rc=$?
printf '%d\n' "$rc" > profile.exit
rr=0
"$P" -I -B -W error "$D" read profile boundary pilot "$A/private" >receipt.json 2>read.err || rr=$?
printf '%d\n' "$rr" > reader.exit
test "$rc" = 0 && test "$rr" = 0 || exit 1
test ! -s launch.out && test ! -s launch.err && test ! -s read.err
printf '%s\n' profile_ok > phase
