# numa_guard.sh -- sourced by the stfig5 sbatch scripts (2026-10-25).
# numa_guard: exit status 0 when every CPU this process may run on belongs to ONE NUMA node, 3 otherwise.
# numa_report: CPU / memory placement of the calling process (run inside the srun step).
numa_guard() {
    python3 - "$(awk '/^Cpus_allowed_list/{print $2}' /proc/self/status)" <<'EOF'
import sys, glob, re
def expand(s):
    out = set()
    for part in s.strip().split(','):
        if '-' in part:
            a, b = map(int, part.split('-')); out |= set(range(a, b + 1))
        elif part:
            out.add(int(part))
    return out
cpus = expand(sys.argv[1]); nodes = []
for f in sorted(glob.glob('/sys/devices/system/node/node*/cpulist')):
    if cpus & expand(open(f).read()):
        nodes.append(int(re.search(r'node(\d+)', f).group(1)))
print('NUMA_GUARD cpus=%s ncpu=%d numa_nodes=%s' % (sys.argv[1], len(cpus), nodes), flush=True)
sys.exit(0 if len(nodes) == 1 else 3)
EOF
}
numa_report() {
    grep -E '^(Cpus_allowed_list|Mems_allowed_list)' /proc/self/status | tr '\n' ' '; echo
    python3 - <<'EOF'
import re
b = bytearray(2 * 1024**3)                       # touch 2 GiB and report where the pages landed
for i in range(0, len(b), 4096): b[i] = 1
pol, pages = set(), {}
for l in open('/proc/self/numa_maps'):
    f = l.split()
    if len(f) > 1: pol.add(f[1])
    for m in re.finditer(r'\bN(\d+)=(\d+)', l): pages[m.group(1)] = pages.get(m.group(1), 0) + int(m.group(2))
print('NUMA_REPORT policies=%s pages_per_node=%s' % (sorted(pol), pages), flush=True)
EOF
}
