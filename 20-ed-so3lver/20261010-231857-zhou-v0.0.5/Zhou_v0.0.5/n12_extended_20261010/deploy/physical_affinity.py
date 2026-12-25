"""Exec using one logical CPU per allocated physical core; no SMT double counting."""
import json
import os
import sys
from pathlib import Path

count = int(sys.argv[1])
command = sys.argv[2:]
cores = {}
for cpu in sorted(os.sched_getaffinity(0)):
    p = Path(f'/sys/devices/system/cpu/cpu{cpu}/topology')
    key = (int((p/'physical_package_id').read_text()), int((p/'core_id').read_text()))
    cores.setdefault(key, cpu)
if len(cores) < count or not command:
    raise RuntimeError(f'Need {count} allocated physical cores and a command; got {len(cores)}')
chosen = list(cores.values())[:count]
os.sched_setaffinity(0, chosen)
print('PHYSICAL_AFFINITY '+json.dumps({'cores': count, 'cpus': chosen}), flush=True)
os.execvpe(command[0], command, os.environ)
