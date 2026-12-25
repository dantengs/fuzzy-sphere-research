"""One allocation, three disjoint physical CPU sets, all children reaped."""
import os, sys, subprocess, json, time
from pathlib import Path

script, source, output, julia = sys.argv[1:]
out = Path(output); out.mkdir(parents=True, exist_ok=True)
cpus = sorted(os.sched_getaffinity(0))
assert len(cpus) == 32, cpus
children = []
offset = 0
for name, count in [('singlet', 4), ('vector', 14), ('tensor', 14)]:
    cores = cpus[offset:offset+count]; offset += count
    env = dict(os.environ, PROBE_BLAS_THREADS=str(count), OPENBLAS_NUM_THREADS=str(count))
    log = (out / (name+'.log')).open('w')
    cmd = ['taskset', '-c', ','.join(map(str,cores)), julia, '--startup-file=no',
           '--compiled-modules=no', '--threads=1', '--gcthreads=1', script,
           str(Path(source)/name/'reduced.jls'), str(out/name), str(Path(source)/name/'report.toml')]
    p = subprocess.Popen(cmd, env=env, stdout=log, stderr=subprocess.STDOUT)
    children.append((name,p,log,cores))
statuses = {}
for name,p,log,cores in children:
    statuses[name] = dict(exitcode=p.wait(), cpus=cores)
    log.close()
(out/'children.json').write_text(json.dumps(statuses,indent=2))
sys.exit(0 if all(v['exitcode']==0 for v in statuses.values()) else 1)
