#!/usr/bin/env python3
"""Bounded RSS monitoring plus final child CPU totals for Linux batch stages."""
import json, os, pathlib, resource, signal, subprocess, sys, time

def main():
    cap_gib, prefix = int(sys.argv[1]), pathlib.Path(sys.argv[2])
    assert sys.argv[3] == '--' and cap_gib > 0
    prefix.parent.mkdir(parents=True, exist_ok=True)
    start = time.monotonic(); before = resource.getrusage(resource.RUSAGE_CHILDREN)
    child = subprocess.Popen(sys.argv[4:], start_new_session=True)
    def forward(sig, frame):
        if child.poll() is None: os.killpg(child.pid, sig)
    signal.signal(signal.SIGTERM, forward); signal.signal(signal.SIGINT, forward)
    peak = 0; guard = False
    with prefix.with_suffix('.tsv').open('w') as log:
        log.write('unix_time\tpid\trss_kib\thwm_kib\tcpu_seconds\n')
        while child.poll() is None:
            try:
                status = pathlib.Path(f'/proc/{child.pid}/status').read_text()
                values = {line.split(':',1)[0]:int(line.split()[1]) for line in status.splitlines() if line.startswith(('VmRSS:','VmHWM:'))}
                st=pathlib.Path(f'/proc/{child.pid}/stat').read_text().rsplit(')',1)[1].split()
                cpu=(int(st[11])+int(st[12]))/os.sysconf('SC_CLK_TCK')
            except FileNotFoundError: break
            rss=values.get('VmRSS',0); hwm=values.get('VmHWM',0); peak=max(peak,hwm)
            log.write(f'{time.time():.3f}\t{child.pid}\t{rss}\t{hwm}\t{cpu:.6f}\n');log.flush()
            if rss*1024 >= cap_gib*1024**3:
                guard=True;os.killpg(child.pid,signal.SIGTERM)
                try:child.wait(timeout=30)
                except subprocess.TimeoutExpired:os.killpg(child.pid,signal.SIGKILL)
                break
            time.sleep(5)
    rc=child.wait(); elapsed=time.monotonic()-start
    after=resource.getrusage(resource.RUSAGE_CHILDREN)
    user=after.ru_utime-before.ru_utime; system=after.ru_stime-before.ru_stime
    # Linux ru_maxrss is KiB; this is a process high-water mark, not summed node RSS.
    summary=dict(exit_code=rc,guard_triggered=guard,wall_seconds=elapsed,
                 user_cpu_seconds=user,system_cpu_seconds=system,
                 average_busy_cores=(user+system)/elapsed,
                 exclusive_physical_cores=256,
                 average_percent_of_256_physical_cores=100*(user+system)/elapsed/256,
                 maxrss_kib=max(peak,after.ru_maxrss),scope='child process tree CPU; maximum individual-process RSS')
    prefix.with_suffix('.json').write_text(json.dumps(summary,indent=2)+'\n')
    return 75 if guard else rc

if __name__=='__main__':sys.exit(main())
