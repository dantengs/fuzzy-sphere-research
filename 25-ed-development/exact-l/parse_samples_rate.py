import subprocess

for job, path in [("SCALAR", "/nfs/work/researcher/fuzzy_sphere_cpu_refactor_20260914/results/n11_v040_benchmark_test/scalar/samples.csv"),
                  ("STRESS", "/nfs/work/researcher/fuzzy_sphere_cpu_refactor_20260914/results/n11_v040_benchmark_test/stress/samples.csv")]:
    cmd = [
        r'C:\WINDOWS\System32\OpenSSH\ssh.exe',
        'cluster-example',
        f'tail -n 25 {path}'
    ]
    res = subprocess.run(cmd, stdout=subprocess.PIPE, stderr=subprocess.PIPE)
    lines = [l for l in res.stdout.decode('utf-8', errors='replace').splitlines() if l.strip()]
    print(f"\n=== {job} LAST 10 SAMPLES ===")
    history = []
    for l in lines:
        parts = l.split(',')
        if len(parts) >= 6:
            try:
                wall = float(parts[1])
                rss_gib = int(parts[3]) / (1024**3)
                cpu_total = float(parts[4])
                history.append((wall, cpu_total, rss_gib))
            except:
                pass
    for i in range(1, len(history[-10:])):
        w_prev, c_prev, r_prev = history[-10:][i-1]
        w_curr, c_curr, r_curr = history[-10:][i]
        dw = w_curr - w_prev
        dc = c_curr - c_prev
        cores = (dc / dw) if dw > 0 else 0
        print(f"Wall: {w_curr:.1f}s (+{dw:.1f}s) | Cores: {cores:5.1f}c ({cores*100:6.1f}%) | RSS: {r_curr:.2f} GiB")
