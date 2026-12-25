import io
p = r"X:\research\fuzzy-sphere-physics-core-kimi\cluster\single_job_scaling_newonly.sbatch"
t = io.open(p, encoding="utf-8", newline="").read().replace("\r\n", "\n")
io.open(p, "w", encoding="utf-8", newline="").write(t)
print("LF ok")
