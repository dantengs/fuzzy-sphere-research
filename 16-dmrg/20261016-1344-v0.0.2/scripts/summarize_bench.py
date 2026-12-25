"""Summarize bench_matrix TOML reports into one table (stdout + summary.md)."""
import sys, pathlib, tomllib
d = pathlib.Path(sys.argv[1]); rows = []
for p in sorted(d.glob("*.toml")):
    r = tomllib.loads(p.read_text(encoding="utf-8")); s = r.get("sweeps", {}); h = r.get("heff", {})
    rows.append((p.stem, r["backend"]["julia_threads"], r["backend"]["blas_threads"], r["backend"]["combine_contract"],
                 r["backend"]["mpo_splitblocks"], r["lambda_L"], h.get("seconds_per_application", float("nan")),
                 h.get("gc_fraction", float("nan")), s.get("seconds_per_sweep", float("nan")), s.get("average_cores", float("nan")),
                 s.get("allocated_bytes", 0) / 2**30, s.get("aux_energy", float("nan")), s.get("physical_H_energy", float("nan"))))
if rows:
    b = r["mps_blocks"]["center_bond"]
    head = f"center bond {b['bond']}: dim {b['dim']}, QN sectors {b['sectors']}, mean sector {b['mean_sector']:.2f}, MPS stored numbers {r['mps_blocks']['total_stored_numbers']}\n"
    lines = [head, "| case | thr | blas | combine | split | lambda | Heff s | Heff GC | s/sweep | cores | alloc GiB | aux E | phys E |", "|" + "---|" * 13]
    for x in rows:
        lines.append("| " + " | ".join([x[0], str(x[1]), str(x[2]), str(x[3]), str(x[4]), f"{x[5]:g}", f"{x[6]:.4g}", f"{x[7]:.2f}",
                                         f"{x[8]:.4g}", f"{x[9]:.2f}", f"{x[10]:.1f}", f"{x[11]:.12f}", f"{x[12]:.12f}"]) + " |")
    text = "\n".join(lines); print(text); (d / "summary.md").write_text(text + "\n", encoding="utf-8")
