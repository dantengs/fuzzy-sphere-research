"""Derive the solver-only acceleration gate from completed matched measurements."""
import hashlib
import json
import statistics
import sys
import tomllib
from pathlib import Path

source = Path(sys.argv[1])
out = source.parent
d = tomllib.loads(source.read_text(encoding="utf-8"))
checks = [bool(d.get("completed_at")), d.get("coordinate_order_verified") is True,
          d.get("N") == 10, d.get("theta") == -0.9437]
rows = []
for trial in (1, 2):
    a = d[f"trial{trial}_arpack"]
    b = d[f"trial{trial}_block_ritz"]
    c = d[f"trial{trial}_comparison"]
    checks.extend(c.get(k) is True for k in
                  ("matched_eigenvalues", "full_subspace_match", "both_independent_residual_gates"))
    checks.extend(x.get("status") == "solver_returned" and x.get("returned_states") == 12
                  for x in (a, b))
    checks.append(c["block_over_arpack_wall_ratio"] > 1)
    rows.append(dict(trial=trial, arpack_seconds=a["elapsed_seconds"],
                     block_seconds=b["elapsed_seconds"],
                     ratio=c["block_over_arpack_wall_ratio"],
                     energy_error=c["maximum_eigenvalue_difference"],
                     subspace_min_sv=c["full_subspace_min_singular_value"]))
gate = dict(passed=all(checks), matched_query=True, trials=rows,
            evidence=dict(path=str(source.resolve()), sha256=hashlib.sha256(source.read_bytes()).hexdigest()),
            scope="N10 original Exact-L scalar, same H and 12 states; solver-only. Does not measure target construction or full CFT workflow.")
(out / "n10_acceleration_gate.json").write_text(json.dumps(gate, indent=2), encoding="utf-8")
lines = ["# N10 完整求解器对照", "", "同一 N10 scalar Exact-L 算符（维数 119999，g=-0.9437），12 态、搜索空间上限 160；同节点、96 物理核、BLAS 1 线程。两轮交换运行顺序，并在计时外独立检查残差与子空间。", "",
         "|轮次|ARPACK 秒|block_ritz 秒|加速比|最大能量差|",
         "|---|---:|---:|---:|---:|"]
for r in rows:
    lines.append(f"|{r['trial']}|{r['arpack_seconds']:.3f}|{r['block_seconds']:.3f}|{r['ratio']:.3f}|{r['energy_error']:.3e}|")
lines += ["", f"验收：{'通过' if gate['passed'] else '未通过'}。两轮加速比中位数 {statistics.median(r['ratio'] for r in rows):.3f}。",
          "", f"算符准备 {d['preparation_seconds']:.3f} 秒不计入求解时间；算符和具体求解器类型均预热。内存 HWM 为同一进程累计值，不能据此宣称求解器节省峰值内存。",
          "", "此结果确认在既有 N10 算符上更换求解器的收益。四个 SO(5) 目标基及 Hd/Hp 的建造成本、目标矩阵求解时间、完整 CFT 谱验收均需另行统计。ARPACK 使用 Fortran ARPACK 算法的 Arpack.jl 接口，并非原 FuzzifiED 包装函数。"]
(out / "N10完整求解器对照报告.md").write_text("\n".join(lines) + "\n", encoding="utf-8")
print(json.dumps(gate, indent=2))
sys.exit(0 if gate["passed"] else 1)
