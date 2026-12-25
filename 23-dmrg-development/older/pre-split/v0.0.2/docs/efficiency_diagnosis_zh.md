# dqcp_dmrg 效率问题诊断与 v0.0.2 修改

> **2026-10-16 更正：** 锁定的 ITensors 0.9.30 已经没有 `enable_combine_contract`（`global_variables.jl` 中只有 threaded_blocksparse 和 contraction_sequence_optimization），所以本文所有 combine_contract 方案都不可用，bench_matrix 已删去这些 case。后续方向见 `dmrg_literature_and_v010_plan_zh.md`。

2026-10-16（北京时间）。只做了静态代码审查和已有日志分析，**没有运行任何新计算**；v0.0.1 的取消状态保持不变。

## 1 结论

N=8 慢的主因不是"χ 本来就要这么大"，而是代码和运行方式的问题，主要有三处：

1. **QN 块极度碎片化，开销被放大（最主要，待基准确认）。** 4 个 U(1)（Ne、2Lz、Q13、Q24）把每条键切成大量很小的扇区。N=8、χ=3072 的真空 MPS 文件只有 9.05 MB，也就是最多约 1.1×10⁶ 个存储数，比**单个**稠密中心张量（3072×2×3072≈1.9×10⁷）还少一个多数量级。可一次扫描要 200 s、平均约 4.5 核。N=6、χ=384 的两次扫描分配了约 62 GB 内存，GC 占墙钟 19–25%，线程从 8 加到 16 几乎不再提速。这些现象都说明时间花在逐块调度、分配和小 GEMM 上，而不是浮点计算上。另外，ITensorMPS 默认 `splitblocks=true`，会把键维数 306 的 MPO 链接拆成维数为 1 的块，进一步增加块对的数量。
2. **不该加的惩罚项占掉了大部分误差预算。** vacuum、V、T14 各自是其精确荷扇区（Ne,2Lz,Q13,Q24）里的最低态，但 v0.0.1 仍对所有目标优化 H+5L²+5C₂。N=8 真空 χ=1536 时，辅助能量误差 0.0459 中有 0.0364（79%）来自 5(⟨L²⟩+⟨C₂⟩)；χ=3072 时同样约 79%。优化器把有限的 χ 花在压低截断引起的对称性污染上，而不是降低物理能量。物理能量误差本身就给出污染权重的变分上界 p ≤ δE/Δgap，所以对这三个目标不需要惩罚。
3. **扫描调度浪费。** 平台阈值 1e-10 一次都没有触发，每个 χ 阶段都跑满预算（20 轮）。N=8 四个阶段共 172.5 分钟，其中 62.8 分钟（36%）花在单轮辅助能量下降不到 2×10⁻⁵ 的扫描上。并且每换一次 χ 都从 noise=1e-6 重新开始：带噪声扫描每轮慢 1.24–1.46 倍，还会把已经收敛的态扰乱。

## 2 证据（均来自 v0.0.1 已保存文件）

| 现象 | 数值 | 来源 |
| --- | --- | --- |
| N8 χ3072 MPS 大小 | 9,054,328 B（≤1.13×10⁶ 个 Float64） | results/N8_converge/vacuum.mps.jls |
| N8 χ4096 检查点 | 12,419,832 B | sweep_checkpoints/vacuum_chi4096.jls |
| 每轮扫描 | χ1536 约 100–125 s；χ3072 约 200 s；χ4096 约 248 s | monitor*/stdout.log |
| N8 χ2048–3072 进程 | 墙钟 5678 s，CPU 25624 s（4.5 核），峰值工作集 4.19 GiB | monitor_2048_3072/memory.json |
| 分配与 GC（N6 χ384） | 两轮共 62–64 GB 分配，GC 4.2–4.8 s / 18.8–24.7 s | results/thread_bench/summary.toml |
| 线程扩展 | 8→16 线程只快 0.6%，CPU 却多花 1.93 倍 | 同上 |
| 惩罚项占比 | χ1536：aux−phys=0.0364，phys 误差 0.0094；χ3072：0.0062 对 0.0016 | stdout.log 与 results.toml |
| 低收益扫描 | 62.8 / 172.5 min（36%） | stdout.log 逐轮能量 |
| 噪声扫描代价 | 每轮是无噪声扫描的 1.24–1.46 倍，每个阶段 3 轮 | stdout.log |

第 1 条是由存储量、时间、分配和线程扩展**推断**出来的。确切的块数和每块平均维数要用 `scripts/bench_backend.jl` 读检查点后才能确认（它会输出每条键的扇区数和平均扇区维数）。

## 3 代码问题与 v0.0.2 处理

| # | 位置（v0.0.1） | 问题 | v0.0.2 |
| --- | --- | --- | --- |
| 1 | solver.jl 构造 MPO / ITensors 全局设置 | 4 个 U(1) 下块碎片化，逐块收缩开销占主导；从未尝试 `combine_contract`，也没试过 `splitblocks=false` | 新增 `combine_contract`、`mpo_splitblocks`、`threaded_blocksparse` 开关（默认仍是 v0.0.1 行为，等基准确认后再在配置里打开） |
| 2 | solver.jl `aux` 对所有目标相同 | vacuum/V/T14 不需要 L²、C₂ 惩罚 | `[penalty_by_target.<name>]` 可按目标设 λ；λ=0 时直接用 H；结果里记录每个目标实际用的 λ |
| 3 | `noises=[1e-6,1e-7,1e-8,0…]` 每个 χ 阶段重来 | 带噪声扫描贵 1.24–1.46 倍，还会扰乱已收敛的态 | `noise_stages`（默认 1：只在第一个 χ 阶段加噪声）、`noise_schedule` |
| 4 | 平台阈值 1e-10、至少 6 轮，对中间 χ 也适用 | 中间 χ 不需要收敛到底 | 中间阶段改用 `stage_advance_tolerance`、`stage_minimum_sweeps`、`stage_required_flat`；最终 χ 仍用原来的严格规则 |
| 5 | 局部求解参数写死 | 不能调 | `eigsolve_tol`、`eigsolve_krylovdim`、`eigsolve_maxiter` 可配置 |
| 6 | 只有阶段总时间 | 看不到每轮耗时和停止原因 | 每个阶段记录 `sweep_seconds`、`stop_reason`、`final_stage`、`aux_mpo_maxlinkdim` |

模型构造（operator_bridge.jl）、初态、growth、PH 宇称以及所有验收脚本都没有改动。

## 4 还没改、但可能需要更大改动的方向

- **按轨道或轨道对合并站点。** 例如把 (1,3)(2,4) 合成 d=4 的站点，链长从 4N 变成 2N，去掉轨道内部的那些碎片化键。需要改 sites、算符映射和 PH 门，改动较大。
- **换张量后端。** TensorKit/MPSKit 或 TeNPy 会先按耦合扇区把块合并成矩阵，对很多扇区的情况开销更小。也可以考虑利用 SU(2)×SU(2)⊂SO(5) 的非 Abelian 对称性，让有效 χ 下降几倍。
- **压缩 MPO。** 键维数 306 是 OpSum 精确构造的结果，可以试一个很小的 MPO 截断，并核对能量。
- **身份门换成变分界。** 去掉惩罚后，⟨L²⟩、⟨C₂⟩ 的污染可能略大于 1e-4 的矩界，但能量误差直接给出 p ≤ δE/Δgap。这需要和物理审查一起修改 check_dimensions.py。

## 5 怎么验证（需要授权后在本机运行）

先跑 N6 χ384 的快速矩阵（每个 case 1 分钟左右，共约 10–15 分钟）：

```powershell
cd "C:\projects\fuzzy sphere计算优化\dqcp_dmrg\v0.0.2"
./scripts/bench_matrix.ps1 -Checkpoint ..\v0.0.1\results\N6_g090\vacuum.mps.jls -N 6 -Chi 384 -OutDir .\bench\N6_chi384
```

再在真实目标上各跑一轮（基线约 4 分钟一个 case）：

```powershell
./scripts/bench_matrix.ps1 -Checkpoint ..\v0.0.1\results\N8_converge\vacuum.mps.jls -N 8 -Chi 3072 -OutDir .\bench\N8_chi3072 -Sweeps 1 -Warm 0 -Cases A_baseline_v001,B_combine,C_nosplit,D_combine_nosplit,F_combine_bareH
```

| case | 内容 |
| --- | --- |
| A | v0.0.1 原设置（8 线程、BLAS 1、splitblocks、λ=5） |
| B / C / D | combine_contract；splitblocks=false；两者都用 |
| E | combine_contract + 1 个 Julia 线程 + 8 个 BLAS 线程 |
| F / G | 不加惩罚的裸 H（同一起点、同一 χ），比较物理能量 |

判断规则：同一 case 的辅助能量应在约 1e-10 内一致。B/C/D 中最快的那组，如果 Heff 单次时间和每轮时间都明显快于 A（比如快 1.5 倍以上），就在配置里打开对应开关。F/G 和 A/B 比较同样轮数后的 `physical_H_energy`，F/G 更低就说明去掉惩罚是对的。如果所有后端开关都只差几成，说明瓶颈在结构上，应转向第 4 节的站点合并或换后端。

`bench_backend.jl` 只读检查点，校验 SHA 后不写入 results/，也不碰 STOP / CANCEL 标记。
