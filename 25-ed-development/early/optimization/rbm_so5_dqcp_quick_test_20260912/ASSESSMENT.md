# SO(5) DQCP 约化基快速检验（2026-09-12）

## 结论

**有条件地能提升。** 对同一 SO(5) DQCP 对称扇区上的稠密耦合扫描，5 个精确基态快照可以替代 161 次完整 ED，并在本机 N=6 测试中同时通过物理精度与 2 倍性能门槛。对 N=5 的 126 维小块、仅 41 个查询点，离线成本不能摊销，反而更慢。因此这项技术适合共同固定耦合网格、响应面和临界性诊断，不适合每个 N 只有一个生产点的现有深谱/OPE 主线。

## 模型和测试范围

- 模型：四味、半填充 SO(5) DQCP，`N_f=4`、`N_e=2*N_orb`。
- 哈密顿量：`H(V0) = H_density + V0 H_pair`；使用 FuzzifiED 的现有符号和 Sp(2) 配对矩阵。
- 扇区：`q00_P+_W+++_Ry+`，即包含真空的固定 singlet-source 扇区。
- 参数盒：`V0 in [-0.94, -0.78]`，覆盖 N=5、6 的已调谐区域。
- 算法：残差贪心 eigenvector continuation；正交补 Gram 块提供任意新点的低成本残差。
- 独立验证：12 个不属于快照的随机耦合点；比较完整 ED 的能量、态、Hellmann–Feynman 斜率、`L^2/C2` 和直接残差。

这不是完整的多态 Pilot B，也不认证 SO(5) copy identity、简并 projector、`K^dagger K`、OPE 或连续极限 DQCP。
本轮也没有采集进程级峰值内存，因此尚未关闭完整 Pilot A 的内存门槛。

## 结果

| 测试 | N=5，小扫描 | N=6，稠密扫描 |
|---|---:|---:|
| 扇区维数 | 126 | 971 |
| 查询点 | 41 | 161 |
| RB 秩 / 精确快照数 | 5 | 5 |
| 候选网格最大认证残差 | 0（双精度下限） | `1.55e-9` |
| 最大仿射作用误差 | `3.34e-16` | `5.25e-16` |
| 12 个 holdout 最大能量误差 | `2.22e-14` | `4.62e-14` |
| 最小态保真度 | 1.000000000000 | 0.9999999999999991 |
| 最大 `dE/dV0` 误差 | `1.95e-14` | `1.40e-11` |
| 最大 `L^2` / `C2` 残差 | `2.43e-12` | `4.98e-12` |
| 完整 ED 扫描时间 | 0.0962 s | 0.9781 s |
| RB 离线 + 全部在线查询 | 0.1824 s | 0.2263 s |
| 生产扫描加速 | **0.53x** | **4.32x** |
| 加 12 个精确 holdout 后加速 | **0.47x** | **3.16x** |
| 加共享基底/算符构造后加速 | **0.82x** | **2.15x** |
| 决策 | 物理通过、性能不通过 | **GO：物理与性能均通过** |

计时是同一 Windows/Julia 进程中、显式预热数值内核后的方法比较；Julia 进程启动和禁用预编译造成的固定启动时间未计入，因为两种方法共同承担。共享 FuzzifiED 基底与算符构造时间单独计入最后一行的端到端比值。单机短时计时仍有噪声，因此加速倍数应解释为可行性证据，不是最终集群基准。

## 物理门槛

N=6 稠密扫描通过了以下门槛：

1. 完整哈密顿量与仿射分量随机向量作用误差不超过 `1e-12`。
2. 12 个 off-snapshot 点全部满足 Ritz 基态上界。
3. 候选网格最大残差 `1.55e-9 < 1e-8`。
4. 低维 Gram 残差与完整空间直接残差最大绝对差 `1.13e-9 < 1e-8`。
5. 能量误差远小于 `5e-4`；解析斜率同时通过精确态和有限差分检查。
6. `L^2/C2` 残差小于 `1e-7`，没有发现目标扇区/对称性破坏。
7. 秩 5 小于 161 个查询点的一半；生产、holdout-inclusive 和 setup-inclusive 加速均超过 2 倍。

## 项目决策

- **批准：** 将 RBM 用于 N>=6、同一扇区、几十到数百个以上 V/U 查询的基态能量和耦合导数扫描。
- **暂不批准：** 用于当前单点深谱、简并多态、`K^dagger K` 或 projected-OPE；这些需要子空间级 Pilot B。
- **不声称：** 本测试不证明真实 DQCP，也不改善 N=10/11 完整快照的内存墙。
- **仍需补测：** N=6/7 的进程级峰值内存与重复运行置信区间；当前速度结果是明确的 GO 信号，不是最终生产 SLA。
- **下一项最有物理价值的测试：** 在 N=5--10 使用共同固定 V/U 网格计算基态能量面，再评估 Casimir `chi`、current/stress 失配和 singlet drift 是否给出一致的有限尺寸 walking 信号。

## 复现

在工作区根目录运行：

```powershell
$env:JULIA_DEPOT_PATH = 'X:\research\SO5 DQCP fuzzy sphere\.julia-depot-write;X:\research\fuzzy sphere技术学习\.julia-depot'
& 'X:\research\fuzzy sphere技术学习\.runtime\julia-1.10.12\bin\julia.exe' `
  --startup-file=no --compiled-modules=no --threads=4 `
  --project='X:\research\SO5 DQCP fuzzy sphere\optimization\science_first_repo_20260910\dqcp_reproduction' `
  'X:\research\SO5 DQCP fuzzy sphere\optimization\rbm_so5_dqcp_quick_test_20260912\so5_dqcp_gs_rbm_quick_test.jl' `
  --nm=6 --queries=161 --online-repeats=200 `
  --outdir='X:\research\SO5 DQCP fuzzy sphere\optimization\rbm_so5_dqcp_quick_test_20260912\results_nm6_dense161'
```

机器可读主结果在 `results_nm5/summary.toml` 和 `results_nm6_dense161/summary.toml`；逐点能量与残差在各目录的 `scan_comparison.csv`，独立验证在 `holdout_validation.csv`。
