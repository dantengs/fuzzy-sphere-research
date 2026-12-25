# O(5) 状态生命周期与标签缓冲真实物理结果（2026-09-12）

## 结论

本轮直接运行了 ResearchCluster 上的冷启动完整 `stage=point` 物理计算，没有先扩展
一般依赖或鲁棒性检查。

1. state-view candidate 与 immediate-pre-state-lifecycle baseline 的低能谱、主要
   CFT 量、生成元拟合、投影与 OPE 结果在 N=6/N=7 上数值等价。
2. 严格的“全部缓存态简并子空间”门禁没有通过。两个代表性扇区中，相同
   baseline 源码的独立重复计算也出现了同类失败，足以说明这些失败并非
   state-view 实现特有；它们与未完整解析的简并子空间相容，但固定 `nstates`/
   求解窗口只是候选原因，仍需 oversolve 和公共闭合前缀比较确认。因此保持
   `cutoff_verified=false`、`physical_accepted=false`。
3. 两轮反序实测的进程 HWM 与 cgroup peak 不一致。state-view candidate 不能宣称
   已稳定降低峰值内存。
4. Task 2 已实现标签阶段单一连续工作向量复用。N=6 物理全字段等价，单次墙钟
   缩短 2.75%，但进程 VmHWM 与 cgroup peak 仍给出相反方向，因此只记为
   `numerically_validated`，不记峰值内存收益。

## 固定物理配置

```text
u1=0.197, h1=-0.0985
stage=point, full cold pipeline
nstates=24, target_nstates=48, anchor_nstates=64
scale=current, scalar_delta_max=4.2
eig_tol=1e-8, ncv=0 (current auto policy)
num_th=48, grouped-reuse, group_size=8
Julia 1.11.7, one socket / 48 physical cores, BLAS/Julia threads=1
```

Task 1 baseline：
`fitz_vecopt_hotprofilev3-f876aa12e43a44af`，generator SHA-256
`c6e99203d231bb3699f16e458cecc71bf39be63eef7c88d17e4d9b9cbcc5ba3b`。

Task 1 state-view candidate：generator SHA-256
`dedb865aebb8f42cd90948308ca93fa2ad0ac2bc8bccd4b08ffcd8a4143c6f00`，
hot-start SHA-256
`9a30c8112cb08f13def71c1b7c6ba4f85c5dd1ec2b6a4932b2d33c98e5c544dc`。

Task 2 label-buffer candidate：generator SHA-256
`476411cf3a51692b8dbe8fc0ffba15e987127ea19593905d0d7298e96aa68d9e`。

两代 candidate 已冻结为只读远程快照：

```text
/scratch/researcher/fuzzy_sphere_o5_paper_scale_20260829/versions/fitz_stateview-dedb865aebb8
/scratch/researcher/fuzzy_sphere_o5_paper_scale_20260829/versions/fitz_labelbuf-476411cf3a51
```

## Task 1：两轮 N=6/N=7 反序真实计算

第一轮成功 jobs：1388、1393、1394、1395；第二轮反序成功 jobs：
1402、1404、1403、1405。每个 job 都独立冷启动、独立 cgroup、7 次本征求解，
无 warm cache，且 OOM 计数为零。

### 内存与时间

表中变化均为 `(candidate / baseline - 1)`；负数表示 candidate 较低。

| 波次 | N | baseline/candidate MaxRSS KiB | baseline/candidate sampled VmHWM KiB | baseline/candidate cgroup peak bytes | MaxRSS 变化 | VmHWM 变化 | cgroup 变化 | 时间变化 |
|---|---:|---:|---:|---:|---:|---:|---:|---:|
| d | 6 | 1,223,352 / 1,120,504 | 1,246,416 / 1,133,352 | 1,298,575,360 / 1,325,576,192 | -8.41% | -9.07% | +2.08% | +0.47% |
| d | 7 | 1,690,268 / 1,802,536 | 1,733,416 / 1,816,840 | 2,140,766,208 / 1,963,606,016 | +6.64% | +4.81% | -8.28% | +1.35% |
| e | 6 | 1,152,864 / 1,147,816 | 1,152,864 / 1,168,364 | 1,461,100,544 / 1,242,202,112 | -0.44% | +1.34% | -14.98% | -1.22% |
| e | 7 | 1,768,060 / 1,740,844 | 1,801,204 / 1,744,332 | 2,023,510,016 / 1,907,458,048 | -1.54% | -3.16% | -5.74% | -0.29% |

两轮均值的 N=6 sampled VmHWM 下降 4.07%，N=7 却上升 0.75%；N=7
MaxRSS 上升 2.46%。因此 Task 1 的“同工作量 HWM 下降”条件不成立。

### 物理结果

N=6 两版共同给出：

```text
vacuum leakage: 1.325e-1 -> 1.273e-4
F_phi:           0.876600 -> 0.994183
lambda_S:        0.27539420
```

N=7 两版共同给出：

```text
vacuum leakage: 1.432e-1 -> 2.476e-4
F_phi:           0.863296 -> 0.994185
lambda_S:        0.28598036
```

第一轮 CSV 的非运行时字段最大缩放差为约 `3.2e-13`（N=6）和 `2.4e-12`
（N=7）。第二轮 N=6 最大缩放差约 `5.2e-13`。第二轮 N=7 除
`closure_margin_t2` 外仍在约 `4.8e-12` 内；`closure_margin_t2` 相差
`6.686e-4`，同时 `degenerate_clusters_resolved` 为 66/67；这与求解窗口内
简并解析的运行间非唯一性相容，而低能 OPE 没有随之变化。

所有 56 次扇区求解的最大 H 残差均低于 `5.14e-9`。

## 缓存子空间比较

新增 `compare_fitzpatrick_state_lifecycle_subspaces.jl`，分别通过 baseline 和
candidate 自己的源码身份加载缓存，再比较联合能量簇、L2/C2 标签、Gram 和主角。
比较器不会绕过 eigencache 的源码身份校验。

N=6/N=7 的 14 个精确请求缓存中，00p 两个扇区完整通过：

| N/扇区 | 最大能谱差 | 最大 `sin(principal angle)` |
|---|---:|---:|
| 6/00p | 1.665e-16 | 2.980e-8 |
| 7/00p | 3.331e-16 | 3.332e-8 |

其他扇区在至少一个简并标签块出现子空间或维数不一致；已完成比较的能谱差仍
不超过 `3.331e-16`。关键归因对照：

- N=6 10p，baseline 与 candidate 在 cluster 13 的最大主角正弦为 0.2953；
  baseline 的两次独立计算在同一 cluster 13 也为 0.1888。
- N=7 20p 的跨实现比较出现联合能量簇维数差；baseline 两次独立计算也在
  cluster 17 给出主角正弦 0.09884。

因此现有证据只能说明：失败并非 state-view 特有，且当前精确 `nstates` 输出没有
证明截断边界闭合。是否由窗口截断导致全部失败仍待 oversolve；这些失败不能用于
指控 state-view 改变了 Hamiltonian 或已报告的低能观测量，也不能被改写成严格
门禁通过。

远程证据根：

```text
/scratch/researcher/fuzzy_sphere_o5_paper_scale_20260829/results/fitzpatrick_state_lifecycle_20260912
```

主要子空间报告位于 `subspace_d3/`；同源码重复归因位于
`subspace_repeat/`。

## Task 2：连续标签工作向量

实现位于 `o5_fitzpatrick_generator.jl`：在 H、L2、C2 三个标签循环前只分配
一个连续 `state_buffer`，每列用 `copyto!` 填充；算符调用、内积和残差公式顺序
不变。长期状态仍是精确大小 owner matrix 的列 view。

真实 jobs：1451（N=6 state-view baseline）、1452（N=6 label-buffer candidate）、
1453（N=4 baseline）、1454（N=4 candidate），均成功结束。

| N | baseline / candidate compute | baseline / candidate max H residual | 物理比较 |
|---:|---:|---:|---|
| 4 | 13.268 / 13.203 s | 9.715e-13 / 4.996e-12 | 小 N 的不完整简并/大 C2 残差导致投影量有运行间波动；`physical_accepted=false`，不作为最终判据 |
| 6 | 42.786 / 41.611 s | 2.451e-9 / 4.514e-9 | 排除运行时诊断后，无字段超过 `1e-8`；最大缩放差约 `1.3e-12` |

N=6 candidate 相对 baseline：compute `-2.75%`，MaxRSS `+6.35%`，sampled
VmHWM `+6.14%`，cgroup peak `-5.01%`。这支持保留其减少分配流量的实现，但不支持
峰值内存下降声明。

对应原始内存数值为：MaxRSS `1,149,688 / 1,222,672 KiB`，sampled VmHWM
`1,168,260 / 1,239,952 KiB`，cgroup peak
`1,429,553,152 / 1,357,996,032 bytes`（baseline / candidate）。

## 下一步

进入 Task 3，直接做按扇区的 ARPACK `ncv` 扫描。第一候选采用：

```text
24-state sectors: ncv=40
48-state sectors: ncv=64
64-state sector:  ncv=80
```

与当前自动值 48/96/128 做 N=6/N=7 冷启动真实物理、收敛、子空间和 HWM 对照。
为区分实现回归与求解间非唯一简并块，扫描结果必须同时报告公共低能闭合前缀和
截断边界状态；在 oversolve 证明边界闭合前继续保持
`cutoff_verified=false`、`physical_accepted=false`。
