# Coupling tuning 与已算数据（N = 5–12）

English: [../en/DATA.md](../en/DATA.md)。方法：[METHODS.md](METHODS.md)。本文与英文版逐节对应，学术名词保留英文原词。
§2 的各 N 表格汇总自 [`docs/data/DATA_INVENTORY.md`](../data/DATA_INVENTORY.md)，它由 `tools/data_inventory.jl` 在 2026-11-02
从生产 run 自己写下的记录（run 配置、manifest、coverage、KK 与 parity 表、Stage B / full-Q / raw target 的 manifest）生成，
没有任何一项是手抄的。生成器的输入（全部生产目录及台账中的作业号）是 `configs/production/inventory_index.toml`。
`configs/production/N05.toml … N12.toml` 以 v0.3.0 的 plan 格式重写了每个 N 的计算。

---

## 1. Coupling tuning

### 1.1 判据
模型只有一个自由 coupling g（H = H_den − g H_pair）。每个 N 上要求 finite-size spectrum 重现相变点必然存在的两个守恒算符的
conformal 比值：SO(5) current J（Δ_J = 2，spin 1，(0,1) L1 中 C₂ = 3 的最低态）与 stress tensor T（Δ_T = 3，spin 2，(0,0) L2
中 C₂ = 0 的最低态）。能量从 ground state E₀（(0,0) L0，C₂ = 0，X = +1）量起，并以 Δ_J = 2 定标，

  F(g) = 2(E_T − E₀)/(E_J − E₀) − 3 = Δ_T − 3，

g* 为根 F(g*) = 0。判据只用到模型自身的 spectrum（条件的形式沿用 arXiv:2306.16435 的方法）。它是有限 N 的匹配，不声称
g* 是 critical point。

### 1.2 算法（`src/tuning.jl`，METHODS §4）
在每个试探 g 上求解并检验三个锚点态；依次加入 start ± 0.005、± 0.015、± 0.035、± 0.075 以及 [0.90, 1.12] 两端，直到 F 变号；
带保护的割线法（退化时二分）收窄括号；当 |F| ≤ ftol = 1e-5 **且** 括号窄于 xtol = 1e-4 时停止（必要时在最优点两侧 ±0.49 xtol
各补一点）。选中的点必须与相邻点的锚点重叠 ≥ 0.95（连续性），且换种子的独立求解再次给出 |F| ≤ ftol、能量一致到 1e-7。
起点只决定从哪一侧逼近括号；搜索范围内的任何起点都给出落在最终括号内的根。

### 1.3 数值

| N | g* | F(g*) | 括号 | 点数 | 起点 | 记录（代码） |
|---|---|---|---|---|---|---|
| 5 | 0.8642902899515241 | −3.5e-7 | 宽 4.9e-5 | 11 | 0.9 | `results/cov_v0114/N5/tune`（Tcc v0.1.14） |
| 6 | 0.8614354464649371 | −1.4e-6 | 宽 4.9e-5 | 11 | 0.9 | `cov_v0114/N6/tune`（v0.1.14） |
| 7 | 0.8715829719358338 | −1.6e-7 | 宽 4.9e-5 | 9 | 0.9 | `cov_v0114/N7/tune`（v0.1.14） |
| 8 | 0.8903705662882018 | −7.3e-6 | 宽 4.9e-5 | 6 | 0.9 | `cov_v0114/N8/tune`（v0.1.14） |
| 9 | 0.9149510000000001 | +6.8e-6 | [0.914951, 0.915] | 6 | 0.9 | `cov_v0114/N9/tune`（`selected_g.toml`：v0.1.14） |
| 10 | 0.9437 | −2.3e-6 | [0.943651, 0.9437] | — | 0.9437 | 作业 3068（Zhou v0.0.4）与 Tcc v0.1.12/13 `hiscalar_3334/N10/tune`；根 0.943691 |
| 11 | 0.9753477137817606 | +2.4e-6 | 未记录 | — | 未记录 | Zhou v0.0.3 扫描，`approved_gstar.toml` |
| 12 | 1.0092383457693275 | −4.0e-6 | [1.0091893, 1.0092383] | — | 约 0.94，向上 | Zhou v0.0.5 `N12_scan/selected_g.json`；连续性重叠 ≥ 0.99999999988 |

表中 F 是每个生产 run 用最终窗口重算的值（`physics_report.toml`），与 tuning 记录一致。生产 run 把 g 作为数值写入 `run.g`，
不再重跑 tune stage。

**尚未查实的**（2026-11-02 的核查结果，`pure_blind_plan_20261102/provenance/RESULT_PROVENANCE.md §8`）：N10 起点 0.9437 的最早来源；
N11 tuning 记录中 `paper_stress`、`experimental = true`、`global_ground_verified = false` 三个标记的含义（当时 ground state 只取
(0,0,0) block）；N11/N12 tuning 的作业号没有逐个追到日志。无论每个 g 是怎样找到的，各 N 的 |F(g*)| ≤ 7.3e-6 都可以由生产
spectrum 直接复算。

---

## 2. 算了什么

### 2.1 Integer sector：spectrum、KK target window、KK projection、pipeline OPE

| N | sector (s_A,s_B) | block L | 每个 X sector 的 nev（覆盖） | 态数 / 窗口顶端最小 Δ¹ | segment basis | primary candidate（t = 0.25） |
|---|---|---|---|---|---|---|
| 5 | 全部六个 | 0–4 | 30（s0_s1_L3 = 48） | (0,0) 256/6.85、(0,1) 150/6.05、(1,1) 260/6.69；(0,2)、(1,2)、(2,2) 完整 | run 内直接构建 | 171 |
| 6 | 全部六个 | 0–4 | 40（s0_s1_L3 = 64） | (0,0) 400/6.76、(0,1) 224/6.19、(1,1) 400/6.51、(2,2) 完整 | 直接构建 | 274 |
| 7 | 全部六个 | 0–4 | 60 | (0,1) 300/6.42、(1,1) 600/6.91，其余 ≥ 7.12 | 直接构建 | 434 |
| 8 | 全部六个 | 0–4 | 80 | (0,1) 400/6.75、(1,1) 800/7.19，其余 ≥ 7.42 | 直接构建 | 551 |
| 9 | 全部六个 | 0–4 | 120 | (0,1) 600/7.15，其余 ≥ 7.63 | 直接构建 | 774 |
| 10 | 全部六个 | 0–4 | 60 | (0,1) 300/6.58、(1,1) 600/7.05，其余 ≥ 7.27 | PH 半量构建 | 470 |
| 11 | 全部六个 | 0–4 | 48 | (0,1) 240/6.42、(1,1) 480/6.81，其余 ≥ 7.06 | 冻结 Zhou v0.0.3（= 新建，METHODS §14） | 438 |
| 12 | (0,0)、(0,1)、(0,2) | 0–3 | 24（各 L：s0_s1 = 44，s0_s2 = 32） | (0,0) 192/6.27、(0,1) 176/6.38、(0,2) 128/7.69 | 冻结 Zhou v0.0.5（= 新建） | 109 |

¹ 来自 `coverage.toml`：该 sector 的总态数，以及它的各窗口中顶端 Δ 的最小值（"完整" = 窗口就是整个 sector）。coverage 目标
Δ_cut = 6.0（k_max 400）：每个窗口都到 Δ ≥ 6.0 或已完整。

各 N 共同：对角 block 用 exchange X，两个 X sector 都算，tol 1e-10；每个 sector 的 KK target window 为 L = 0…L_max + 1（N5–11 到 L5，
N12 到 L4），完整覆盖到 Δ ≤ 6.2 的 source（guard 1e-5）；KK threshold 0.05/0.1/0.25/0.5，报告 0.25；pipeline OPE 含 (½,½) sector
（`ope.half = true`）。各 sector 按状态分的 KK channel 数见清单。

### 2.2 后处理 step

| N | ope3（integer rank，half L） | parity（KK mode，mixed） | full-Q（sector，rank，行数） | Stage B (½,½)：raw L / KK、OPE L / 行数 | Stage B (1,1) | raw target |
|---|---|---|---|---|---|---|
| 5 | r1–4，half L0–3 | 639，0 | 六个，r0–4，1644 | L0–5 / L0–4 / 1224 | L0–5 / L0–4 / 588 | 15 条 edge |
| 6 | r1–4，L0–3 | 1036，0 | 六个，r0–4，2386 | L0–5 / L0–4 / 1710 | L0–5 / L0–4 / 1125 | 15 |
| 7 | r1–4，L0–3 | 1600，0 | 六个，r0–4，2614 | L0–5 / L0–4 / 1800 | L0–5 / L0–4 / 1065 | 15 |
| 8 | r1–4，L0–3 | 2024，0 | 六个，r0–4，2790 | L0–5 / L0–4 / 1872 | — | 15 |
| 9 | r1–4，L0–3 | 2814，0 | 六个，r0–4，2784 | L0–5 / L0–4 / 1908 | — | 15 |
| 10 | r1–4，L0–3 | 1772，0 | 六个，r0–4，2733 | L0–5 / L0–4 / 1962 | — | 15 |
| 11 | r1–4，L0–3 | 1616，0 | 六个，r0–4，2788 | L0–4 / L0–3 / 1656 | — | 12 |
| 12 | r1–4，L0–3 | 411，0 | (0,1)、(0,2)、(0,0)，r0–3，902 | window L0–1 已完成；完整 L2 window 在 2026-11-06 仍在计算（作业 5824）；用 81 态 L2 window 算出的**初步** KK/OPE L0–1（作业 6436，见下） | — | — |

N12 half sector 的初步结果（作业 6436，stageB-v2.1-prelim81，即 v0.3.1 的 `[stageb] prelim_top_window`）：L2 target
window 用保险作业 6194 存下的 81 态 partial checkpoint（frontier Δ 6.33，需要 6.80）。L1 中高于这个 guard 的 KK source
被去掉，所以 Δ ≳ 6.3 的 L1 mode 及其 OPE 行缺失。φφJ 不受影响：KK 只用能量低于 source 的 target，而 J 是 L0–L2 中
C₂ = 3 的最低态（下一个在 L2，Δ ≈ 2.94），所以 K₂(J) = 0，J 的 mode 就是 raw state。在 N8–11 上把 L2 window 截到 54 或
81 态做测试，φφJ 逐位不变，L1 的 J′（Δ 3.18）、J″（4.5）变化 ≤ 1e-4。N12 的值：f_φφJ = 0.7623487，
λ_iso = √2·f = 1.0781239，与生产路线（ope3 作业 3663）相同。这些输出是初步结果，不属于 N ≤ 11 的同法序列。

共同设置：ope3 source Δ ≤ 5.0，pair 表 Δ ≤ 6.5，KK threshold 0.25，half window 24 个态；full-Q source Δ ≤ 5.0，target Δ ≤ 6.6，完整
系数向量；Stage B raw window 到 Δ = 6.8，source Δ ≤ 5.0，target Δ ≤ 6.6，KK 用 integer run 的 generator fit，insertion Γ²、Q_G、O_S。

### 2.3 作业与代码版本

| N | 作业（台账） | 代码 |
|---|---|---|
| 5–9 | 每个 N 一个作业完成主链 + ope3 + parity（4148–4152）；full-Q 4212/4213；Stage B 4219/4220（(1,1) N6–7：4222）；raw target 5279 | Tcc v0.2.7（232da36），ope3 代码树 5f4185f1；full-Q 脚本 7d131f7d；Stage B 53d551e2 |
| 10 | 主链 4145，ope3 4146，parity 4147，full-Q 4214，Stage B 4221_10，raw target 5279 | 同上 |
| 11 | 主链 3825 → 3923 → 3984/4027/4028（L5 target）→ 4029；ope3 half 3698（v0.2.6）→ 3926；parity 3925；full-Q 4214；Stage B 4221_11 → 4887；raw target 5327 | v0.2.7（basis stage 为 v0.1.16，外部 basis）；Stage B 3729d7ad |
| 12 | 主链 3888 → 3889；ope3 half L0–2 3698 → 5425 → 3663；parity 3675；full-Q 5813；Stage B 5821（L0–1）、5824（L2）；L2 保险作业 6194（停在 81 态）；初步 KK/OPE 6436 | v0.2.7；ope3 code_v023（完整运行路径相同）；full-Q e561eb36；Stage B stageB-v2-lean（5821、5824）、stageB-v2.1-lean（6194）、stageB-v2.1-prelim81（6436） |

生产 manifest 按 stage 记录了 producer 版本与 commit；清单中列出。

### 2.4 不属于生产数据的
窗口敏感性测试（5833–5893）、N10 后续（5894、5896、5904）、N11 C₂ = 15、20 定向 KK 收缩（5816）、N12 影子 run（5440–5442、5537）
和 N12 KK 补边（5232–5353，已被主链 3889 取代）、其他 g 下的图表补算（5355 起、5577–5584、5646–5650、5660–5681），以及所有更早的
Tcc v0.1.x / Zhou run。它们不是任何表格的输入。在 v0.3.0 中，这些都只是换了 sector、L 范围或 Δ 截断的 plan（例如 `kk.pairs`、
`plan.sectors`、`stageb.lmax`），不需要单独的代码。

---

## 3. 重新生成清单

```bash
julia tools/data_inventory.jl configs/production/inventory_index.toml docs/data/DATA_INVENTORY
```

只读文本记录（TOML、CSV）；不读取任何 checkpoint，也不用目录列表判断覆盖范围，因为已完成 run 的载荷可能已移到归档。用 v0.3.0
算的 run 还会在 `manifest.toml` 和每个 step 输出目录的 `plan.toml` 中记录其 plan。
