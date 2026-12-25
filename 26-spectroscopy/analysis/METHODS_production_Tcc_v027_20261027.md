# 模糊球 SO(5) DQCP 生产计算：方法与全部可调参数（Tcc v0.2.7）

2026-10-27。本文按论文"方法"部分的写法，描述 N = 5–12 生产计算实际做了什么。每个数值参数都写出代码里的默认值、生产时的取值和来源文件，目的是让别人只凭本文和开源代码就能逐位复现。

所有数值都直接读自集群上的生产代码 `code_v027`（commit `232da369f399e6ec09574dc5f1a67df1e6352a6a`）、钉住的 FuzzifiED 源码，以及各 N 输出目录里的 `coverage_run.toml`、`manifest.toml` 和 `physics_report.toml`，没有凭记忆填写。代码位置用 `文件:函数` 标注，路径都相对于 `Tcc_v0.0.1/`。

本文不涉及盲 P/D 分析（`blindpd`）。盲分析的判据和阈值（κ_thr 等）见 `analysis/BLIND_PD_CODE_HANDOFF_20261025.md`；那些量是在本文产出的数据之上另行定义的。

---

## 0. 软件环境与版本

| 项 | 值 |
|---|---|
| 生产代码 | Tcc v0.2.7（`src/version.jl`），git commit `232da369…`，代码树摘要 `5f4185f1dd7002536bd733da6598f3d48ae09d8fb215c1fd4851f05a5ce4cd13`（`tree_digest`：CRLF→LF，POSIX 路径按字节排序，见 `src/digest.jl`） |
| Julia | 1.11.7 |
| FuzzifiED | 2.0.1，本地路径包。README 记录的上游 commit 为 `673810c1`，未修改。FuzzifiED_jll 1.3.0+0（git-tree-sha1 `9a6ae69d…`） |
| KrylovKit | 0.10.4，本地路径包，未修改 |
| 其他依赖 | WignerSymbols 2.0.0，SpecialFunctions 2.9.0（以 `Manifest.toml` 为准） |
| 浮点类型 | `FuzzifiED.ElementType = Float64`。哈密顿量是实对称矩阵，所有本征向量都是实向量 |
| 线程环境 | `OMP_NUM_THREADS=1`、`JULIA_PKG_PRECOMPILE_AUTO=0`（`env.sh`） |

线程数、分块宽度、驻留模式和 BLAS 线程数只影响速度，不影响任何数值结果，见 §13 的分类。

---

## 1. 模型

### 1.1 Landau 能级投影与轨道

- 球面中心放置 2s 个磁单极，取最低 Landau 能级，s = (N − 1)/2。每个味有 N 个轨道 m = −s, …, s。
- 共 4 个味，半满，总电子数 N_e = 2N。
- 味按辛结构分成两段（segment）：A = (f₁, f₂)，B = (f₃, f₄)。段内配对为 Δ_seg = c_{f₁}c_{f₂}，代码中用矩阵 [0 1; 0 0] 表示。
- 每段有一个 SU(2) 味对称性，于是 SU(2)_A × SU(2)_B ⊂ Sp(2) ≅ Spin(5)。
- 所有算符都写成"段内项 + 段间耦合"的 2+2 分段形式（FuzzifiED `SO3lver`）。

### 1.2 哈密顿量

H(g) = H_den − g · H_pair（`src/model.jl:build_terms`、`set_g!`）。两项都只含 V₀ 赝势，取 V₀ = 1，其余赝势为 0。具体由以下几部分组成：

- **密度–密度项 H_den**
  - 段内：`SingleSegCouple(2, p, GetDenIntTerms(N, 2), [0,0,0])`，p = A、B 各一次。`GetDenIntTerms(N, 2)` 的默认参数是 `ps_pot = [1.0]` 和单位味矩阵 M^A = M^B = I₂，对应 Σ U_{m₁m₂m₃m₄} c†_{m₁f}c†_{m₂f′}c_{m₃f′}c_{m₄f}。
  - 段间：`2 · CoupleDecomps([n, n], ConvPsPot(RecoupleAngMom(s, [1]))…)`，其中 n = `GetDensityMod(N, 2, I₂)`。
  - 段内与段间合起来，就是四味总密度的 V₀ 接触相互作用。
- **配对项 H_pair**
  - 段内：`GetPairIntTerms(N, 2, [0 1; 0 0])`，ps_pot 默认取 `[1.0]`，对应 c†_{m₁,1}c†_{m₂,2}c_{m₃,2}c_{m₄,1}。
  - 段间：`CoupleDecomps([Δ′, Δ], ConvPsPot(s, [1])…, [2 −2; 0 0; 0 0])` 加上它的反序项，其中 Δ = `GetPairingMod(N, 2, [0 1; 0 0])`。
  - 合起来即 (Δ_A + Δ_B)†(Δ_A + Δ_B) 的 V₀ 通道，其中 Δ_seg = c_{f₁}c_{f₂}。
- **实现方式**：程序只组装一次与 g 无关的模板 `nn + dd`，换 g 时只改写通道系数，见 `set_g!`。密度通道的系数取原值，配对通道乘以 −g。代码要求所有通道系数为实数，虚部必须 < 1e-11。

赝势矩阵元由 FuzzifiED `GetIntMatrix` 给出：

U_{m₁m₂m₃m₄} = Σ_l V_l (2N − 2l + 1) · (s s N−l; m₁ m₂ −m₁−m₂)(s s N−l; m₄ m₃ −m₃−m₄)

这里 `ps_pot[1]` 对应 V₀，即两粒子总角动量 2s 的通道。

### 1.3 SO(5) Casimir

C₂ 的定义见 `src/model.jl:build_terms`：

- 段内项：`GetC2Terms(N, 2, :SU) + (n_f − 2)/4 · GetPolTerms(N, 2)`，n_f = 4。
- 段间密度项：所有秩 l = 0…2s 的通道系数都取 `cross_density_coefficient(N)`，N 为奇数时等于 −½，N 为偶数时等于 +½（`src/so5_c2_density_phase.jl`）。这个与 N 奇偶有关的号，来自钉住版本的 `GetDensityMod` 给电子模附加的 (im)^{2m} 相位。
- 段间配对项：对偶数 l，系数取 −1。

归一化为 C₂(5) = 2、C₂(10) = 3、C₂(14) = 5。表示的识别规则（Dynkin 标签 [a; b] 与 C₂ 的对应）见 `src/kkstage.jl:so5_types`。

### 1.4 耦合常数 g(N) 的选取（§4 详述）

g 是在每个 N 上用有限尺寸条件 F(g) = 0 定的：要求以流算符 J 定标 Δ_J = 2 时，应力张量 T 的维数为 Δ_T = 3。这个条件只是有限 N 的匹配，代码自己的输出里写明 "not a CFT critical point"。

---

## 2. Hilbert 空间与对称扇区

### 2.1 段空间（segment spaces）

由 `src/model.jl:segment_setup`、`build_segment_spaces` 构造，底层是 FuzzifiED `BuildSegSpaces`。

- **每段的量子数**：段内粒子数 n_e（取 0…2N）、2L_z（`GetLz2QNDiag(N, 2)`），以及味 S^z（`GetFlavQNDiag(N, 2, [1, −1])`，取 S^z = 0）。
- **扇区选择**：每个 n_e 取 2L_z ≡ (N+1)n_e (mod 2) 的最低 |L_z| 扇区，即 `sec_pt = [n_e, ((N+1)n_e) % 2, 0]`。
- **多重态分离**：联合对角化 L²（由 `GetLzLpTerms` 给出）与段 SU(2) Casimir（`GetC2Terms(N, 2, :SU)`），比值取 `l2c2_ratio = √2`（FuzzifiED 默认）。段自旋只保留 S_seg ∈ {0, 1, 2}（`c2_rng = S(S+1)`），这已足够覆盖 SO(5) 非旋量表示的低能部分。
- **规范任意性**：简并多重态的基由 `eigen()` 任意选取，两次构建得到的基并不相同，因此本征向量只在算出它们的那份段基中有意义。每个 `eig.ckpt` 都记录所用段基检查点的 SHA-256，后续阶段使用前逐一核对（见 README "本征向量与段基底绑定"）。
- **粒子–空穴半量构建**（`src/ph.jl`，`basis.ph_half`）：
  - 默认值是 `"auto"`，即 N ≥ 10 时开启。
  - 开启后只对角化 n_e ≤ N 的扇区；n_e > N 的扇区用段内 PH 映射 P c†_{m,f}P⁻¹ = (−1)^{s−m} ε_f c_{−m,f̄} 生成。
  - 得到的多重态子空间与直接构建相同，只差多重态规范（因此基的 SHA 不同）。验证结果：N4–N12 上 |U′U − I| ≤ 1.3e-12；谱的差 ≤ 2.7e-13。

### 2.2 复合块 (s_A, s_B, L)

- 复合空间为 `BuildCompSpace([sp_A, sp_B], [2N, 0, 0], 2L)`：总粒子数 2N，总味 S^z = 0，总角动量为 L 的最高权多重态。
- 块记作 `s{a}_s{b}_L{L}`，a ≤ b，a、b 是两段的 SU(2) 自旋。
- 每个 SO(5) 多重态都会在若干个 (s_A, s_B) 块中出现副本。在 N12 上，(1,1) 与 (0,x) 之间的副本已经做过交叉检验：|ΔE| ≤ 6.9e-9，宇称 184/184 一致（`analysis/n12_cross35p_5228_5229_20261025.md`）。

### 2.3 段交换宇称 X

见 `src/exchange.jl`。

- **定义**：对角块 (s, s, L) 上有段交换算符 X，由 FuzzifiED `PermFirstSecondSegs` 给出，作用是交换两段因子并附加 SO(3) 重耦号。整数自旋块中每段都有偶数个粒子，所以费米重排号为 +1。
- **检查**：代码检查 X 是一个带符号置换，并且满足 X² = 1。
- **约化求解**：X = ±1 两个扇区在长度约一半的约化空间中分别求解，基为 e_k = (|i⟩ + c_k|j⟩)/√2，或在不动点上取 |i⟩。`spectrum.parity = "both"` 时两个扇区都求，各取 nev 个态。
- **非对角块**：(a ≠ b) 的块不分 X，统一记为 X = 0。

### 2.4 生产块的维数（Lanczos 实际作用的扇区维数）

| N | (0,0) L0，X=+1 / −1 | (0,1) L1 | 最大块 | 生产块数 |
|---|---|---|---|---|
| 5 | 18 / 18 | 62 | (0,1) L3：96 | 30 |
| 6 | 71 / 52 | 315 | (0,1) L4：598 | 30 |
| 7 | 293 / 293 | 1 898 | (0,1) L4：4 280 | 30 |
| 8 | 1 716 / 1 582 | 12 762 | (0,1) L4：31 893 | 30 |
| 9 | 10 964 / 10 964 | 94 320 | (0,1) L4：249 340 | 30 |
| 10 | 80 990 / 79 926 | 748 172 | (0,1) L4：2 049 387 | 30 |
| 11 | 640 086 / 640 086 | 6 295 212 | (0,1) L4：17 636 814 | 30 |
| 12 | 5 408 157 / 5 398 483 | 55 612 834 | (0,1) L3：126 012 436 | 12 |

N5–11 的 30 个块是 (s_A, s_B) ∈ {0,1,2}²（a ≤ b，共 6 对）乘 L = 0…4。N12 只有 (0,0)、(0,1)、(0,2) 三对乘 L = 0…3。N12 上 (1,1) 的 L0–3 由交叉检验 run `cross35p_N12` 单独计算，其中 (1,1) L3 维数为 2.178×10⁸，这批数据不进入 KK。

---

## 3. 数值对角化

### 3.1 求解器

函数为 `src/runner.jl:lowest`。

- **小扇区**：扇区维数 n ≤ 400 时做精确稠密对角化。程序逐列作用得到矩阵，对称化为 (M + M′)/2 后调用 `eigen(Symmetric)`。
- **大扇区**：用 KrylovKit Lanczos，`eigsolve(f, x₀, k, :SR, Lanczos(krylovdim, tol, maxiter, verbosity=0))`。
  - 初始向量为 x₀ = normalize(randn(MersenneTwister(seed), n))。
  - **Krylov 维数**：k ≤ 90 时取 min(max(2k, k+10), 100)，与 FuzzifiED `GetEigensystem` 相同；k > 90 时取 k + max(30, ⌊k/2⌋)。
  - `spectrum.tol` 默认 1e-10，生产值 1e-10。
  - maxiter = 500。
  - 若 KrylovKit 返回的收敛对多于 k 个，只保留能量最低的 k 个，以保证行数确定。
- **随机种子**（全部固定，保证可复现）：

  | 用途 | 种子 |
  |---|---|
  | 谱块 | 1000a + 100b + 10L + (σ+1)，σ 为 X 扇区（−1、+1，非对角块为 0） |
  | 谱块的 deflation 扩展 | 上式 + 7919 |
  | target 窗口 | 71231 + 100a + 10b + l + 7(σ+1)；deflation 时再加 104729 |
  | target 独立复核 | 99871 + 100a + 10b + l（补空间检验再加 13σ） |
  | 定标（tune） | 5052026 + 100s_A + 10s_B + l；最终独立求解再加 7919 |
  | OPE half 扇区 | 424242 + k |

- **哈密顿量作用核**：维数 ≤ `threads.native_dim_max`（默认 2×10⁷）时用 FuzzifiED 自带的逐向量作用；更大的块用 Tcc 自写的列分块作用。两者数学上相同。

### 3.2 窗口与覆盖

- **窗口大小**：每个块、每个 X 扇区求最低 `nev` 个态；单个块可以用 `block_nev` 覆盖这个值，单个扇区可以用 `parity_nev` 覆盖。各 N 的取值见 §12。
- **覆盖驱动**（`bench/coverage_run.jl`，命令为 `coverage_run.jl run.toml 6.0 400`）：
  - 先按初始窗口求解，再计算每个扇区窗口顶端的 Δ（定义见 §5）。
  - 若某扇区既不完整、顶端 Δ 又低于 **Δ_cut = 6.0**，就把该扇区扩大到 k = min(dim, k_max, max(n + 8, ⌈1.6n⌉))，其中 **k_max = 400**。扩大时设 `spectrum.extend = true`，旧向量逐位保留，只用 deflation 求新态。
  - 重复到所有扇区都达到 Δ ≥ 6.0 或已完整，最多 50 轮。
  - 生产结果：N5、N6 各扩了 1 轮，其余 N 一轮未扩；全部输出 `COVERAGE_DONE`。
- **Deflation 扩展**（`lowest_deflated`）：
  - 求解算符 g = QHQ + σP，其中 P = V₀V₀′，σ = 10 · max|E_ref| + 100。
  - 求出新态后，先去掉它们在旧空间的分量，再做 QR 和 Rayleigh–Ritz。
  - 若新态的能量低于旧窗口顶端减 1e-8，程序直接报错。这说明旧窗口不是完整的最低前缀。

### 3.3 C₂ 抛光（近简并不同表示的分离）

见 `src/targets.jl:polish_c2!`。

- **触发条件**：某列的 C₂ 残差超过 trigger（谱块用 1e-6，即 `GATE.rc`；target 窗口用默认 1e-7）。
- **处理方法**：取同一 X 扇区内与该列能量差 < `window` = 1e-3 的所有态，在它们张成的子空间里对角化 C₂。C₂ 本征值差 ≤ 1e-6 的归为一组，组内再对 H 做 Rayleigh–Ritz。能量换成 Ritz 值，变化量约 1e-12。
- **冻结列**：已验收的旧列不参与抛光。
- **target 窗口的额外步骤**：先把能量差 ≤ 1e-7 的数值简并簇分出来，簇内对角化 C₂（`resolve_c2!`，tol = 1e-7）；簇内不混合不同的 X 扇区。

### 3.4 验收门槛（硬性，不可放宽）

门槛常数 `GATE` 定义在 `src/gates.jl`。下列每一项不通过，程序就抛出 `GATE_FAIL`。

| 检查 | 阈值 |
|---|---|
| H 残差 ‖Hv − Ev‖ | ≤ 1e-6 |
| C₂ 残差 ‖Cv − c₂v‖ | ≤ 1e-6 |
| 列范数误差 | ≤ 1e-6 |
| ‖V′V − 1‖_F | ≤ 1e-6 |
| C₂ 与最近整数之差 | ≤ 1e-5 |
| target 独立复核的能量差（fresh 模式） | ≤ 1e-7 |
| target 独立复核的子空间最小奇异值（fresh 模式） | ≥ 1 − 1e-5 |
| 能量排列 | 升序，全部有限 |

此外每一列都记录 SHA-256，作为向量的精确身份；增量复用和"旧列不变"的证明都依赖这个值。生产数据里实际达到的残差远小于门槛，例如 N12 的 φ、J、T 锚点态 H 残差约 1e-13。

---

## 4. 耦合常数定标

见 `src/tuning.jl`，它逐字移植了 Zhou v0.0.5 的 `coordinator.find_root` 和 `sector_worker`。

**定标函数：**

F(g) = 2(E_T − E₀)/(E_J − E₀) − 3

- E₀：(0,0) L0 中 C₂ = 0 的最低态（X = +1 扇区）
- E_J：(0,1) L1 中 C₂ = 3 的最低态
- E_T：(0,0) L2 中 C₂ = 0 的最低态

**每个 g 点上求解三个锚点态：**

- 窗口依次取 k = 8、12、24，Lanczos tol = 1e-9。
- 门槛：H 残差和正交性都 ≤ 1e-7；目标态满足 |C₂ − 目标值| ≤ 1e-5 且 C₂ 残差 ≤ 1e-6；目标态下方所有态的 C₂ 都已整数化（否则报错 "unresolved lower C2"）；窗口末端能隙 > 1e-6，或窗口已覆盖整个扇区。

**求根算法**（`find_root`）：

| 参数（`[tune]`） | 默认 | 含义 |
|---|---|---|
| start | run 的 g，否则 0.9753477137817606 | 起点 |
| bounds | [0.90, 1.12] | 允许的 g 区间 |
| maxpoints | 16 | 不同 g 点的上限 |
| ftol | 1e-5 | 要求 \|F\| ≤ ftol |
| xtol | 1e-4 | 要求括号宽度 ≤ xtol |
| exchange | true | (0,0) 锚点只在 X = +1 扇区求 |

算法步骤：

1. 从 start 出发，依次在 ±0.005、±0.015、±0.035、±0.075 和区间两端取点，直到找到变号的括号。
2. 在括号内做带保护的割线迭代；新点距括号端点至少 1e-6 × 宽度，退化时改用二分。
3. 当 |F| 已满足 ftol 但括号仍宽于 xtol 时，在当前最优点两侧 ±0.49 xtol 处各取一点收窄括号。

**接受条件：**

- 最优点与最近的另一 g 点之间，三个锚点态的重叠都 ≥ 0.95（连续性）。
- 换种子的最终独立求解仍满足 |F| ≤ ftol。
- 独立求解与原求解的能量差 ≤ 1e-7。

**生产结果**（括号宽度均为 4.9e-5）：

| N | g\* | F(g\*) | 来源 |
|---|---|---|---|
| 5 | 0.8642902899515241 | −3.52e-7 | `results/cov_v0114/N5/tune`（v0.1.14），11 个点 |
| 6 | 0.8614354464649371 | −1.40e-6 | `cov_v0114/N6/tune`，11 个点 |
| 7 | 0.8715829719358338 | −1.58e-7 | `cov_v0114/N7/tune`，9 个点 |
| 8 | 0.8903705662882018 | −7.29e-6 | `cov_v0114/N8/tune`，6 个点 |
| 9 | 0.9149510000000001 | +6.78e-6 | `cov_v0114/N9/tune`（v0.1.15），6 个点 |
| 10 | 0.9437 | −2.35e-6 | `hiscalar_3334/N10/tune`（v0.1.13） |
| 11 | 0.9753477137817606 | +2.41e-6 | Zhou v0.0.3（`Zhou_v0.0.3_so5n11_epyc64_gstar_20260924/approved_gstar.toml`） |
| 12 | 1.0092383457693275 | −4.00e-6 | Zhou v0.0.5（`Zhou_v005_ParallelTune_20261006/results/N12_scan/selected_g.json`），括号 [1.0091893…, 1.0092383…]，连续性重叠 ≥ 0.99999999988 |

表中 F 值都在生产 run 里用最终窗口重算过（`physics_report.toml`），与定标时的值一致。生产 run 中 g 作为数值直接写入 `run.g`，不再重跑 tune 阶段。

---

## 5. 能量标定

- 维数定义为 Δ = α(E − E₀)，其中 α = 2/(E_J − E₀)，即以 Δ_J = 2 定标。三个锚点的定义同 §4。
- 在 g\* 处 F ≈ 0，因此 Δ_T ≈ 3。
- summary 阶段（`src/pipeline.jl`）和 KK 定标（`kk_calibration!`）用的是同一个 α；两条路径各自独立算出，结果一致。
- 这个标定没有做任何有限尺寸修正，也没有外推。

---

## 6. KK target 窗口

见 `src/targets.jl:extend_targets`。KK 投影要求每个源块 L_i 的相邻角动量 L_f ∈ {L_i − 1, L_i, L_i + 1}（L_i = 0 时只取 L_f = 1）都有完整的最低窗口，覆盖到所需能量。

- **源 L 的上限**：`source_lmax` = max(`spectrum.lmax`, 显式块列表中的最大 L)。N5–11 为 4，N12 为 3。target 窗口因此算到 source_lmax + 1。
- **所需能量**：
  - 先取 need_l = 所有相邻源窗口里的最高能量。
  - 若设了 `targets.source_delta_max`（v0.2.7 起，生产值 **6.2**），则把 need_l 截到 E₀ + 6.2/α。高于这个上限的源态在 KK 中记为 `partial_source_coverage`。
- **前沿（frontier）**：每个扇区的窗口若已覆盖整个扇区，前沿记为 +∞；若窗口最后两个能量之差 > `guard`，前沿为窗口顶端能量；否则记为 −∞，表示窗口切在一个简并簇里。整个窗口的前沿取各扇区的最小值。窗口完整的判据是前沿 > need + guard，`guard` 默认和生产值都是 **1e-5**。
- **直接复用 run 窗口**：如果 run 自己的块窗口已经满足完整判据，并且通过 §3.4 的门槛，就直接作为 target，状态记为 `reused_run_window`。
- **新求解**（`target_growth = "fresh"`，默认）：
  - **首次窗口大小**：`first_k = "estimate"`。若本块已有窗口，就数出所需能量以下的态数，乘 1.15 再加 8；若窗口还没到所需能量，就按能级数 ∝ (E − E₁)^{1.5} 外推，乘 1.1 再加 8。没有本块窗口时，用同一对 (a, b) 上一层 L 的 target，按维数比例缩放后同样估计。结果不低于 `initial_nev`。
  - **失败后的下一次**：k ← max(k + 8, ⌈1.5k⌉, 外推估计)，上限为 min(`max_nev`, 扇区维数)。
  - **到达上限**：若到 `max_nev` 仍不完整，程序报错 `INCOMPLETE_TARGET_WINDOW`，不会静默截断。
- **独立复核**（`independent_check = true`，即补空间检验 `complement`）：
  - 在每个扇区里，对窗口的正交补用 deflation 换种子求最低 2 个态（`nextra = 2`）。
  - 记 margin = 补空间最低能量 − 窗口顶端。若 margin < −1e-7，说明窗口漏掉了态，判 `GATE_FAIL`；若 −1e-7 ≤ margin ≤ guard，说明窗口顶端切在简并簇里，就扩大窗口重来。
  - 另一种模式 `independent_check = "fresh"` 改为整窗重新求解，比较能量（门槛 1e-7）和子空间奇异值（门槛 ≥ 1 − 1e-5）。
- **定稿**：窗口先做 C₂ 分簇和抛光（§3.3），再重新排序、重算前沿、过门槛，然后写入，状态记为 `guarded_lowest_window`。
- **身份绑定**：每个 target 记录 (N, g, 段基 SHA, 块, 维数, X 限制)。尝试缓存还额外绑定 tol 和 guard；身份不符的缓存会被移走，不会复用。
- **生产参数**：`initial_nev` 为 30/40/60/80/120/60/48/24（N5→N12）；`max_nev` 在 N5–11 为 4000，N12 为 400；`target_parity = "both"`。

---

## 7. KK 投影（primary 候选）

见 `src/kkstage.jl` 和 `src/ZhouGenerator.jl`。

### 7.1 生成元候选

用两个局域算符的 l = 1 球谐分量作为候选（`generator_candidates(N; rank=1)`）：

- O₁ = (n†n)_{l=1}，密度平方
- O₂ = (Δ†Δ)_{l=1}，辛配对平方，Δ 取段内 (f₁, f₂) 配对

构造细节：

- 观测量用 `GetDensityObs` 和 `GetPairingObs(…, mom_incr=false)` 构建，半径平方取 `ObsNormRadSq = N`。
- 配对观测量要把 m 反号，并补回 i^{2m} = (−1)^m 相位，记为 `pair_up`。
- 段内部分为 `SingleSegCouple(2, p, AngModes(o′o), 2·rank, 0)`。
- 段间部分为 `ContactCouple`，乘以 cross_scale = 1/(N√(4π))；密度项再乘 2，配对项取两种序。
- 秩为奇数时 O₂ 整体取负号。
- 生成元写成 K = c₁O₁ + c₂O₂，矩阵元只取"降"的部分（见 §7.3）。

### 7.2 生成元系数的定标（真空定标）

见 `kk_calibration!` 和 `kk/KKProjection.jl:fit_vacuum_generator`。

- **参考态**：从 (0,0) L0 → L1 的边取三个态：v 为 C₂ = 0 的最低态（真空）；s 为 C₂ = 0 的第二个态（单态 S）；descendant 为 L1 中 C₂ = 0、能量最接近 E_S + 1/α 的态（即 ∂S）。
- **振幅与符号**：amplitudes_p = ⟨∂S|O_p|S⟩，整体符号取绝对值最大分量的符号。
- **拟合问题**：在线性约束 Σ_p c_p · amplitudes_p = √(2Δ_S) 下，使真空泄漏 c′Gc 最小，其中 G 是真空像的 Gram 矩阵（image_gram）。
  - 求解时先对 G 做本征分解，截断阈值 rtol = 1e-11。
  - 若约束方向落在 G 的零空间里，就在零空间内取解；否则用伪逆解。
- **生产输出**：系数 (c₁, c₂)，`vacuum_leakage` = c′Gc，`descendant_gap_error` = α(E_∂S − E_S) − 1。各 N 的值见 §12。
- **可选的冻结回归**：`kk.legacy_calibration` 可以用于强制核对与旧系数的差：系数差 ≤ 1e-5，α 差 ≤ 1e-10。生产 run 没有设置这一项。

### 7.3 K² 与分类

见 `kk_classify`。

- **边**（`kk_edge!` 与 `src/edges.jl:edge_arrays`）：overlaps[p] = T′ O_p S，image_gram[p, q, j] = ⟨O_p S_j, O_q S_j⟩。
  - 每条边都检查生成元不改变 C₂：不同 C₂ 之间的矩阵元范数 ≤ 1e-6 · ‖M‖。
  - 能量容差 energy_atol = max(1e-8, 10 · (源窗口最大 H 残差 + target 窗口最大 H 残差))。
- **守护源（guarded source）**：L_i 所需的相邻 L_f 必须都存在（没有 `missing_L`），并且源态满足 E_i < frontier_f − energy_atol 对所有边成立。若任一 L_f 缺失，该块不产生任何守护源，状态记为 `incomplete`。
- **每个 C₂ 通道**（C₂ 取整数）上的计算：
  - M = c₁O₁ + c₂O₂，只保留 target 能量 < 源能量 − energy_atol 的元素，记为 K。
  - K² = Σ_{L_f} (2L_f + 1)/(2L_i + 1) · K′K。
  - 自检：校准后的捕获范数不超过全像范数（容差 1e-7）；K² 的本征值 ≥ −1e-8。
  - 对 K² 对角化，保留本征值 ≤ threshold 的子空间 Q，再在 Q 内对角化源能量，得到投影模式的能量和能量混合残差。
- **阈值**：`kk.thresholds` 默认和生产值都是 [0.05, 0.1, 0.25, 0.5]。报告与 OPE 投影基使用 **0.25**（`kk.report_threshold`，默认 0.25）。
- **通道状态**：

  | 状态 | 含义 |
  |---|---|
  | `finite_saved_window_complete_K_action` | 该通道的全部源都是守护源 |
  | `partial_source_coverage` | 部分源高于前沿或 Δ 上限，未被守护 |
  | `incomplete` | 没有守护源 |

  所有状态都带 `CFT_primary_certified = false`。
- **诊断**（`kk/diagnostics.toml`）：
  - 约化厄米共轭检验，只在两侧都是 `reused_run_window` 时进行：L0↔L1 的因子为 √3，L1↔L2 的因子为 √(5/3)，误差须 < 1e-7。
  - 同 L 的转动恒等分量 μ（仅作诊断）。
- **输出**：`kk/projected_states.csv` 和 `kk/channel_coverage.csv`，以及 `physics_primaries.csv`，它只收阈值 0.25 的行。

这里的阈值 0.25 是生产代码的固定报告阈值。盲分析不直接用它，而是用 κ = K²/(2Δ) 的直方图谷值另定阈值，见盲分析交接文档。

---

## 8. OPE 阶段（pipeline 内）

见 `src/ope.jl`，移植自 Zhou v0.0.5 的 `tuned_postprocess.jl` 和 `half_tuned.jl`。

- **插入算符**：Γ² 密度插入 n_l = n_A − n_B 的秩 l 分量（`gamma2_terms`，`GetDensityObs(N, 2, I₂; norm_r2=N)` 经 `FilterL2`），即 φ 分量。
- **默认边**：`ope.edges` = [[0,0,0], [2,0,2]]，格式为 [秩, L_i, L_f]，都在 (0,0) 块上。
- **整数扇区锚点**：
  - 归一化 n = |⟨φ|Γ²₀|0⟩|，φ 取 L0 中 C₂ = 2 的最低态。
  - f_φφS = 1 · |⟨φ|Γ²₀|S⟩|/n
  - f_φφT14 = (√5/2) · |⟨φ|Γ²₀|T14⟩|/n，T14 取 L0 中 C₂ = 5 的最低态
  - f_φφstress = √(15/8) · |⟨stress|Γ²₂|φ⟩|/n
  - 每个量都分别在原始窗口基、L0 的 KK 投影基（阈值取 `ope.threshold`，默认 0.25）、以及 L0 与 L2 都投影的基上计算。
- **φ×φ 单态与 T14 塔**（`ope/phi_phi_towers.csv`）：对 L0 的每个 C₂ ∈ {0, 5} 态计算 |⟨φ|Γ²₀|X⟩|/n，C₂ = 5 时乘 CG 因子 √5/2。
- **半整数扇区 (½,½)**（`ope.half = true`）：
  - 段空间取 n_e 为奇数、段自旋 ½；复合空间为 `[2N, 0, 2]`。
  - 求解 L0（目标 C₂ 为 2、5）和 L1（目标 C₂ 为 3）的最低窗口，k 依次取 6、10、16、24，Lanczos tol = 1e-10；门槛为 H、C₂ 残差和正交性都 ≤ 1e-6。
  - f_φφJ = √3 · |⟨J|Γ²₁|φ⟩|/n，f_φφT_half = √2 · |⟨φ|Γ²₀|T⟩|/n。
  - 带符号的共轭门槛：|amp_t − amp_tb| 与 |amp_j + amp_jb/√3| 都须 ≤ 1e-7。
  - 维数核对表 `HALF_DIMS` 中 N12 的条目为 (28 586 486, 85 263 014)。
- **可选参考门槛**：`ope.reference = {f_J, f_T}`，若设置则要求差 ≤ 1e-7。
- 输出中写明 "raw finite-N estimates; no continuum extrapolation"。

---

## 9. 三点插入与扩展 OPE（ope3，独立于 run 的后处理）

见 `src/ope3.jl` 和 `bench/ope3_run.jl`。ope3 只读 run 目录，结果写到单独的目录。

**选项**（opts TOML）：

| 键 | 代码默认 | 生产值 | 含义 |
|---|---|---|---|
| src_dmax | 5.0 | 5.0 | 秩 ≥ 1 的 Γ² 边只取 Δ ≤ 5 的 L0 源态 |
| pair_dmax | 6.5 | 6.5 | 配对表的 Δ 上限 |
| int_ranks | [1,2,3,4] | [1,2,3,4] | 整数扇区 φφ → 自旋 l 塔的秩 |
| half_lmax | 3 | 3 | 半整数扇区计算到 L = 3 |
| half_nev | 24 | 24 | 半整数扇区窗口大小 |
| threshold | 0.25 | 0.25 | 使用的 KK 投影模式阈值 |
| image_bytes | 16e9 | 16e9（N5–11），2e11（N12） | 像向量内存上限，只影响速度 |
| qg_gate | N ≤ 7 | 默认 | Q_G 四味 Terms 与两段展开的一致性门槛（< 1e-11） |
| half_only | false | — | 只预算半整数扇区（v0.2.6） |

**插入算符与定标：**

- **Γ² 密度** n_l：任意秩 l。
- **单态插入** O_S = b_ρ(ρ†ρ) + b_Δ(Δ†Δ)，与 KK 生成元用同一组算符，但秩分别取 0 和 2。系数由两个条件确定：⟨stress|O_S^{(2)}|0⟩ = 0，以及 ⟨S|O_S|0⟩ = Z_S = ±1，其中 S 的符号由 ⟨φ|n₀|S⟩ > 0 锚定。门槛：零化残差 < 1e-8，||Z_S| − 1| < 1e-8。
- **张量插入** Q_G：取 G = (−Q₁₁ + 4Q₂₂ − Q₃₃ − Q₄₄ − Q₅₅)/√20，用精确的 Fierz 形式构建，`ObsNormRadSq = 1`（`tensor_g_fierz_couplings`）。Z_T = |⟨T|Q_G|0⟩|。
- **φ×φ → 自旋 l**：λ = c_l · CG · |⟨O_l|n_l|φ⟩|/|⟨φ|n₀|0⟩|，其中 c_l = √((2l+1)!!/l!)，c₁ = √3，c₂ = √(15/2)。CG 因子：单态 1，整数 T14 为 √5/2，半整数 10 为 1，半整数 T14 为 √2。
- **门槛**：各插入矩阵的厄米性 < 1e-7；⟨0|Q_G|0⟩ 和 ⟨S|Q_G|S⟩ 必须为零（< 1e-8 · Z_T）；半整数扇区满足选择定则。

**生产目录：**

| N | ope3 输出 | 所用 run |
|---|---|---|
| 5–9 | `results/ope3_20261016/N5…N9` | `supp_v027_20261016/N*` |
| 10 | `results/ope3_20261016/N10_L4` | `supp_v027_20261016/N10` |
| 11 | `results/ope3_20261012/N11` | `supp_v0116_20261012/N11` |
| 12 | `results/ope3_20261012/N12` | `supp_v0116_20261012/N12` |

N12 分两段运行：N12a 先做低 L 边；作业 3663（N12b）补算 r4 边和 half L3，于 10-28 02:34 CST 完成，墙钟 23.7 h，峰值内存 504 GiB。

N12 的 ope3 用的是 code_v023（Tcc 0.2.3，commit `a373565f`）。它与 v0.2.7 的 `src/ope3.jl`、`bench/ope3_run.jl` 只差 v0.2.6 新增的 `half_only` 分支，完整运行路径逐行相同；其余依赖文件（edges、ZhouGenerator、model、seglib、kkstage）的 SHA 完全相同。

`results/ope3_20261012/N5–N10` 是建立在旧 run（`cov_v0114`、`cov_v0116`）上的早期结果，不是生产版本。

---

## 10. 物理宇称 P

见 `src/parity.jl`、`bench/parity_run.jl` 和 `tools/ope3_parity_join.py`。

- **定义**：P 是 arXiv:2306.16435 中的粒子–空穴变换 c → Jc†（同时 i → −i）。在 2+2 分段下，它等于两段各自的段内 PH 映射 P_seg 之积。
- **作用方式**：P_seg 把多重态 |n_e, l, α⟩ 映到 |2N − n_e, l, β⟩，对应的正交矩阵 U^{(l)} 由存储的代表分量算出，正交误差须 ≤ 1e-8。在复合通道上，系数块按 X → U_B X U_Aᵀ 变换。
- **物理宇称约定**：P_phys = ⟨v|P_seg|v⟩ · ⟨vac|P_seg|vac⟩ · (−1)^L。之所以要乘 (−1)^L，是因为 P_seg 含 m → −m，等于 P 与一次转动之积。真空因子取 (0,0) L0 块中 C₂ = 0 的最低态；它的符号随 N 变，例如 N5 为 −1，N10 为 +1。对于没有 (0,0) L0 块的 run，可以用参数 `vacuum_raw=±1` 指定。
- **门槛**：每个存储的本征态都必须是 P_seg 的纯本征态，残差 < 1e-6，且 |⟨P⟩| 与 1 的差 < 1e-6。实测残差 ≤ 3.9e-10（N5、N10）。
- **验证**：v0.2.3 开发时，N10 复现了 2306.16435 Table VI 全部 129 行的宇称（只对照宇称一列）。这次写文档没有重新读那张表。
- **KK 模式的宇称**：⟨P⟩ = Σ_i q_i² P_i；若 ||⟨P⟩| − 1| ≥ 1e-6，该模式标为 `mixed`。窗口在 KK 之后被扩大时，按能量（|ΔE| ≤ 1e-10 · max(1, |E|)）且 C₂ 一致把源态映射到扩大后的窗口（v0.2.5）。
- **φφ 塔的宇称合并**（`tools/ope3_parity_join.py`）：整数扇区按 (L, C₂, E) 取同块的宇称；KK 行取 `parity_kk`；半整数扇区按同 (L, C₂) 且 |ΔE| < 1e-7 的整数块或 target 态取宇称；找不到的标 `unmatched`。

---

## 11. 复现流程（单个 N）

```bash
source env.sh                     # 设置 JULIA、TCC_PROJECT、OMP_NUM_THREADS=1
J="$JULIA --startup-file=no --project=$TCC_PROJECT --threads=96"
T=Tcc_v0.0.1
$J $T/bench/coverage_run.jl run.toml 6.0 400                         # basis → spectrum（覆盖到 Δ ≥ 6）→ targets → kk → ope → summary
$J $T/bench/parity_run.jl  <out>/coverage_run.toml <parity_dir> targets   # 宇称（块窗口和 target 窗口）
$J $T/bench/ope3_run.jl    <out>/coverage_run.toml <ope3_dir> prod.toml   # 三点函数与扩展 OPE
python3 $T/tools/ope3_parity_join.py <ope3_dir> <parity_dir>             # φφ 塔合并宇称
```

`run.toml` 的模板如下，以 N12 为例，其余各 N 的取值见 §12：

```toml
[run]
N = 12
g = 1.0092383457693275
out = "<输出目录>"
[basis]
segment_checkpoint = "<段基检查点；空字符串表示在 out 内新建>"
[spectrum]
lmax = 3
exchange = true
tol = 1.0e-10
parity = "both"
nev = 24
blocks = [[0,0,0],[0,0,1],[0,0,2],[0,0,3],[0,1,0],[0,1,1],[0,1,2],[0,1,3],[0,2,0],[0,2,1],[0,2,2],[0,2,3]]
residency = "pair"
[spectrum.block_nev]
s0_s1_L0 = 44
s0_s1_L1 = 44
s0_s1_L2 = 44
s0_s1_L3 = 44
s0_s2_L0 = 32
s0_s2_L1 = 32
s0_s2_L2 = 32
s0_s2_L3 = 32
[targets]
initial_nev = 24
max_nev = 400
guard = 1.0e-5
source_delta_max = 6.2
[kk]
cache = "<KK 项缓存目录>"
[ope]
half = true
[threads]
native = 8
tile = 64
```

**输出目录的约束**（`src/pipeline.jl`）：

- 一个输出目录绑定一组物理键：N、g、blocks、nev、exchange、parity、parity_nev、block_nev、lmax、tune。改变任何物理键都会被拒绝。
- 只有窗口键（blocks、nev、parity_nev、block_nev）可以在设了 `spectrum.extend = true` 时扩大；扩大时旧向量逐位保留。
- `manifest.toml` 按阶段记录 producer 的版本、代码树、commit，以及输出清单摘要；清单不符的阶段会被重跑。

---

## 12. 各 N 的生产参数与基本结果

**数据目录：**

- N5–10：`results/supp_v027_20261016/N*`
- N11、N12：`results/supp_v0116_20261012/N11`、`/N12`（目录名是历史遗留）。spectrum、targets、kk、ope、summary 的 producer 都是 v0.2.7；basis 阶段的 producer 是 v0.1.16，但这一阶段只登记外部冻结段基的路径与 SHA，不做计算。段基本身由 Zhou v0.0.3（N11）和 Zhou v0.0.5（N12）构建，见 §14 第 3 条。以 manifest 为准。（2026-11-02 更正：原文写作“各阶段的 producer 都是 v0.2.7”。）
- 宇称：`results/parity_20261013/…`

**窗口与求解参数：**

| N | g | spectrum nev（每扇区） | block_nev 覆盖 | 块 | source_lmax | targets initial / max_nev | 驻留模式 | 段基 |
|---|---|---|---|---|---|---|---|---|
| 5 | 0.8642902899515241 | 30 | s0_s1_L3 = 48 | 6 对 × L0–4 | 4 | 30 / 4000 | all | run 内直接构建 |
| 6 | 0.8614354464649371 | 40 | s0_s1_L3 = 64 | 同上 | 4 | 40 / 4000 | all | run 内直接构建 |
| 7 | 0.8715829719358338 | 60 | — | 同上 | 4 | 60 / 4000 | all | run 内直接构建 |
| 8 | 0.8903705662882018 | 80 | — | 同上 | 4 | 80 / 4000 | all | run 内直接构建 |
| 9 | 0.9149510000000001 | 120 | — | 同上 | 4 | 120 / 4000 | all | run 内直接构建 |
| 10 | 0.9437 | 60 | — | 同上 | 4 | 60 / 4000 | all | run 内构建（`ph_half=auto`，N ≥ 10 走 PH；以 basis 阶段 manifest 的 `ph_half` 为准） |
| 11 | 0.9753477137817606 | 48 | — | 同上 | 4 | 48 / 4000 | all | 外部冻结基：`Zhou_v0.0.3_so5n11_epyc64_gstar_20260924/checkpoints/n11_gstar_k40/segment_spaces.ckpt` |
| 12 | 1.0092383457693275 | 24（对角块） | (0,1) 各 L = 44；(0,2) 各 L = 32 | (0,0)、(0,1)、(0,2) × L0–3 | 3 | 24 / 400 | pair | 外部冻结基：`Zhou_v005_ParallelTune_20261006/inputs/N12/segment_spaces.ckpt`（SHA `470e0d7418e3238d…`） |

N5 和 N6 的窗口在覆盖驱动下各扩了一轮，表中是扩展后的最终值。所有 N 共同的设置：`lmax = 3`、`exchange = true`、`parity = "both"`、`tol = 1e-10`、`guard = 1e-5`、`source_delta_max = 6.2`、Δ_cut = 6.0、k_max = 400、KK 阈值 [0.05, 0.1, 0.25, 0.5]、报告阈值 0.25。

**定标与 KK 结果**（来自 `physics_report.toml`）：

| N | F | E₀ | E_J | E_T | α | (c₁, c₂) | 真空泄漏 | ∂S 能隙误差 | primary 候选（t = 0.25） |
|---|---|---|---|---|---|---|---|---|---|
| 5 | −3.52e-7 | 6.741381283833569 | 10.864889181586165 | 12.926642404449076 | 0.48502392855608323 | (−309.2116, 279.5419) | 3.27e-5 | 0.0264 | 171 |
| 6 | −1.40e-6 | 8.523480343768544 | 12.336422755932201 | 14.242891284357759 | 0.5245292962253522 | (−375.2409, 334.9152) | 8.55e-5 | 0.0674 | 274 |
| 7 | −1.58e-7 | 10.083065442107563 | 13.679321824922223 | 15.477449732180164 | 0.5561338756483963 | (−448.2803, 401.5722) | 1.57e-4 | 0.0838 | 434 |
| 8 | −7.29e-6 | 11.404442339760447 | 14.846345139898506 | 16.567283993582873 | 0.5810739338483868 | (−524.3143, 476.6061) | 2.44e-4 | 0.0877 | 551 |
| 9 | +6.78e-6 | 12.484141242664379 | 15.81400876254411 | 17.478953804502137 | 0.6006244957373666 | (−601.5262, 558.7834) | 3.45e-4 | 0.0853 | 774 |
| 10 | −2.35e-6 | 13.31739635387794 | 16.565310379798593 | 18.189263577010202 | 0.6157798463994382 | (−678.8481, 647.4377) | 4.57e-4 | 0.0799 | 470 |
| 11 | +2.41e-6 | 13.907015245143057 | 17.094447525264314 | 18.688167513632973 | 0.6274643111551582 | (−755.7433, 742.0871) | 5.77e-4 | 0.0732 | 438 |
| 12 | −4.00e-6 | 14.249922893434432 | 17.393037594566525 | 18.964588654095806 | 0.6363114904077907 | (−831.7965, 842.4091) | 7.05e-4 | 0.0663 | 109 |

primary 候选数随 N 并不单调，因为各 N 的窗口大小和块集合不同；特别是 N12 只算了 (0,x) 的 L ≤ 3。这个数不是物理量。

---

## 13. 全部可调参数清单

下表按"是否改变数值结果"分为四类：

- **物理**：定义了模型或对称扇区本身，改变后就是另一个计算。
- **精度**：改变数值误差的量级，在门槛内不影响结论。
- **窗口/覆盖**：决定算到多高的能量、哪些态参与后续分析，会改变 KK/OPE 的覆盖范围和分类状态。
- **性能**：只影响速度和内存，结果逐位相同或差在舍入误差级（列分块作用与逐向量作用之间的差 ≤ 1e-13 量级）。

| TOML 段.键 / 位置 | 默认 | 生产值 | 类别 | 说明 |
|---|---|---|---|---|
| run.N | — | 5–12 | 物理 | 每味的轨道数 |
| run.g | — | 见 §4 | 物理 | 配对耦合 |
| 赝势（代码常数） | V₀ = 1 | V₀ = 1 | 物理 | H_den 与 H_pair 都只用 V₀（`build_terms`），配置里不可改 |
| C₂ 段间密度系数 | ∓½（N 奇/偶） | 同左 | 物理 | 相位约定，`so5_c2_density_phase.jl` |
| 段自旋范围（代码常数） | {0, 1, 2} | 同左 | 物理 | `segment_setup` 中的 `s_rng` |
| spectrum.lmax | 2 | 3 | 物理键 | 冻结键；更高的 L 通过显式块列表加入 |
| spectrum.blocks | 全部 (a≤b)×L0..lmax | 见 §12 | 窗口 | |
| spectrum.exchange | true | true | 物理 | 对角块是否分 X 求解 |
| spectrum.parity | both | both | 窗口 | X 扇区选择 |
| spectrum.nev / block_nev / parity_nev | 12 / — / — | 见 §12 | 窗口 | |
| spectrum.tol | 1e-10 | 1e-10 | 精度 | Lanczos tol |
| Lanczos maxiter（代码常数） | 500 | 500 | 精度 | |
| Krylov 维数规则（代码常数） | §3.1 | 同左 | 精度 | |
| 稠密对角化阈值（代码常数） | n ≤ 400 | 同左 | 精度 | |
| 随机种子（代码常数） | §3.1 | 同左 | 精度 | 换种子后结果在门槛内一致 |
| spectrum.extend | false | true | 窗口 | 允许 deflation 扩窗 |
| coverage Δ_cut / k_max | 命令行参数 / 3000 | 6.0 / 400 | 窗口 | `coverage_run.jl` |
| coverage 增长规则（代码常数） | ×1.6，至少 +8 | 同左 | 窗口 | |
| deflation σ（代码常数） | 10·max\|E\| + 100 | 同左 | 精度 | |
| polish window / trigger（代码常数） | 1e-3 / 1e-7（谱块用 1e-6） | 同左 | 精度 | |
| resolve_c2 簇容差（代码常数） | 1e-7 | 同左 | 精度 | |
| GATE（代码常数） | §3.4 | 同左 | 验收 | 刻意写成常数，不作为可调参数 |
| tune.start / bounds / maxpoints / ftol / xtol / exchange | §4 | 默认 | 物理（决定 g） | |
| tune 连续性重叠 / 能量一致（代码常数） | 0.95 / 1e-7 | 同左 | 验收 | |
| tune 每点窗口 k 与 tol（代码常数） | 8、12、24 / 1e-9 | 同左 | 精度 | |
| basis.segment_checkpoint | ""（新建） | 见 §12 | 规范 | 只改变多重态规范，物理量不变 |
| basis.ph_half | auto（N ≥ 10） | auto | 规范 | 同上 |
| targets.initial_nev / max_nev | 12 / 100 | 见 §6 | 窗口 | |
| targets.guard | 1e-5 | 1e-5 | 窗口 | 前沿判据，也决定 KK 守护源 |
| targets.source_delta_max | 无 | 6.2 | 窗口 | target 覆盖的 Δ 上限 |
| targets.target_growth | fresh | fresh | 性能/精度 | 与 deflate 模式在门槛内等价 |
| targets.first_k | estimate | estimate | 性能 | |
| targets.independent_check | true（complement） | true | 验收 | 另有 fresh、none 两种取值 |
| complement nextra / 边界（代码常数） | 2 / −1e-7 | 同左 | 验收 | |
| targets.target_parity | both | both | 窗口 | |
| kk.thresholds | [0.05, 0.1, 0.25, 0.5] | 默认 | 判定 | K² 的保留阈值 |
| kk.report_threshold | 0.25 | 0.25 | 判定 | 写入 physics_primaries 与 OPE 投影基 |
| kk.pairs / kk.lmax | 全部 / source_lmax | 默认 | 窗口 | |
| kk.legacy_calibration | 无 | 无 | 回归 | 可选的冻结系数核对 |
| fit rtol（代码常数） | 1e-11 | 同左 | 精度 | 真空 Gram 零空间截断 |
| energy_atol（代码常数） | max(1e-8, 10(r_S + r_T)) | 同左 | 判定 | 降算符掩码与守护判据 |
| C₂ 保持检验（代码常数） | 1e-6 · ‖M‖ | 同左 | 验收 | |
| ope.edges | [[0,0,0], [2,0,2]] | 默认 | 窗口 | |
| ope.half / ope.threshold / ope.reference | true / 0.25 / 无 | 默认 | 窗口/判定 | |
| half 窗口 k（代码常数） | 6、10、16、24 | 同左 | 窗口 | |
| ope3 opts | §9 | §9 | 窗口/判定 | |
| parity vacuum_raw | 从 (0,0) L0 读取 | 读取 | 约定 | |
| threads.native / action / workers / tile / build_blas / solver_blas / native_dim_max | 8 / nthreads / nthreads / 64 / 16 / 16 / 2e7 | 默认 | 性能 | |
| spectrum.residency / concurrency / post_bytes / async_io | auto / 1 / 2³¹ / true | all（N12 为 pair） | 性能 | |
| kk.cache / kk_chunk / ope3 image_bytes | — | 见上文 | 性能 | |

---

## 14. 已知限制与需要读者注意的地方

1. **有限尺寸匹配**：g(N) 用 Δ_T = 3 匹配定出，Δ 以 Δ_J = 2 定标。两者都没有做 1/N 修正。所有 OPE 数值都是有限 N 的原始估计，代码自身也这样声明。
2. **N12 覆盖不完整**：N12 只算了 (0,x) 块的 L ≤ 3，KK 源只到 L3。target L4 由 3889 补齐，(0,0) L3 的守护源已有，但 C₂ = 14 通道没有守护源。N12 不含 (1,1)、(1,2)、(2,2) 块的 KK。
3. **N11、N12 的段基来源**：这两个 N 使用早期代码构建的冻结段基：N11 来自 Zhou v0.0.3（作业 2946 的检查点），N12 来自 Zhou v0.0.5（SHA `470e0d74…`）。复现时必须使用同一份基文件才能逐位比对本征向量；只比较物理量时可以重新构建。冻结段基是否与当前代码新建的段基等价（2026-11-02 核对）：
   - **N12：已直接确认。** v0.1.17 验证时，用当前代码新建的段基与这份冻结段基逐项比较：扇区表、角动量范围、组态完全相同，多重态子空间相同（‖UᵀU−I‖ ≤ 1.3e-12，‖B−AU‖ ≤ 4.4e-12），L₊ 像以同一变换对应（≤ 2.9e-11），见 Tcc `RESULTS.md` “段内粒子–空穴半量构建”一节。
   - **N11：已直接确认（2026-11-02，作业 6172）。** 从 NAS 取回这份冻结段基（SHA `1c502da9…`，与 Job 2946 日志一致），用生产代码 `code_v027/test/t13_ph.jl` 的 projectors 模式与当前代码新建的段基比较：扇区表、角动量范围、指针、组态完全相同；两份基都正交归一（3.1e-14）；多重态子空间相同（‖UᵀU−I‖ = 3.1e-14，‖B−AU‖ = 1.4e-12）；L₊ 像以同一变换对应（8.6e-12）。此外，构建它的代码参数与当前代码相同，所用 FuzzifiED 的 `seg_space.jl` 也相同。
4. **g 的来源版本**：各 N 的 g 来自不同版本的 tune 实现（v0.1.13–v0.1.15，以及 Zhou v0.0.3、v0.0.5）。算法与 §4 相同，是逐字移植的；但这些 g 值是在生产 run 之外选定的，生产 run 中直接写入数值。
5. **数据目录**：ope3 的 N5–10 生产结果在 `results/ope3_20261016`；同名目录 `results/ope3_20261012/N5–10` 指向旧 run，不要混用。
6. **完全复现的条件**：随机种子固定；KrylovKit 的结果还取决于 BLAS 实现和线程数，在 tol = 1e-10 下差异只出现在舍入误差级，旧版已有 A/B 对照（README v0.2.0 一节）。要求逐位复现时，需要相同的 Julia、BLAS、线程数和段基。
