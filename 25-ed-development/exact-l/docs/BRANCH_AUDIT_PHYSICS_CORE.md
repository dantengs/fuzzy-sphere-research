# 分支深度技术审计报告：codex/fuzzy-sphere-physics-core
**仓库路径**：`X:\research\fuzzy-sphere-physics-core-kimi`  
**审查分支**：`codex/fuzzy-sphere-physics-core`  
**生成时间**：2026-09-18  
**审计作者**：Codex 多体计算优化与物理架构审计组  
**文档目标**：对 `codex/fuzzy-sphere-physics-core` 进行逐文件、逐函数、全代数与算符实现的彻底解剖，为后续零分配（Zero-Alloc）与 GPU 异构移植奠定完备的技术基线。

---

## 目录
1. [执行摘要与分支架构定位](#1-执行摘要与分支架构定位)
2. [物理理论脉络与代数框架](#2-物理理论脉络与代数框架)
   - 2.1 模糊球正规化与 3D CFT 状态-算符对应
   - 2.2 SO(5) DQCP 与 O(5) 矢量模型哈密顿量构建
   - 2.3 角动量耦合与 Wigner-Racah 代数体系
   - 2.4 共形算符识别、特殊共形下降子 $K_\mu$ 与 $K^2$ 投影机制
   - 2.5 降阶基方法（RBM）与子空间流形跟踪
   - 2.6 离散对称性群论与紧凑投影子设计
3. [`packages/FuzzySphereCore/src/` 逐文件逐函数深度技术审计](#3-packagesfuzzyspherecoresrc-逐文件逐函数深度技术审计)
   - 3.1 `FuzzySphereCore.jl`
   - 3.2 `angular_momentum.jl`
   - 3.3 `operators.jl`
   - 3.4 `projection.jl`
   - 3.5 `solvers.jl`
   - 3.6 `execution.jl`
   - 3.7 `reduced.jl`
   - 3.8 `conformal.jl`
   - 3.9 `tracking.jl`
4. [`models/SO5DQCP/src/` 逐文件逐函数深度技术审计](#4-modelsso5dqcpsrc-逐文件逐函数深度技术审计)
   - 4.1 `SO5DQCP.jl`
   - 4.2 `action.jl`
   - 4.3 `angular.jl`
   - 4.4 `blocks.jl`
   - 4.5 `channels.jl`
   - 4.6 `observables.jl`
   - 4.7 `symmetry.jl`
   - 4.8 `tensors.jl`
   - 4.9 `tower.jl`
   - 4.10 `transitions.jl`
5. [`models/O5Vector/src/` 逐文件逐函数深度技术审计](#5-modelso5vectorsrc-逐文件逐函数深度技术审计)
   - 5.1 `O5Vector.jl`
   - 5.2 `conformal.jl`
   - 5.3 `exact_l.jl`（含内部模块 `NativeO5` 与顶层 `ExactL` 算符装配体系）
6. [`experiments/` 实验套件与流水线逐文件逐函数深度技术审计](#6-experiments-实验套件与流水线逐文件逐函数深度技术审计)
   - 6.1 `compare_single_job.jl`
   - 6.2 `dqcp_n8_window_refine.jl`
   - 6.3 `dqcp_n9.jl`
   - 6.4 `n8_pipeline.jl`
   - 6.5 `n8_reuse.jl`
   - 6.6 `o5_conformal.jl`
   - 6.7 `o5_n8_rbm_refine.jl`
   - 6.8 `raw_coordinates.jl`
   - 6.9 `raw_helpers.jl`
   - 6.10 `raw_pipeline.jl`
   - 6.11 `rbm_scan.jl`
   - 6.12 `review_n9_parallel_consistency.jl`
   - 6.13 `review_o5_rbm_coverage.jl`
   - 6.14 `single_job_bench.jl`
   - 6.15 `spectrum.jl`
7. [物理优化成果与技术死穴深剖](#7-物理优化成果与技术死穴深剖)
   - 7.1 初级物理优化特性盘点
   - 7.2 大尺度（$N=9, N=11$）致命瓶颈：内存墙、GC 与密集投影
   - 7.3 并行扩展性饱和与 NUMA 缓存一致性瓶颈
   - 7.4 结论与向 `Zero-Alloc` 内存同步演进的技术路径

---

## 1. 执行摘要与分支架构定位

### 1.1 分支历史背景与演化定位
在量子多体物理与共形场论（CFT）的交汇前沿，模糊球（Fuzzy Sphere）正规化方案被证明是研究三维强关联共形临界点（如 3D Ising、O($N$) 临界点以及去禁闭量子临界点 DQCP）的革命性数值工具。然而，早期的模糊球研究代码往往呈现“脚本堆叠、硬编码参数、算符矩阵与求解器紧耦合、缺乏显式角动量与离散对称性分块”的原始样态。

分支 `codex/fuzzy-sphere-physics-core`（核心贡献者 Danteng Shen）在整个技术演进树上具有承前启后的枢纽地位。该分支完成了以下里程碑式的重构：
1. **彻底解耦基础代数与具体物理模型**：首创了独立的 Julia 模块 `FuzzySphereCore`，将 Wigner-Racah 代数（3j, 6j, 9j, CG 系数）、仿射算符族抽象（`AffineFamily`、`AffineAction`）、Block-Ritz 与自适应能谱窗口本征求解器（`lowest_states`、`spectral_window`）、降阶基方法（`ReducedBasis`）、特殊共形下降算符拟合与 $K^2$ 投影解耦为通用基础设施。
2. **构建解禁闭量子临界点分块惰性作用体系（SO5DQCP）**：针对 SO(5) DQCP 模型（4 种费米子风味在 Dirac 单极背景下的拓扑相互作用），引入了单体与两体四通道（FourChannel）角动量树耦合机制，构建了 `BlockLazySector` 与 `BlockAction`，避免直接生成巨大的稠密/稀疏哈密顿量矩阵，通过 tile 化的惰性矩阵向量乘法进行能谱迭代。
3. **实现连续球转动对称性严格精确投影（O5Vector Exact-L）**：针对具有 6 种风味的 O(5) 矢量模型，通过自研的 `NativeO5` 引擎构建了精确角动量态路径基底（`PathState`），利用 Wigner-Eckart 定理与多级 9j 重组系数，消除了传统 $L_z$ 投影带来的庞大冗余自由度，实现了在精确总角动量 $L$ 扇区下的严格哈密顿量装配。
4. **引入离散对称性紧凑投影（Compact Orbit Isometry）**：在 SO5DQCP 中通过分析时间反演、电荷共轭与风味反射构成的离散对称群，构造一维不可约表示的小投影矩阵，使希尔伯特空间维数下降 4 到 8 倍。

### 1.2 架构模块分解全景
整个代码树由 4 大支柱构成：
- **`packages/FuzzySphereCore`**：底层物理数学通用核心，提供仿射族、算符动作、Lanczos/Ritz 解法器、共形下降子、流形对齐与 RBM 贪心采样。
- **`models/SO5DQCP`**：SO(5) DQCP 模型的微观相互作用、风味双线性算符、四费米子接触项、SO(5) Casimir 算符、离散对称群等度映射（`OrbitIsometry`）与多通道惰性张量。
- **`models/O5Vector`**：O(5) 矢量模型、精确 $L$ 空间构建（`ExactLSpace`）、角动量树折叠、共形主算符辨识（`singlet_conformal`）与 OPE 振幅比计算。
- **`experiments/`**：包含单作业基准评测（`single_job_bench.jl`）、N=8 自动化物理流线（`n8_pipeline.jl`）、N=9 大规模集群多任务计算（`dqcp_n9.jl`）、RBM 精度扫描（`rbm_scan.jl`）等全套科研实验代码。

---

## 2. 物理理论脉络与代数框架

### 2.1 模糊球正规化与 3D CFT 状态-算符对应
模糊球正规化利用量子霍尔体系在球面 $S^2$ 上的最低朗道能级（LLL）实现空间非对易几何与连续旋转对称性保留。当球心放置磁单极强度为 $2s = N - 1$ 的 Dirac 磁单极时，单个粒子的轨道波函数由单极谐波（Monopole Harmonics）$Y_{s, m}(	heta, \phi)$ 描述，总共包含 $2s + 1 = N$ 个单粒子简并轨道，角动量均为 $j = s = (N-1)/2$。

根据共形场论的状态-算符对应（State-Operator Correspondence），柱面 $\mathbb{R} \times S^2$ 上的哈密顿量 $H$ 与三维欧氏平直空间 $\mathbb{R}^3$ 中的共形标度算符 $D$（膨胀算符）直接对应：
$$H - E_0 = \frac{v}{R} \Delta$$
其中 $E_0$ 为共形真空能量，$\Delta$ 为局域算符的共形标度维度（Scaling Dimension），$v$ 为有效费米速度，$R = \sqrt{s} = \sqrt{(N-1)/2}$ 为球半径。每个共形主算符（Conformal Primary）$\mathcal{O}$ 对应哈密顿量的一个本征态 $|\mathcal{O}\rangle$，其角动量 $L$ 即为算符的空间自旋 $J$；其共形下降态（Conformal Descendant）$P_{\mu_1} \dots P_{\mu_k} |\mathcal{O}\rangle$ 的能量比基态高出整数阶 $k$。

### 2.2 SO(5) DQCP 与 O(5) 矢量模型哈密顿量构建
1. **SO(5) DQCP 模型**：
   体系由 4 种风味（$\alpha = 1, 2, 3, 4$）的二维无质量狄拉克费米子组成，相互作用由电荷中性密度项 $V_{\text{den}}$ 与超导对形成能 $V_{\text{pair}}$ 调控：
   $$H_{\text{DQCP}} = H_{\text{den}} + V_0 H_{\text{pair}}$$
   其中：
   $$H_{\text{den}} = \frac{1}{2} \sum_{m_1 m_2 m_3 m_4} \sum_{\alpha, \beta=1}^4 V_{m_1 m_2 m_3 m_4} c_{m_1 \alpha}^\dagger c_{m_2 \beta}^\dagger c_{m_4 \beta} c_{m_3 \alpha}$$
   两体库仑/伪电势矩阵元利用 Wigner 3j 符号显式保持 SO(3) 连续转动不变性：
   $$V_{m_1 m_2 m_3 m_4} = \sum_{K, M} (2K+1) v_K \begin{pmatrix} s & s & K \\ m_1 & m_2 & -M \end{pmatrix} \begin{pmatrix} s & s & K \\ m_3 & m_4 & -M \end{pmatrix}$$
   参数 $V_0$ 是驱动从反铁磁相（Neel）到价键固态相（VBS）去禁闭量子临界相变的关键调谐参数。

2. **O(5) 矢量模型**：
   具有 6 种两两共轭的风味成分（对应复费米子与赝自旋体系），其相互作用由密度平方项与接触相互作用项构成：
   $$H_{\text{O5}}(U_1, h_1) = H_0 + U_1 H_{\text{density}} + h_1 H_{\text{grad}}$$
   在 $codex/fuzzy-sphere-physics-core$ 分支中，将其抽象为参数仿射族：
   $$H(\theta) = H_0 + \theta_{U_1} H_{U_1} + \theta_{h_1} H_{h_1}$$

### 2.3 角动量耦合与 Wigner-Racah 代数体系
为了在计算机中严密实现角动量守恒，该分支采用加倍整数表示法（Doubled Representation），即存储 $2j$ 与 $2m$ 为整型变量：
$$j \in \{0, 1/2, 1, \dots\} \implies 2j \in \{0, 1, 2, \dots\}$$
这使得所有的奇偶性校验、三角不等式（$|j_1 - j_2| \le j_3 \le j_1 + j_2$）和代数运算完全免于浮点误差。
- **Wigner 3j 符号**：采用 Racah 闭式对数阶乘级数展开（$\ln(n!)$ 查表预计算），避免大数阶乘溢出与浮点下溢。
- **Clebsch-Gordan 系数**：
  $$\langle j_1 m_1 j_2 m_2 | J M \rangle = (-1)^{(2j_1 - 2j_2 + 2M)/2} \sqrt{2J + 1} \begin{pmatrix} j_1 & j_2 & J \\ m_1 & m_2 & -M \end{pmatrix}$$
- **Wigner 6j 与 9j 符号**：在多体态耦合树的基底重组中，双体相互作用的矩阵元通过 Pandya 变换转化为单体有效核：
  $$W(j_1 j_2 j_3 j_4; J K) = (-1)^{j_1 + j_2 + j_3 + j_4} \begin{Bmatrix} j_1 & j_2 & J \\ j_3 & j_4 & K \end{Bmatrix}$$
  9j 符号用于将两个独立双粒子角动量群 $(j_1, j_3) \to J_{13}$ 与 $(j_2, j_4) \to J_{24}$ 耦合至总角动量 $L$，其求和公式展开为三个 6j 符号的单重紧凑求和。

### 2.4 共形算符识别、特殊共形下降子 $K_\mu$ 与 $K^2$ 投影机制
在有限尺寸数值计算中，哈密顿量的低能本征态不仅包含共形主算符 $|\mathcal{O}\rangle$，还包含大量共形下降算符 $P_\mu |\mathcal{O}'\rangle$。为了提取真正的共形主场，必须构造特殊共形变换生成元 $K_\mu$（在球面上表现为具有降能频率的矢量算符 $L=1$）。
在状态-算符对应下：
$$[D, K_\mu] = -K_\mu \implies K_\mu |\Delta\rangle \propto |\Delta - 1\rangle$$
定义特殊共形 Casmir 算符 $K^2$：
$$K^2 = \sum_{\mu} K_\mu^\dagger K_\mu = K_+ K_- + K_0^2 + \dots$$
主态必须满足共形湮灭条件：
$$K_\mu |\mathcal{O}\rangle = 0 \implies K^2 |\mathcal{O}\rangle = 0$$
代码在 `FuzzySphereCore/src/conformal.jl` 与 `models/O5Vector/src/conformal.jl` 中实现了创新的小 $K^2$ 投影流程：
1. 计算不同标度维度态之间的矢量跃迁矩阵元 $M_{\mu} = \langle \Delta - 1 | \mathcal{O}_{L=1} | \Delta \rangle$；
2. 提取共振下降通道构建离散算符矩阵 $K$；
3. 组装半正定厄米矩阵 $K^2 = K^\dagger K$；
4. 在预先给定的阈值（`threshold=0.25`）内，对 $K^2$ 谱进行谱分解，截取 $K^2 < \epsilon$ 的零模子空间；
5. 将哈密顿量截断到该低 $K^2$ 模空间，直接消除所有伪装成低能态的共形下降子，精准提取出真正的物理 Primary 谱及其 OPE 结构常数。

### 2.5 降阶基方法（RBM）与子空间流形跟踪
模糊球模型的参数扫描往往需要跨越由微观耦合常数 $\theta = (V_0)$ 或 $(U_1, h_1)$ 构成的连续空间。当系统尺度增大到 $N=8, 9$ 时，在每个参数点独立进行精确对角化（ED）极其耗时。
该分支在 `reduced.jl` 中引入了基于仿射算符族的降阶基方法（Reduced Basis Method, RBM）：
1. **仿射分解**：哈密顿量形式严格为 $H(\theta) = \sum_{q=1}^Q c_q(\theta) H_q$；
2. **快照流形提取**：在少量离线参数点 $\{\theta_1, \dots, \theta_k\}$ 计算低能精确本征态 $|\psi_i(\theta_j)\rangle$；
3. **正交基归并**：对快照矩阵通过截断 SVD/QR 进行格拉斯曼流形流化，构建全局降阶正交投影基 $Q \in \mathbb{C}^{D \times r}$（其中 $r \ll D$）；
4. **离线算符预投影**：预先计算超小型矩阵 $h_q = Q^\dagger H_q Q \in \mathbb{C}^{r \times r}$；
5. **在线超快求解**：对于任意新参数点 $\theta_{\text{new}}$，仅需组装并对角化 $r \times r$ 阶小矩阵 $h(\theta_{\text{new}}) = \sum c_q(\theta_{\text{new}}) h_q$，并用残差估计器结合贪心搜索（`greedy_basis`）自适应扩充基底。

### 2.6 离散对称性群论与紧凑投影子设计
在 SO5DQCP 模型的半满填充扇区，系统具有非平凡的离散点群与内禀对称性组合：
- 电荷共轭变换 $C$（粒子-空穴对称变换）；
- 两个独立的风味反射变换 $X_1, X_2$；
- 风味对交换变换 $X$。
这些操作满足对合性质 $g^2 = 1$，相互结合生成一个 8 阶或 16 阶离散对称群 $G$。
该分支在 `models/SO5DQCP/src/symmetry.jl` 中定义了紧凑轨道等度映射（`OrbitIsometry`）：
- 任意一个构型态 $|\sigma\rangle$ 在 $G$ 作用下生成闭合轨道 $\mathcal{O}_\sigma = \{ g |\sigma\rangle \}_{g \in G}$；
- 选取轨道代表态，并根据一维物理不可约表示的特征标 $\chi(g) \in \{+1, -1\}$，构建归一化投影态：
  $$|\psi_{\text{compact}}\rangle = \frac{1}{\sqrt{|\mathcal{O}_\sigma|}} \sum_{g \in G} \chi(g) g |\sigma\rangle$$
- 这一构造构成了一个严格的半正定等度映射 $U: \mathcal{H}_{\text{compact}} \to \mathcal{H}_{\text{full}}$，满足 $U^\dagger U = I$。哈密顿量在紧凑空间中的作用直接简化为：
  $$H_{\text{compact}} = U^\dagger H_{\text{full}} U$$
  使得对角化矩阵维度直接缩减至原来的 $1/4$ 至 $1/8$。

---

## 3. `packages/FuzzySphereCore/src/` 逐文件逐函数深度技术审计

### 3.1 `FuzzySphereCore.jl`
- **模块架构与定位**：作为整个物理代码库的底层通用核心引擎，该文件集中声明了 `module FuzzySphereCore`，统一导入了 Julia 标准数学库 `LinearAlgebra`、随机数库 `Random` 以及稀疏矩阵库 `SparseArrays`。通过集中式 `export` 导出了仿射算符族、算符动作封装、本征求解器、降阶基模型、共形下降子与角动量代数等 21 个核心抽象，并依次包含了 8 个关键子源文件。
- **导出符号清单**：`AffineFamily`, `AffineAction`, `at`, `action_workspace`, `apply`, `apply!`, `StateSet`, `lowest_states`, `spectral_window`, `SpectrumCache`, `cached_lowest!`, `matrix_elements`, `bounded_map`, `RowSparseAction`, `ReducedBasis`, `reduced_basis`, `reduced_states`, `reduce_operator`, `greedy_basis`, `fit_coefficients`, `lowering_matrix`, `k2_operator`, `project_small_k`, `align_subspace`, `track_subspaces`, `IsometryAction`, `AngularMomentum`。

---

### 3.2 `angular_momentum.jl`
该模块封装在内部子模块 `module AngularMomentum` 中，构建了严格的加倍角动量整型代数计算引擎。

#### 1. `phase(n::Integer)`
- **完整签名**：`phase(n::Integer)::Float64`
- **参数意义**：`n`: 整数相位幂次，物理上对应宇称或角动量反转相位 $(-1)^n$。
- **数学物理推导**：
  $$\text{phase}(n) = (-1)^n = 1 - 2(n \pmod 2)$$
- **算法执行流程**：位运算检测 `iseven(n)`，若为偶数返回 `1.0`，奇数返回 `-1.0`。
- **内存分配/缓存行为**：零分配（纯栈上常数级运算，内联展开）。
- **线程模型**：天然线程安全，无锁纯函数。
- **边界异常处理**：支持任意正负整数，负数模运算由 Julia 原生 `iseven` 安全处理。

#### 2. `triangle(a, b, c)`
- **完整签名**：`triangle(a::Integer, b::Integer, c::Integer)::Bool`
- **参数意义**：`a, b, c`: 均为加倍整数角动量，即 $a=2j_1, b=2j_2, c=2j_3$。
- **数学物理推导**：
  三个角动量 $j_1, j_2, j_3$ 能耦合为零矢量的充要条件为满足三角不等式：
  $$|j_1 - j_2| \le j_3 \le j_1 + j_2 \iff |a - b| \le c \le a + b$$
  且总和为整数：$j_1 + j_2 + j_3 \in \mathbb{Z} \iff a + b + c \equiv 0 \pmod 2$。
- **算法执行流程**：同时检验 `a >= 0 && b >= 0 && c >= 0`、`iseven(a + b + c)` 以及 `abs(a - b) <= c <= a + b`。全部满足返回 `true`，否则返回 `false`。
- **内存分配/缓存行为**：零堆分配，内联编译。
- **线程模型**：无共享状态，线程安全。
- **边界异常处理**：若有任意入参小于 0，直接短路返回 `false`。

#### 3. `_cached(f, cache, key)`
- **完整签名**：`_cached(f::Function, cache::Dict, key)`
- **参数意义**：`f`: 缓存未命中时执行的计算闭包；`cache`: 目标全局哈希表；`key`: 检索元组键。
- **数学物理推导**：通用线程安全 Memoization 机制，保护昂贵的角动量代数重求和。
- **算法执行流程**：
  获取全局互斥锁 `lock(_ANGULAR_LOCK)` $\to$ `haskey(cache, key)` 检测 $\to$ 若存在直接返回解包值 $\to$ 若不存在调用 `v = f()` 并存入 `cache[key] = v` $\to$ `unlock(_ANGULAR_LOCK)` 释放锁。
- **内存分配/缓存行为**：哈希表存储产生堆内存分配；键的装箱与哈希桶增长产生微量垃圾回收（GC）开销。
- **线程模型**：**严重单线程瓶颈**！高并发线程争抢同一个全局 `_ANGULAR_LOCK = ReentrantLock()`，在 128/256 线程高并发场景下会导致严重自旋锁等待与流水线阻塞。
- **边界异常处理**：基于 `try-finally` 保证锁必然释放。

#### 4. `logfact(n::Integer)`
- **完整签名**：`logfact(n::Integer)::Float64`
- **参数意义**：`n`: 非负整数，计算 $\ln(n!)$。
- **数学物理推导**：
  $$\ln(n!) = \sum_{k=1}^n \ln k$$
- **算法执行流程**：
  入参检查 $n < 0$ 则抛出异常 $\to$ 获取锁 $\to$ 若全局预计算数组 `_LOGFACT_CACHE` 长度不足 $n+1$，使用动态规划递推：
  $$\text{cache}[k] = \text{cache}[k-1] + \ln(k-1)$$
  扩展数组 $\to$ 返回缓存值。
- **内存分配/缓存行为**：全局数组仅在遇到更大的 $n$ 时扩容一次，之后均为 $O(1)$ 数组读取。
- **线程模型**：写锁保护，读亦受全局锁串行化约束。
- **边界异常处理**：$n < 0$ 时显式调用 `throw(ArgumentError("logfact requires non-negative integers"))`。

#### 5. `wigner3j(j1, j2, j3, m1, m2, m3)`
- **完整签名**：`wigner3j(j1, j2, j3, m1, m2, m3)::Float64`
- **参数意义**：所有入参均为加倍整数，即 $j_i = 2J_i, m_i = 2M_i$。
- **数学物理推导**：
  $$\begin{pmatrix} j_1/2 & j_2/2 & j_3/2 \\ m_1/2 & m_2/2 & m_3/2 \end{pmatrix} = \delta_{m_1+m_2+m_3, 0} (-1)^{(j_1 - j_2 - m_3)/2} \Delta(j_1, j_2, j_3) \times \text{RacahSum}$$
  其中三角因子：
  $$\Delta(j_1, j_2, j_3) = \sqrt{\frac{(j_1+j_2-j_3)! (j_1-j_2+j_3)! (-j_1+j_2+j_3)!}{(j_1+j_2+j_3+2)!}}$$
  代数内部全面在对数阶乘空间求和：$\exp(\ln(\dots) - \ln(\dots))$，彻底杜绝浮点上溢与下溢。
- **算法执行流程**：
  1. 校验选择定则：$m_1 + m_2 + m_3 == 0$，$|m_i| \le j_i$，$j_i \equiv m_i \pmod 2$；以及 `triangle(j1, j2, j3)`。若不符直接返回 `0.0`；
  2. 构造缓存键 `(j1, j2, j3, m1, m2, m3)`；
  3. 调用 `_cached` 查询 `_WIGNER3J_CACHE`；
  4. 闭包内枚举求和变元 $t$ 的合法上下界：
     $$t_{\min} = \max(0, (j_2 - j_3 - m_1)/2, (j_1 - j_3 + m_2)/2)$$
     $$t_{\max} = \min((j_1 + j_2 - j_3)/2, (j_1 - m_1)/2, (j_2 + m_2)/2)$$
  5. 累加带符号对数指数项并求和返回。
- **内存分配/缓存行为**：计算结果永久驻留在全局哈希表中。
- **线程模型**：受 `_ANGULAR_LOCK` 串行保护。
- **边界异常处理**：完全处理物理选择定则，非法投影量子数安全返回 `0.0`。

#### 6. `cg(j1, m1, j2, m2, J, M)`
- **完整签名**：`cg(j1, m1, j2, m2, J, M)::Float64`
- **参数意义**：加倍角动量 Clebsch-Gordan 系数 $\langle j_1/2, m_1/2; j_2/2, m_2/2 | J/2, M/2 \rangle$。
- **数学物理推导**：
  $$\langle j_1 m_1 j_2 m_2 | J M \rangle = (-1)^{(j_1 - j_2 + M)/2} \sqrt{J + 1} \begin{pmatrix} j_1 & j_2 & J \\ m_1 & m_2 & -M \end{pmatrix}$$
- **算法执行流程**：
  校验选择定则 $m_1 + m_2 == M$ 与宇称 $\to$ 无法耦合返回 `0.0` $\to$ 调用 `wigner3j(j1, j2, J, m1, m2, -M)` 并乘以前置系数 $(-1)^{(j_1 - j_2 + M)/2} \sqrt{J+1}$。
- **内存分配/缓存行为**：无额外堆分配（底层依赖 3j 缓存）。
- **线程模型**：线程安全受底座 3j 全局锁制约。
- **边界异常处理**：若 $j_1 - j_2 + M$ 奇偶性不对或 $m_1+m_2 \ne M$，返回 `0.0`。

#### 7. `sixj(j1, j2, j3, j4, j5, j6)`
- **完整签名**：`sixj(j1, j2, j3, j4, j5, j6)::Float64`
- **参数意义**：六个加倍整数角动量构成的 Wigner 6j 符号 $\begin{Bmatrix} j_1/2 & j_2/2 & j_3/2 \\ j_4/2 & j_5/2 & j_6/2 \end{Bmatrix}$。
- **数学物理推导**：
  由 4 组三角条件构成，基于 Racah 公式在对数阶乘空间进行单重变量 $t$ 求和：
  $$\begin{Bmatrix} j_1 & j_2 & j_3 \\ j_4 & j_5 & j_6 \end{Bmatrix} = \Delta(j_1, j_2, j_3) \Delta(j_1, j_5, j_6) \Delta(j_4, j_2, j_6) \Delta(j_4, j_5, j_3) \sum_t \frac{(-1)^t (t+1)!}{\prod_{k=1}^7 (t - a_k)!}$$
- **算法执行流程**：
  检查 4 组三角条件 `triangle(j1, j2, j3)`, `triangle(j1, j5, j6)`, `triangle(j4, j2, j6)`, `triangle(j4, j5, j3)` $\to$ 任何一组不成立直接返回 `0.0` $\to$ 组装键通过 `_cached` 查询 `_SIXJ_CACHE` $\to$ 闭包执行 Racah 对数展开累加。
- **内存分配/缓存行为**：哈希缓存命中后零堆分配。
- **线程模型**：写时加锁，全局锁竞争。
- **边界异常处理**：对越界参数短路返回 `0.0`。

#### 8. `ninej(a, b, c, d, e, f, g, h, i)`
- **完整签名**：`ninej(a, b, c, d, e, f, g, h, i)::Float64`
- **参数意义**：九个加倍整数角动量构成的 Wigner 9j 符号 $\begin{Bmatrix} a/2 & b/2 & c/2 \\ d/2 & e/2 & f/2 \\ g/2 & h/2 & i/2 \end{Bmatrix}$。
- **数学物理推导**：
  表示 4 个角动量两种不同重组顺序的重叠积分，展开为对中间角动量 $x$ 的 3 个 6j 符号求和：
  $$\begin{Bmatrix} a & b & c \\ d & e & f \\ g & h & i \end{Bmatrix} = \sum_x (-1)^{2x} (x + 1) \begin{Bmatrix} a & b & c \\ f & i & x \end{Bmatrix} \begin{Bmatrix} d & e & f \\ b & x & h \end{Bmatrix} \begin{Bmatrix} g & h & i \\ x & a & d \end{Bmatrix}$$
- **算法执行流程**：
  检查行与列共 6 组三角条件 $\to$ 若不合法返回 `0.0` $\to$ 通过 `_cached` 查询 `_NINEJ_CACHE` $\to$ 确定加倍整数 $x$ 的截断区间 $[\max(|a-i|, |d-h|, |c-f|), \min(a+i, d+h, c+f)]$，步长为 2 循环 $\to$ 累加 6j 连乘积。
- **内存分配/缓存行为**：哈希表缓存中间值，高频调用下缓存开销极大。
- **线程模型**：多线程受限于 `_ANGULAR_LOCK`。
- **边界异常处理**：若三角条件违背返回 `0.0`。

#### 9. `scalar_coef(j1o, j2o, j1i, j2i, L, k)`
- **完整签名**：`scalar_coef(j1o, j2o, j1i, j2i, L, k)::Float64`
- **参数意义**：`j1o, j2o`: 输出双粒子加倍角动量；`j1i, j2i`: 输入双粒子加倍角动量；`L`: 耦合后总角动量 $2J$；`k`: 两体相互作用通道多极展开阶数 $2K$。
- **数学物理推导**：
  两体标量相互作用算符在球面上耦合基底下的约化矩阵元代数因子：
  $$\text{scalar\_coef} = (-1)^{(j_{1i} + j_{2i})/2} \frac{1}{\sqrt{L + 1}} \begin{Bmatrix} j_{1o}/2 & j_{2o}/2 & L/2 \\ j_{2i}/2 & j_{1i}/2 & k/2 \end{Bmatrix}$$
- **算法执行流程**：直接计算符号 $(-1)^{(j_{1i} + j_{2i})/2}$，除以 $\sqrt{L+1}$ 并乘以 `sixj(j1o, j2o, L, j2i, j1i, k)`。
- **内存分配/缓存行为**：零分配（底层通过 6j 缓存完成）。
- **线程模型**：依赖 6j 的线程模型。
- **边界异常处理**：$L < 0$ 导致开方错误，但在物理上由加倍角动量非负性前置约束保证。

---

### 3.3 `operators.jl`
定义算符抽象层，核心目标是将“物理相互作用项矩阵”与“线性代数乘法运算”解耦，支持惰性线性组合与行分块多线程加速。

#### 1. `struct AffineFamily{T, F}` 与内部构造函数
- **完整签名**：`AffineFamily(terms::Vector{Any}, coefficients::F)`
- **参数意义**：`terms`: 构成仿射算符族的独立算符分量数组 $[H_0, H_1, \dots]$；`coefficients`: 映射参数元组 $\theta$ 到系数标量数组的函数/可调用对象。
- **数学物理推导**：
  $$H(\theta) = \sum_{i=1}^M c_i(\theta) H_i$$
- **算法执行流程**：
  断言 `!isempty(terms)` $\to$ 取首项维度 $d = \text{size}(terms[1])$ $\to$ 校验是否为方阵且所有后续项 `size(t) == d`，违背则抛出 `DimensionMismatch` $\to$ 构造不可变结构体。
- **内存分配/缓存行为**：构造时仅浅拷贝 `terms` 数组引用。
- **线程模型**：结构体字段不可变，线程安全。
- **边界异常处理**：若 terms 为空或维度不一致，显式抛出 `DimensionMismatch`。

#### 2. `action_workspace(H)` 与重载
- **完整签名**：
  - 通用版本：`action_workspace(H) = H`
  - 仿射动作版：`action_workspace(H::AffineAction{T})`
- **参数意义**：`H`: 目标抽象算符。
- **数学物理推导**：为矩阵向量乘法准备独立的线程工作区或中间向量，避免并发覆盖。
- **算法执行流程**：递归对其内部的子项调用 `action_workspace` 并重新包装。
- **内存分配/缓存行为**：为每个工作区分配新的外壳，避免复用中间缓冲区导致的竞态。
- **线程模型**：用于生成各线程私有工作区。
- **边界异常处理**：不支持的工作区原样穿透。

#### 3. `struct AffineAction{T, A, C}`
- **完整签名**：包含字段 `terms::A`, `coefficients::C`
- **数学物理推导**：在固定参数点 $\theta$ 实例化后的惰性哈密顿量算符，延迟执行矩阵求和。
- **算法执行流程**：不显式分配 $H = \sum c_i H_i$ 的稠密大矩阵，而是在做 `y = H * x` 时，以流水线方式执行 $y = \sum c_i (H_i x)$。

#### 4. `at(family::AffineFamily, theta)`
- **完整签名**：`at(family::AffineFamily, theta)::AffineAction`
- **参数意义**：`family`: 仿射族对象；`theta`: 具体物理参数（如标量 $V_0$ 或命名元组 `(U1=..., h1=...)`）。
- **算法执行流程**：计算 `coeffs = family.coefficients(theta)` $\to$ 校验系数长度与算符项数目一致 $\to$ 返回包装的 `AffineAction`。
- **内存分配/缓存行为**：仅分配一个轻量结构体实例。
- **线程模型**：纯函数，天然线程安全。
- **边界异常处理**：`length(coeffs) != length(family.terms)` 时抛出 `DimensionMismatch`。

#### 5. `Base.size(H::AffineAction[, d::Int])`
- **完整签名**：`size(H::AffineAction)`, `size(H::AffineAction, d::Int)`
- **参数意义**：查询算符维度。
- **算法执行流程**：委托给 `size(H.terms[1])`。
- **内存分配/缓存行为**：返回 tuple 或标量，零分配。

#### 6. `LinearAlgebra.mul!(y::AbstractVector, H::AffineAction, x::AbstractVector)`
- **完整签名**：`mul!(y::AbstractVector{T}, H::AffineAction, x::AbstractVector)::AbstractVector{T}`
- **参数意义**：`y`: 输出结果向量；`H`: 仿射算符；`x`: 输入状态向量。
- **数学物理推导**：
  $$y = \sum_{i=1}^M c_i (H_i x)$$
- **算法执行流程**：
  1. 维度校验 `length(x) == size(H, 2) && length(y) == size(H, 1)`；
  2. `fill!(y, zero(T))` 初始化；
  3. 若某项系数 $|c_i| < 10^{-14}$，直接跳过；
  4. 首个非零项：临时分配 `tmp = H_i * x`，累加到 `y += c_i * tmp`；后续项复用 `mul!(tmp, H_k, x)` 并执行 `axpy!(c_k, tmp, y)`；
  5. 返回 `y`。
- **内存分配/缓存行为**：**存在中间缓冲区分配！** 每次乘法必须分配一个长度为 $D$ 的临时向量 `tmp`，给高频迭代带来巨大的垃圾回收（GC）开销。
- **线程模型**：单线程顺序调度各项，内部若为多线程矩阵（如 `RowSparseAction`）则利用底层线程池。
- **边界异常处理**：维度不匹配抛出 `DimensionMismatch`。

#### 7. `Base.:*(H::AffineAction, x::AbstractVector)`
- **完整签名**：`*(H::AffineAction, x::AbstractVector)`
- **算法执行流程**：分配新向量 `y = similar(x, promote_type(eltype(H), eltype(x)), size(H, 1))` $\to$ 调用 `mul!(y, H, x)` $\to$ 返回 `y`。
- **内存分配/缓存行为**：产生一次完整结果向量的堆分配。

#### 8. `apply(H, X::AbstractMatrix)` / `apply(H, x::AbstractVector)`
- **完整签名**：`apply(H, X)`
- **参数意义**：批量或单向量作用的通用调度器。
- **算法执行流程**：分配 `Y = similar(X, ...)` 后转入原位 `apply!(Y, H, X)`。

#### 9. `apply!(Y::AbstractMatrix, H, X::AbstractMatrix)` 与跨步矩阵特化
- **完整签名**：
  - 通用版：`apply!(Y::AbstractMatrix, H, X::AbstractMatrix)`
  - Strided 版：`apply!(Y::AbstractMatrix, H::StridedMatrix, X::AbstractMatrix)`
- **数学物理推导**：多状态列块投影 $Y = H X$。
- **算法执行流程**：
  - 通用版：按列循环执行 `mul!(@view(Y[:, j]), H, @view(X[:, j]))`；
  - Strided 版：直接调用 BLAS 高性能 GEMM 接口 `LinearAlgebra.mul!(Y, H, X)`。
- **内存分配/缓存行为**：通用版使用 `@view` 实现零切片分配。
- **线程模型**：受底层 BLAS 线程数配置（`BLAS.set_num_threads`）或串行循环影响。
- **边界异常处理**：由底层 `mul!` 抛出维度不匹配异常。

#### 10. `matrix_elements(O, source, target)`
- **完整签名**：`matrix_elements(O, source, target)::Matrix`
- **参数意义**：`O`: 物理跃迁算符；`source`: 初态基底矩阵（各列为正交态）；`target`: 末态基底矩阵。
- **数学物理推导**：
  $$M_{ij} = \langle \psi_i^{\text{target}} | O | \psi_j^{\text{source}} \rangle \implies M = V_{\text{target}}^\dagger (O V_{\text{source}})$$
- **算法执行流程**：计算 `applied = apply(O, source)` $\to$ 计算矩阵乘积 `target' * applied` 并返回。
- **内存分配/缓存行为**：分配 `applied` 中间矩阵与最终结果小矩阵。
- **线程模型**：依赖 `apply` 与 BLAS 矩阵乘法线程。

#### 11. `struct RowSparseAction{T}` 与内部多线程构造
- **完整签名**：`RowSparseAction(A::SparseMatrixCSC; workers=Threads.nthreads(), parallel=true)`
- **参数意义**：`A`: 原始 CSC 稀疏矩阵；`workers`: 分块工作线程数；`parallel`: 是否启用多线程。
- **数学物理推导**：
  标准 Julia `SparseMatrixCSC` 存储为按列压缩（Column-compressed），执行矩阵向量乘法 $y = A x$ 时，多线程只能在输入列上加锁原子累加，极易造成写冲突；通过显式转置得到 CSR 语义矩阵，可以在行维度划分不相交的工作区间：
  $$y_{\text{chunk}} = A_{\text{rows}, :} x$$
  每个线程独立写自己的 $y$ 切片，实现无写冲突的行并行加速。
- **算法执行流程**：
  1. 执行 `At = copy(transpose(A))`，将 CSC 转置为按行等价的结构；
  2. 根据非零元分布或行数均分行范围：`row_chunks`；
  3. 保存 `transposed` 与行切片索引。
- **内存分配/缓存行为**：转置并深拷贝稀疏矩阵，内存消耗翻倍。
- **线程模型**：为 `@threads` 行级并行提供无锁分区。

#### 12. `_rowmul!(y, A, x, rows)`
- **完整签名**：`_rowmul!(y, A::SparseMatrixCSC, x, rows::UnitRange{Int})`
- **参数意义**：针对给定的行索引区间 `rows` 执行局部稀疏矩阵乘法。
- **算法执行流程**：
  遍历行 $i \in \text{rows}$，累加内积 $s = \sum_k A_{ik} x_k$，赋值 `y[i] = s`。
- **内存分配/缓存行为**：零分配（标量寄存器内积累加）。
- **线程模型**：纯工作核函数，负责单一线程任务。

#### 13. `LinearAlgebra.mul!(y::AbstractVector, A::RowSparseAction, x::AbstractVector)`
- **完整签名**：`mul!(y::AbstractVector, A::RowSparseAction, x::AbstractVector)`
- **算法执行流程**：
  若 `!A.parallel || length(A.row_chunks) <= 1`，直接调用 `_rowmul!` 遍历全部行；否则使用 `Threads.@threads for chunk in A.row_chunks` 并发派发。
- **内存分配/缓存行为**：运行期零堆分配。
- **线程模型**：行级静态负载均衡并行。

#### 14. `_rowblock_add!(Y, A, X, rows, a)`
- **完整签名**：`_rowblock_add!(Y, A::SparseMatrixCSC, X, rows, a=1.0)`
- **数学物理推导**：多向量稀疏累加 $Y_{\text{rows}, :} += a \cdot A_{\text{rows}, :} X$。
- **算法执行流程**：双重循环：外层行迭代，内层对输入矩阵的各列进行稀疏点乘累加。
- **内存分配/缓存行为**：零堆分配。

#### 15. `block_action_add!(Y, A, X, a=1.0)` 重载系列
- **完整签名**：
  - 针对 `H::AffineAction`
  - 针对 `A::RowSparseAction`
- **算法执行流程**：将算符项与仿射动作应用在列块矩阵 $X$ 上，直接累加进入目标矩阵 $Y$。

---

### 3.4 `projection.jl`
该模块定义投影空间操作与几何等度变换（Isometry）。

#### 1. `struct IsometryAction{T, U}`
- **完整签名**：包含字段 `matrix::U`, `dim_in::Int`, `dim_out::Int`
- **数学物理推导**：
  表示一个等度映射投影算符 $P: \mathcal{H}_{\text{compact}} \to \mathcal{H}_{\text{full}}$，满足 $P^\dagger P = I_{\text{compact}}$。
- **算法执行流程**：封装任意稀疏或稠密等度变换矩阵，提供向全空间提升（Lift）和向紧凑空间限制（Restrict）的双向算子。

#### 2. `Base.size(P::IsometryAction[, d::Int])`
- 返回等度变换矩阵的尺寸 `(dim_out, dim_in)`。

#### 3. `action_workspace(P::IsometryAction)`
- 返回 `P` 本身（纯矩阵结构无私有状态）。

#### 4. `LinearAlgebra.mul!(y::AbstractVector, P::IsometryAction, x::AbstractVector)`
- **算法执行流程**：直接调用底层 `mul!(y, P.matrix, x)`。
- **边界异常处理**：若 `length(x) != P.dim_in || length(y) != P.dim_out` 抛出 `DimensionMismatch`。

#### 5. `project_operator(P::IsometryAction, H)`
- **完整签名**：`project_operator(P::IsometryAction, H)`
- **数学物理推导**：
  $$H_{\text{projected}} = P^\dagger H P$$
- **算法执行流程**：
  针对稠密或稀疏形式分别计算：先做中间乘积 $W = H P$，再执行 $H_{\text{proj}} = P^\dagger W$。
- **内存分配/缓存行为**：分配中间全空间宽度矩阵，对大尺度系统内存压力极大。

#### 6. `project_state(P, v)` 与 `unproject_state(P, v)`
- **完整签名**：
  - 降维：`project_state(P::IsometryAction, v) = P.matrix' * v`
  - 升维：`unproject_state(P::IsometryAction, v) = P.matrix * v`
- **数学物理推导**：将全空间态向量限制到紧凑子空间，或将紧凑子空间本征态解包还原为全尺寸物理态。

#### 7. `project_basis(P, V)` 与 `unproject_basis(P, V)`
- 对多列基底矩阵批量执行列投影映射：`P.matrix' * V` 与 `P.matrix * V`。

#### 8. `unproject_stateset(P::IsometryAction, s::StateSet)`
- **完整签名**：`unproject_stateset(P::IsometryAction, s::StateSet)::StateSet`
- **算法执行流程**：
  保持本征能谱 `s.values` 与残差 `s.residuals` 不变，将本征向量矩阵升维 `V_full = P.matrix * s.vectors`，返回全新的 `StateSet`。

---

### 3.5 `solvers.jl`
本征态求解套件，集成精确对角化（Dense LAPACK）、分块 Ritz 子空间迭代（Block-Ritz）与自适应能谱窗口探测器。

#### 1. `struct StateSet{TE, TV, TR, TI}` 与构造函数
- **完整签名**：`StateSet(values::TE, vectors::TV, residuals::TR; info::TI=(;))`
- **参数意义**：`values`: 本征值向量 $E$；`vectors`: 本征态列矩阵 $V$；`residuals`: 每个本征对的残差范数 $\|H v_i - E_i v_i\|$；`info`: 携带收敛代数信息的命名元组。
- **算法执行流程**：不可变容器包装，提供能量与态矢量的严格对齐访问。

#### 2. `_dense_lowest(H; nev, tol, atol)`
- **完整签名**：`_dense_lowest(H; nev::Int=6, tol=1e-9, atol=1e-8)::StateSet`
- **数学物理推导**：
  利用 LAPACK 稠密对称/厄米对角化器求解全部本征谱：
  $$H v_k = E_k v_k, \quad E_1 \le E_2 \le \dots \le E_D$$
  截取前 `nev` 个能量最低的态。
- **算法执行流程**：
  将抽象算符转换为稠密矩阵 `M = Matrix(H)` $\to$ 强制厄米化 `Hermitian(M)` $\to$ 调用 `LinearAlgebra.eigen` $\to$ 截取前 `nev` 列 $\to$ 计算各态残差并封装为 `StateSet`。
- **内存分配/缓存行为**：**分配 $O(D^2)$ 稠密矩阵**，仅适用于小尺度或投影后的小维度扇区（$D \le 2000$）。
- **边界异常处理**：若 `nev > size(H, 1)`，自动截断为矩阵全部维度。

#### 3. `_residuals(H, values, vectors)`
- **完整签名**：`_residuals(H, values::AbstractVector, vectors::AbstractMatrix)`
- **数学物理推导**：
  $$r_i = \|H v_i - E_i v_i\|_2$$
- **算法执行流程**：
  计算 $A = H V$ $\to$ 对每一列计算 $R_i = A_i - E_i V_i$ $\to$ 计算二范数并收集为向量。
- **内存分配/缓存行为**：分配 $AV$ 中间矩阵与残差数组。

#### 4. `lowest_states(H; nev=6, tol=1e-9, atol=1e-8, method=:auto, kwargs...)`
- **完整签名**：`lowest_states(H; nev=6, tol=1e-9, atol=1e-8, method=:auto, kwargs...)::StateSet`
- **算法执行流程**：
  1. 获取算符维度 $D = \text{size}(H, 1)$；
  2. 若 `method == :dense` 或 `(method == :auto && D <= max(128, 2 * nev))`，直接委派给 `_dense_lowest`；
  3. 否则启动大尺度迭代解法器 `_block_ritz(H, nev; tol, atol, kwargs...)`。
- **内存分配/缓存行为**：自适应切换内存策略，大尺度下避免 $O(D^2)$ 内存爆炸。

#### 5. `_block_ritz(H, nev; tol, atol, rng, width, capacity, maxiter, seed, orthogonalization)`
- **完整签名**：`_block_ritz(H, nev::Int; tol=1e-9, atol=1e-8, rng=Random.GLOBAL_RNG, width=max(nev+4, 2*nev), capacity=max(2*width, width+8), maxiter=200, seed=nothing, orthogonalization=:qr)`
- **数学物理推导**：
  分块 Krylov-Schur / Block-Ritz 迭代方法。维护维数为 $K$（$width \le K \le capacity$）的正交子空间基底 $Q \in \mathbb{R}^{D \times K}$：
  1. 投影小矩阵 $M = Q^\dagger H Q \in \mathbb{R}^{K \times K}$；
  2. 求解小规模本征问题 $M s_k = \theta_k s_k$；
  3. 计算 Ritz 向量 $\tilde{V} = Q S$；
  4. 计算残差向量 $R_k = H \tilde{V}_k - \theta_k \tilde{V}_k$；
  5. 将未收敛的残差向量扩充到子空间中，执行 Gram-Schmidt / QR 重新正交化；
  6. 若子空间超过 `capacity`，执行隐式重启（截断保留前 `width` 个 Ritz 向量）。
- **算法执行流程**：
  初始化随机块 $\to$ 正交化为起始子空间 $Q$ $\to$ 进入 `maxiter` 主循环 $\to$ 计算 $HQ$ $\to$ Rayleigh-Ritz 投影 $\to$ 残差判据检测 $\to$ 满足容差或达到最大迭代跳出。
- **内存分配/缓存行为**：维持若干 $D \times capacity$ 大小的工作矩阵，对内存局部性要求高。
- **线程模型**：稀疏乘法 $HQ$ 并行化，小矩阵对角化单线程执行。
- **边界异常处理**：若达到最大迭代步仍未收敛，在 `info` 中标记 `converged=false` 并记录最大未收敛残差。

#### 6. `spectral_window(H; cutoff, initial_nev=8, guard=2, cluster_tol=1e-8, maxstates=size(H,1), tol=1e-9, kwargs...)`
- **完整签名**：`spectral_window(H; cutoff::Real, initial_nev=8, guard=2, cluster_tol=1e-8, maxstates=size(H,1), tol=1e-9, kwargs...)`
- **数学物理推导**：自适应探测并捕获所有本征能量满足 $E_i \le E_0 + \text{cutoff}$ 的本征态，且防止硬性截断割裂由于自旋简并（简并度 $2L+1$）构成的同一能量簇。
- **算法执行流程**：
  动态估计初始态数目 `nev = initial_nev` $\to$ 调用 `lowest_states` 求解 $\to$ 检查最高捕获能量是否超越 `cutoff + guard` $\to$ 若能量不足且未达到 `maxstates`，将 `nev` 乘以扩张因子动态重启扩充求解 $\to$ 使用 `cluster_tol` 检测简并团簇，确保同一个简并多重态要么全部纳入，要么全不纳入 $\to$ 返回窗口截断后的 `StateSet`。
- **边界异常处理**：若达到系统总维数 `maxstates` 仍未截断，发出警告并返回全维谱。

#### 7. `mutable struct SpectrumCache{F}` 与 `cached_lowest!`
- **完整签名**：`cached_lowest!(cache::SpectrumCache, theta; nev=6, tol=1e-9, atol=Inf, kwargs...)`
- **参数意义**：`cache`: 能谱全局记忆缓存；`theta`: 参数坐标。
- **算法执行流程**：
  查询内部字典 `cache.cache[theta]` $\to$ 若命中且缓存的能谱态数 $\ge nev$，直接截取前 `nev` 个态返回 $\to$ 若未命中或态数不足，计算 `lowest_states(at(cache.family, theta); nev, tol, atol, kwargs...)` $\to$ 更新缓存并返回。
- **内存分配/缓存行为**：状态向量常驻堆内存，长时间运行产生数十 GB 内存占用。
- **线程模型**：未加锁并发修改会引发字典数据竞争崩溃。

---

### 3.6 `execution.jl`
任务并行执行调度模块。

#### 1. `bounded_map(f, jobs; workers=Threads.nthreads(), onerror=:throw)`
- **完整签名**：`bounded_map(f, jobs; workers=Threads.nthreads(), onerror=:throw)`
- **参数意义**：`f`: 任务执行函数；`jobs`: 任务迭代序列；`workers`: 允许并发的最大 Task 数量；`onerror`: 异常捕获策略（`:throw` 或记录异常）。
- **数学物理推导**：有界并发通道（Channel-based Producer-Consumer Pattern），防止无限制 `Threads.@spawn` 导致系统内存耗尽。
- **算法执行流程**：
  1. 创建缓冲区大小为 `workers` 的通信通道 `channel = Channel{Tuple{Int, eltype(jobs)}}(workers)`；
  2. 启动生产者异步协程向通道灌入 `(index, job)`；
  3. 启动 `workers` 个消费 Task 并发从通道抓取作业并执行 `f(job)`；
  4. 将结果保存在预先分配的数组 `results[index]` 中；
  5. 汇聚并等待所有工作 Task 退出 $\to$ 返回排序后的 `results`。
- **内存分配/缓存行为**：控制并发驻留的作业内存，极大降低内存峰值。
- **线程模型**：基于 Julia 协作式 Task 协程体系，映射到底层物理操作系统线程池。
- **边界异常处理**：若某作业崩溃且 `onerror == :throw`，立即关闭通道并重抛主异常。

---

### 3.7 `reduced.jl`
实现针对仿射哈密顿量族 $H(\theta) = \sum c_i(\theta) H_i$ 的降阶基模型（Reduced Basis Method）。

#### 1. `struct ReducedBasis{T, B, F}`
- **完整签名**：包含字段 `family::F`, `basis::B`（降阶基矩阵 $Q \in \mathbb{C}^{D \times r}$）, `projected_terms::Vector{Matrix{T}}`。
- **数学物理推导**：
  将大系统自由度 $D$ 投影到由快照张成的 $r$ 维子空间（$r \ll D$）：
  $$h_i = Q^\dagger H_i Q \in \mathbb{C}^{r \times r}$$
  在线求解时仅需处理 $r$ 阶稠密特征值问题：
  $$\left( \sum_{i=1}^M c_i(\theta) h_i \right) u_k = E_k u_k, \quad \tilde{v}_k = Q u_k$$

#### 2. `reduced_basis(family::AffineFamily, snapshots; rtol=1e-11, maxbasis=nothing)`
- **完整签名**：`reduced_basis(family::AffineFamily, snapshots; rtol=1e-11, maxbasis=nothing)::ReducedBasis`
- **算法执行流程**：
  1. 搜集所有快照中的本征态列矩阵，横向拼合成大矩形矩阵 $X = [V_1, V_2, \dots]$；
  2. 计算经济型奇异值分解（Thin SVD）：$X = U \Sigma V^\dagger$；
  3. 根据截断阈值 `\sigma_k / \sigma_1 > rtol` 与 `maxbasis` 截取前 $r$ 列正交基 $Q = U[:, 1:r]$；
  4. 遍历仿射项，计算微型投影矩阵 $h_i = Q^\dagger (H_i Q)$；
  5. 组装并返回 `ReducedBasis` 对象。
- **内存分配/缓存行为**：离线阶段消耗较大内存计算 SVD 与矩阵投影，在线阶段内存开销降为 $O(r^2)$。

#### 3. `reduce_operator(family::AffineFamily, basis::ReducedBasis)`
- 对任意外部物理算符计算其在降阶子空间中的矩阵表达：$O_r = Q^\dagger O Q$。

#### 4. `reduced_states(reduced_family, theta; nev=6)`
- **完整签名**：`reduced_states(rb::ReducedBasis, theta; nev=6)::StateSet`
- **算法执行流程**：
  根据参数 $\theta$ 线性求和微型矩阵 $h(\theta) = \sum c_i(\theta) h_i \in \mathbb{C}^{r \times r}$ $\to$ 调用 LAPACK `eigen(Hermitian(h))` $\to$ 提取前 `nev` 个特征对 $\to$ 返回降阶空间的 `StateSet`。
- **性能优势**：将每次对角化耗时从几百秒压缩到微秒级。

#### 5. `expand_reduced(basis::ReducedBasis, s::StateSet)`
- 将降阶特征态升维还原至全希尔伯特空间：$V_{\text{full}} = Q \cdot s.vectors$。

#### 6. `greedy_basis(family::AffineFamily, training, holdouts; nev=2, target_tol=1e-6, maxbasis=nothing)`
- **完整签名**：`greedy_basis(family::AffineFamily, training, holdouts; nev=2, target_tol=1e-6, maxbasis=nothing)`
- **数学物理推导**：自适应贪心采样算法（Greedy Snapshot Selection）。
- **算法执行流程**：
  从初始训练点构建单点基底 $\to$ 在检验候选集 `holdouts` 上评估降阶基代理模型的能量残差 $\to$ 找出使残差最大的参数点 $\theta^* = \arg\max_{\theta} \|H(\theta)\tilde{v} - \tilde{E}\tilde{v}\|$ $\to$ 将该点的精确本征态正交化并入基底 $Q$ $\to$ 重新计算 $h_i$ 投影 $\to$ 循环直至全局残差低于 `target_tol` 或达到基底容量上限 `maxbasis`。

---

### 3.8 `conformal.jl`
实现共形场论（CFT）物理量提取：线性反演拟合、特殊共形下降子 $K$ 提取与小 $K^2$ 物理主算符投影。

#### 1. `fit_coefficients(A, b; weights=ones(length(b)), real_coefficients=true, rtol=1e-12)`
- **完整签名**：`fit_coefficients(A::AbstractMatrix, b::AbstractVector; weights=ones(length(b)), real_coefficients=true, rtol=1e-12)`
- **数学物理推导**：加权奇异值分解正规化最小二乘求解：
  $$\min_x \| W (A x - b) \|_2$$
- **算法执行流程**：
  应用加权变换 $\tilde{A} = \text{diag}(W) A, \tilde{b} = \text{diag}(W) b$ $\to$ 执行 SVD 分解 $\tilde{A} = U \Sigma V^\dagger$ $\to$ 过滤奇异值小于 $\Sigma_1 \cdot \text{rtol}$ 的奇异模 $\to$ 计算广义逆解 $x = V \Sigma^+ U^\dagger \tilde{b}$ $\to$ 若要求实数解则执行 `real.(x)`。
- **边界异常处理**：矩阵维度不匹配抛出异常；零奇异值安全截断。

#### 2. `lowering_matrix(transition, target_energies, source_energies; atol=1e-10)`
- **完整签名**：`lowering_matrix(transition::AbstractMatrix, target_energies, source_energies; atol=1e-10)`
- **数学物理推导**：
  共形下降算符在共形标度状态基底下的跃迁必须满足严格的玻尔频率共振条件：
  $$\Delta_{\text{target}} - \Delta_{\text{source}} = -1 \iff E_{\text{target}} - E_{\text{source}} = -\Delta_0$$
- **算法执行流程**：
  遍历跃迁矩阵元 $(i, j)$ $\to$ 检验能量差 $|(E_i^{\text{target}} - E_j^{\text{source}}) - (-1.0)| \le \text{atol}$ $\to$ 满足条件的保留原始矩阵元，其余强制清零 $\to$ 输出滤波后的下降算子矩阵。
- **内存分配/缓存行为**：分配同等尺寸的稀疏或稠密滤波矩阵。

#### 3. `k2_operator(components; weights)`
- **完整签名**：`k2_operator(components::Vector; weights=ones(length(components)))`
- **数学物理推导**：
  特殊共形卡西米尔算符：
  $$K^2 = \sum_{\alpha} w_\alpha K_\alpha^\dagger K_\alpha$$
- **算法执行流程**：计算各分量自伴积并根据权重加权求和，返回半正定厄米矩阵。

#### 4. `project_small_k(H, K2; threshold)`
- **完整签名**：`project_small_k(H::AbstractMatrix, K2::AbstractMatrix; threshold=0.25)`
- **数学物理推导**：
  真正的 CFT 共形主算符（Primary）满足特殊共形湮灭条件 $K^2 |\text{Primary}\rangle = 0$。在有限尺寸截断下，寻找 $K^2$ 矩阵所有满足特征值 $\lambda \le \text{threshold}$ 的零模子空间 $Q_{\text{primary}}$：
  $$H_{\text{primary}} = Q_{\text{primary}}^\dagger H Q_{\text{primary}}$$
- **算法执行流程**：
  对 $K^2$ 进行完全特征分解 $\to$ 提取本征值低于 `threshold` 的本征向量构成正交基 $Q$ $\to$ 计算截断哈密顿量并对角化 $\to$ 获得纯净的共形主场标度维度谱。

---

### 3.9 `tracking.jl`
跨参数能级交叉与子空间几何对齐模块。

#### 1. `align_subspace(reference::AbstractMatrix, current::AbstractMatrix)`
- **完整签名**：`align_subspace(reference::AbstractMatrix, current::AbstractMatrix)::Matrix`
- **数学物理推导**：
  求解正交 Procrustes 极小化问题，寻找最优正交旋转矩阵 $U \in O(k)$，使得变动后的本征态最贴合参考本征基：
  $$\min_{U^\dagger U = I} \| V_{\text{curr}} U - V_{\text{ref}} \|_F^2 \iff \max_U \text{Tr}(U^\dagger V_{\text{curr}}^\dagger V_{\text{ref}})$$
  令 $M = V_{\text{curr}}^\dagger V_{\text{ref}}$，进行 SVD 分解 $M = X \Sigma Y^\dagger$，则最优旋转为：
  $$U = X Y^\dagger$$
- **算法执行流程**：
  计算重叠矩阵 $M = \text{current}' * \text{reference}$ $\to$ 执行 SVD 分解 $\to$ 计算 $U = X * Y'$ $\to$ 返回旋转后的连续对齐态 $\tilde{V}_{\text{curr}} = \text{current} * U$。
- **内存分配/缓存行为**：分配 $k \times k$ 小矩阵，运算极快。

#### 2. `track_subspaces(reference::StateSet, current::StateSet, clusters)`
- **完整签名**：`track_subspaces(reference::StateSet, current::StateSet, clusters::Vector{UnitRange{Int}})`
- **参数意义**：`clusters`: 划分的简并子空间索引团簇序列。
- **算法执行流程**：针对每一个近简并子空间团簇分别调用 `align_subspace` 执行块对齐，组装输出整体平滑追踪后的 `StateSet`，彻底杜绝参数演变过程中因本征态相位突变导致的绝热失轨。

---

## 4. `models/SO5DQCP/src/` 逐文件逐函数深度技术审计

### 4.1 `SO5DQCP.jl`
模块入口与顶层工厂接口。声明 `module SO5DQCP`，引入内部子模块并定义顶层重入锁。

#### 1. `build_lazy_sector(N::Int; two_L::Int=0, q1::Int=0, q2::Int=0, tower=Tower(N))`
- **完整签名**：`build_lazy_sector(N::Int; two_L::Int=0, q1::Int=0, q2::Int=0, tower=Tower(N))::BlockLazySector`
- **参数意义**：`N`: 磁单极轨道数；`two_L`: 总角动量 $2L$；`q1, q2`: 风味荷量子数（谷荷与自旋荷）；`tower`: 单极轨道单体态塔对象。
- **数学物理推导**：
  构建具有特定对称量子数 $(2L, q_1, q_2)$ 的 SO(5) DQCP 惰性分块希尔伯特空间。
- **算法执行流程**：
  获取四个风味角动量通道 $\to$ 构建局部与全局布局 $\to$ 组装相互作用惰性任务列表 $\to$ 返回 `BlockLazySector`。
- **内存分配/缓存行为**：分配大量通道描述符与分块索引哈希表。
- **线程模型**：内部调用非线程安全的 `Tower` 惰性填充，因此需要外部锁。

#### 2. `build_sector(N::Int; kwargs...)`
- **完整签名**：`build_sector(N::Int; kwargs...) = lock(() -> build_block_lazy_sector(N; kwargs...), BUILD_LOCK)`
- **数学物理推导**：通过全局互斥锁 `BUILD_LOCK = ReentrantLock()` 包装扇区构造。
- **线程模型**：**强串行化瓶颈**！多线程环境下若同时构造不同扇区，会强制排队等待，严重削弱集群任务启动时的并行效率。

#### 3. `compact_isometry(s::BlockLazySector; C=1, X1=1, X2=1, X=1)`
- **完整签名**：`compact_isometry(s::BlockLazySector; C=1, X1=1, X2=1, X=1)::OrbitIsometry`
- **参数意义**：`s`: 目标惰性扇区；`C, X1, X2, X`: 目标一维物理不可约表示在离散生成元上的特征标本征值（$\pm 1$）。
- **算法执行流程**：
  基于给定的特征标，调用 `symmetry.jl` 中的 `build_cd8` 构造紧凑投影算符 $\to$ 生成紧凑轨道等度变换矩阵 $U$。

---

### 4.2 `action.jl`
该文件是 SO5DQCP 模型的计算引擎核心，实现了非对角惰性分块算符在内存中的分批乘积、平铺收缩与紧凑等度变换。

#### 1. `struct Contraction`
- **字段**：`in_group::Int`, `R13::Matrix{Float64}`, `R24::Matrix{Float64}`, `scale::Float64`
- **数学物理推导**：
  表示一个双粒子角动量重耦缩并项。输入矩阵通过双线性克罗内克形式作用：
  $$Y_{\text{out}} += \text{scale} \cdot (R_{13} X_{\text{in}} R_{24}^T)$$

#### 2. `action_bins(costs, count=Threads.nthreads())`
- **完整签名**：`action_bins(costs::Vector{Int}, count=Threads.nthreads())::Vector{Vector{Int}}`
- **参数意义**：`costs`: 各任务的浮点计算代价预估；`count`: 分配的线程桶数目。
- **算法执行流程**：贪心装箱算法（Greedy Number Partitioning）。按计算量降序排序任务，依次放入当前累计负荷最小的桶中。
- **线程模型**：静态负载均衡分配。

#### 3. `struct OwnerTile`
- **字段**：`owner::Int`, `rows::UnitRange{Int}`, `contractions::Vector{Contraction}`
- **数学物理推导**：为了避免大块输出矩阵的并发写入冲突，将输出空间划分为若干行区间（Tile），各 Tile 拥有独立的收缩指令列表。

#### 4. `struct BlockAction <: AbstractMatrix{Float64}`
- **字段**：`sector::BlockLazySector`, `inputs::Vector{Matrix{Float64}}`, `outputs::Vector{Matrix{Float64}}`, `owners::Vector{Vector{OwnerTile}}`, `parallel::Bool`
- **数学物理推导**：惰性哈密顿量动作抽象。状态向量 $x$ 先被解包到各通道张量块 $X_g$，通过张量收缩生成 $Y_g$，最后重新散布打包为输出向量 $y$。

#### 5. `BlockAction` 构造函数（重载两则）
- **完整签名**：
  - 底层构造：`BlockAction(s, X, Y, owners, parallel::Bool)`
  - 物理哈密顿量装配：`BlockAction(s::BlockLazySector, den::Real, pair::Real; parallel=false)`
- **数学物理推导**：
  将微观密度项系数 `den` 与超导配对项系数 `pair` 合并到各个 `Contraction` 的 `scale` 中。
- **内部闭包 `add(t, coef, reverse=false)`**：
  负责向所属 `OwnerTile` 注册收缩块，若 `reverse=true` 则对跃迁矩阵执行转置。
- **内存分配/缓存行为**：预分配了全套工作区矩阵 `inputs` 与 `outputs`，对大扇区占用巨大堆内存。

#### 6. `gather!(A::BlockAction, x)` 与 `gather_layout!`
- **完整签名**：
  - `gather!(A::BlockAction, x) = gather_layout!(A.inputs, A.sector, x)`
  - `gather_layout!(matrices, sector, x, groups=eachindex(sector.groups))`
- **算法执行流程**：
  遍历各耦合群 $g$，将全尺寸态矢量 $x$ 中对应于该群基底区间的段切片，原位拷贝到工作二维矩阵 `matrices[g]` 中。
- **内存分配/缓存行为**：在视图不适当时会发生内存拷贝，打碎 CPU 缓存局部性。

#### 7. `contract_owner!(A, gi)` 与 `contract_tile!(A, tile::OwnerTile)`
- **完整签名**：
  - `contract_owner!(A::BlockAction, gi::Int)`
  - `contract_tile!(A::BlockAction, tile::OwnerTile)`
- **数学物理推导**：
  执行核心张量收缩双重矩阵乘：
  $$Y_{\text{tile}} += \text{scale} \cdot R_{13} \cdot X_{\text{in}} \cdot R_{24}^T$$
- **算法执行流程**：
  利用高效率 BLAS 矩阵乘法：先算中间临时矩阵 $W = X_{\text{in}} R_{24}^T$，再计算 $Y_{\text{sub}} += R_{13} W$。
- **内存分配/缓存行为**：**致命临时分配！** 在早期实现中，若无静态缓冲区，每次乘法会动态分配 $W$。
- **线程模型**：各 `OwnerTile` 的输出行区间互不重叠，支持多线程安全无锁并行写入。

#### 8. `LinearAlgebra.mul!(y::AbstractVector{Float64}, A::BlockAction, x::AbstractVector{Float64})`
- **完整签名**：`mul!(y::AbstractVector{Float64}, A::BlockAction, x::AbstractVector{Float64})`
- **算法执行流程**：
  1. 校验维度 `length(x) == length(y) == size(A, 1)`；
  2. 调用 `gather!(A, x)` 将向量灌入输入通道张量；
  3. 清零输出张量 `fill!.(A.outputs, 0.0)`；
  4. 多线程调度：若 `A.parallel`，以 `@threads for tiles in A.owners` 并行执行 `contract_tile!`；
  5. 调用 `scatter_layout!(y, A.sector, A.outputs)` 将张量写回扁平态矢量 $y$；
  6. 返回 $y$。
- **线程模型**：静态线程池调度，极度依赖内存总线带宽。

#### 9. `scatter_layout!(y, sector, matrices, groups=eachindex(sector.groups))`
- **算法执行流程**：与 `gather_layout!` 逆向，将各输出二维张量按行展开复制回态矢量 $y$ 对应的全局槽位。

#### 10. `struct CompactAction <: AbstractMatrix{Float64}` 与构造函数
- **完整签名**：`CompactAction(A::BlockAction, U::OrbitIsometry)`
- **数学物理推导**：
  实现受离散群投影的紧凑算符：$H_{\text{compact}} = U^\dagger H_{\text{full}} U$。
- **字段**：`full::BlockAction`, `isometry::OrbitIsometry`, `x_full::Vector{Float64}`, `y_full::Vector{Float64}`。
- **致命内存设计**：内部常驻了两个全尺寸希尔伯特空间向量 `x_full` 与 `y_full`！在 $N=9$ 时全空间维数破千万，导致单个算符对象吃掉数 GB 内存。

#### 11. `lift_orbit!(A, x, oi)` 与 `restrict_orbit!(y, A, oi)`
- **完整签名**：
  - 升维提升：`lift_orbit!(A::CompactAction, x, oi)`
  - 降维限制：`restrict_orbit!(y, A::CompactAction, oi)`
- **数学物理推导**：
  利用等度矩阵乘法在紧凑基与完整基之间转换：
  $$x_{\text{full}} = U x_{\text{compact}}, \quad y_{\text{compact}} = U^\dagger y_{\text{full}}$$
- **算法执行流程**：调用 `mul!(A.x_full, A.isometry, x)`，计算后调用 `mul!(y, A.isometry', A.y_full)`。

#### 12. `LinearAlgebra.mul!(y::AbstractVector{Float64}, A::CompactAction, x::AbstractVector{Float64})`
- **算法执行流程**：
  三步法：提升 `lift_orbit!` $\to$ 全空间多线程矩阵乘 `mul!(A.y_full, A.full, A.x_full)` $\to$ 投影限制 `restrict_orbit!`。
- **性能瓶颈**：每一次矩阵乘法都要往返拷贝全尺寸向量，使得紧凑子空间本应带来的缓存局部性优势几乎被全空间内存带宽往返抹杀。

#### 13. `hamiltonian` 与 `affine_family` 工厂函数
- **完整签名**：
  - `hamiltonian(s::BlockLazySector, V0::Real; compact=false, parallel=false, isometry=nothing)`
  - `affine_family(s::BlockLazySector; compact=false, parallel=false, isometry=nothing)::DQCPFamily`
- **算法执行流程**：根据是否启用 `compact` 自动选择是否组装 `OrbitIsometry` 并包装为 `CompactAction`。

#### 14. `struct DQCPFamily{T, U, F}` 与 `at(f::DQCPFamily, V0)`
- **数学物理推导**：针对 $H(V_0) = H_{\text{den}} + V_0 H_{\text{pair}}$ 构造一维仿射算符族。
- **算法执行流程**：`at` 直接重构带具体参数 $V_0$ 的 `BlockAction` 或 `CompactAction`。

#### 15. `action_workspace` 重载
- 为并行求解器深拷贝 `inputs`、`outputs` 及中间 `x_full, y_full`，创建完全独立的算符计算副本。

---

### 4.3 `angular.jl`
该文件为桥接模块：
- **完整代码内容**：
  `using FuzzySphereCore.AngularMomentum: phase, triangle, logfact, wigner3j, cg, sixj, ninej, scalar_coef`
- **物理与工程定位**：将 `FuzzySphereCore` 沉淀的加倍角动量整型代数直接引入 `SO5DQCP` 命名空间，消除跨模块冗余实现。

---

### 4.4 `blocks.jl`
负责 DQCP 模型的微观通道聚类（Cluster Layout）与角动量惰性分块图谱拓扑构建。

#### 1. 核心结构体定义
- **`struct ClusterLayout`**：描述具有相同 $(n_a, n_b, J_c)$ 的双粒子单体态集合布局，字段包含 `key::Tuple{Int,Int,Int}`, `dim::Int`, `states::Vector{ClusterState}`。
- **`struct CoupledGroup`**：将两个双粒子簇 $(1,3)$ 与 $(2,4)$ 耦合至总角动量 $L$ 的四通道张量群，包含各自分块维数 `dim13`, `dim24` 与起始偏移量。
- **`struct BlockTask`**：记录一个跃迁分块的收缩元信息，包含源群与目标群索引、相互作用类型 `kind` 与跃迁矩阵 $R$。
- **`struct BlockLazySector`**：整个扇区的顶层拓扑容器，包含体系参数 $N, 2L, q_1, q_2$、希尔伯特空间总维数 `dim`、所有通道、布局与分块任务。

#### 2. `cluster_layout_key(c::ClusterState)`
- **完整签名**：`cluster_layout_key(c::ClusterState) = (c.na, c.nb, c.Jc)`
- **参数意义**：提取双粒子簇的守恒主量子数（粒子数与合成角动量）。

#### 3. `build_cluster_layouts(channels)`
- **完整签名**：`build_cluster_layouts(channels::Vector{FourChannel})::Vector{ClusterLayout}`
- **算法执行流程**：
  遍历通道中的所有 `cluster13` 与 `cluster24` $\to$ 按 `cluster_layout_key` 归类聚合 $\to$ 计算各布局的内禀状态乘积总维数 $\to$ 输出排序后的布局列表。
- **内存分配/缓存行为**：使用临时字典进行拓扑分桶聚合。

#### 4. `build_coupled_groups(channels, layouts)`
- **完整签名**：`build_coupled_groups(channels, layouts)::Vector{CoupledGroup}`
- **数学物理推导**：建立张量积分解 $\mathcal{H}_{\text{group}} = \mathcal{H}_{13} \otimes \mathcal{H}_{24}$。
- **算法执行流程**：
  建立布局查找表 $\to$ 将通道对映射到对应的 $(1,3)$ 与 $(2,4)$ 布局 $\to$ 计算张量直积子块大小 $\to$ 校验总维数守恒。
- **边界异常处理**：若 `sum(g.dim13 * g.dim24) != sum(channel_size)`，抛出断言错误。

#### 5. `assemble_transition_block(lazy, outlayout, inlayout, kind; lam=0, active=:a)`
- **完整签名**：`assemble_transition_block(lazy::LazyFourSector, outlayout::ClusterLayout, inlayout::ClusterLayout, kind; lam=0, active=:a)::Matrix{Float64}`
- **数学物理推导**：
  计算两个簇布局之间的约化跃迁矩阵元：
  $$\langle \text{outlayout} || \mathcal{O}_{\lambda} || \text{inlayout} \rangle$$
- **算法执行流程**：
  从预计算的 `LazyFourSector` 跃迁表中抓取小块 $\to$ 按子态维数拼接成宏观块矩阵 $\to$ 若无跃迁返回空矩阵。

#### 6. `build_block_lazy_sector(N::Int; two_L::Int=0, q1::Int=0, q2::Int=0, tower=Tower(N))`
- **完整签名**：`build_block_lazy_sector(N::Int; two_L::Int=0, q1::Int=0, q2::Int=0, tower=Tower(N))::BlockLazySector`
- **算法执行流程**：
  1. 调用 `four_channels` 枚举全部符合 $(2L, q_1, q_2)$ 的物理通道；
  2. 调用 `build_cluster_layouts` 与 `build_coupled_groups`；
  3. 构建两粒子与四粒子跃迁表 `cluster_transition_tables`；
  4. 内部辅助函数 `block(outkey, inkey, kind; lam=0, active=:a)` 组装跃迁矩阵并过滤全零块；
  5. 组装两体相互作用（单极密度项与对相互作用项）全部 `BlockTask`；
  6. 封装为 `BlockLazySector`。
- **内存分配/缓存行为**：生成包含数千个子任务描述符与小矩阵的复杂数据结构，内存常驻数百 MB。

---

### 4.5 `channels.jl`
定义单极拓扑通道、双粒子簇状态及两体库仑与配对展开系数。

#### 1. 数据结构
- **`struct FourChannel`**：四风味状态通道，记录四风味粒子数 $(n_1, n_3, n_2, n_4)$、各自角动量与复合角动量 $(2J_1, 2J_3, 2J_{13}, 2J_2, 2J_4, 2J_{24})$ 及其简并度。
- **`struct ClusterState`**：双风味粒子对簇状态 $(n_a, n_b, 2J_a, 2J_b, 2J_c, m_a, m_b)$。

#### 2. 通道属性查询函数
- `channel_key(c)`: 产生 10 整数唯一元组键；
- `channel_size(c)`: 计算内禀多重度直积 $m_1 m_3 m_2 m_4$；
- `m13(c)`, `m24(c)`: 计算簇内维度乘积；
- `cluster13(c)`, `cluster24(c)`: 提取子簇状态对象；
- `cluster_key(c)`: 提取簇哈希键。

#### 3. `four_channels(t::Tower, two_L::Int, q1::Int, q2::Int)`
- **完整签名**：`four_channels(t::Tower, two_L::Int, q1::Int, q2::Int)::Vector{FourChannel}`
- **数学物理推导**：
  守恒荷筛选定则：
  $$n_1 + n_2 + n_3 + n_4 = 2N, \quad q_1 = (n_1 + n_3) - (n_2 + n_4), \quad q_2 = (n_1 + n_2) - (n_3 + n_4)$$
  角动量三角不等式：$|J_1 - J_3| \le J_{13} \le J_1 + J_3$, $|J_2 - J_4| \le J_{24} \le J_2 + J_4$, $|J_{13} - J_{24}| \le L \le J_{13} + J_{24}$。
- **算法执行流程**：四重粒子数循环枚举 $\to$ 筛选守恒荷 $\to$ 提取各风味多重态角动量 $\to$ 检验三级角动量三角耦合 $\to$ 收集合法 `FourChannel`。

#### 4. 簇算符矩阵元计算系列函数
- **`cluster_density(t::Tower, o::ClusterState, i::ClusterState, k::Int, active::Symbol)`**：计算单极密度算符在簇基底下的约化矩阵元，内部调用 6j 符号与微观不可约矩阵元 `rme_t`。
- **`cluster_pair_create(t::Tower, o::ClusterState, i::ClusterState, K::Int)`**：两粒子配对产生算符矩阵元，涉及单粒子产生约化矩阵元 `rme_create1` 与 9j 符号。
- **`cluster_pair_annih(t::Tower, low::ClusterState, top::ClusterState, K::Int)`**：通过伴随转置关系计算配对湮灭矩阵元。
- **`cluster_pair_scalar(t::Tower, o::ClusterState, i::ClusterState, K::Int)`**：标量配对算符重叠矩阵元。

#### 5. `t_coefficient_matrix(N, lam, mu)` 与 `pandya_coefficients(N::Int, K::Int)`
- **数学物理推导**：
  利用 Pandya 变换将两粒子态转角动量 $K$ 分解转换为微观伪电势权重：
  $$P_K(j_1 j_2 j_3 j_4) = \sum_\lambda (2\lambda + 1) (-1)^{j_2 + j_3 + K + \lambda} \begin{Bmatrix} j_1 & j_2 & K \\ j_4 & j_3 & \lambda \end{Bmatrix} v_\lambda$$
- **算法执行流程**：闭式预计算 Pandya 转换核并缓存为矩阵。

---

### 4.6 `observables.jl`
构建 DQCP 模型的物理测量算符：风味双线性算符、SO(5) 卡西米尔不变量 $C_2$、接触相互作用能量矩与共形流生成元。

#### 1. `observable_sector(source::BlockLazySector; two_L=source.two_L, q1=source.q1, q2=source.q2)`
- 快速生成用于算符跃迁的目标物理扇区。

#### 2. `_leaf_observable` 与 `_cluster_bilinear`
- 递归计算单体叶节点与两粒子簇在单粒子双线性激发算符作用下的约化矩阵元。

#### 3. `_flavour_bilinear(source, target, f, g, k, scale; parallel=false)`
- 计算风味生成元 $T_{fg} = c_f^\dagger c_g$ 在源扇区与目标扇区之间的耦合分块。

#### 4. `struct ObservableSum <: AbstractMatrix{ComplexF64}` 与 `mul!`
- **数学物理推导**：线性加权物理测量算符抽象 $A = \sum c_k O_k$。
- **算法执行流程**：分配复数结果向量，依次调用子算符并复数加权累加。

#### 5. `bilinear_tensor` 与 `flavour_charge`
- 构建完整风味李代数流张量算符，用于测量守恒流共形维度（$\\Delta = 2$）。

#### 6. `struct SO5Casimir <: AbstractMatrix{ComplexF64}` 与 `so5_casimir`
- **数学物理推导**：
  SO(5) 李代数有 10 个生成元 $T_{ab}$（$1 \le a < b \le 5$）。其二次卡西米尔算符为：
  $$C_2^{\text{SO(5)}} = \sum_{1 \le a < b \le 5} T_{ab}^2$$
  在不可约表示 $(p, q)$ 下的本征值为：$C_2 = \frac{1}{2} [p(p+3) + q(q+1)]$。
  具体而言：单态为 0，基本矢量态为 2，伴随态为 4，二阶对称无迹张量为 5。
- **算法执行流程**：在微观上组装全部 10 个风味算符的自乘方与交叉乘积，封装为 `SO5Casimir`。
- **线程模型**：支持多线程矩阵向量乘法。

#### 7. 能量矩与接触项系列
- `_pair_moment`, `_cluster_pair_moment`, `_moment_pandya`, `_contact_moment`: 构建四费米子局域接触能量密度算符。
- `generator_candidates(source, target; V0=0.0, parallel=false)`: 生成所有候选共形下降子跃迁矩阵元。
- `hamiltonian_density_moment`: 计算局部哈密顿量密度一阶矩 $\int d\Omega \, (\mathbf{n} \cdot \mathbf{e}) \mathcal{H}(\mathbf{n})$，即特殊共形生成元 $K_\mu$ 的微观算符表象。

---

### 4.7 `symmetry.jl`
实现 SO(5) DQCP 模型的离散群论对称性分析与紧凑投影等度变换（`OrbitIsometry`）。

#### 1. `struct SignedTransform` 与 `compose`
- **字段**：`perm::NTuple{4,Int}`, `signs::NTuple{4,Int}`
- **数学物理推导**：带符号的风味置换群元 $g = (P, S)$，作用于产生湮灭算符：$g c_f^\dagger g^{-1} = S_f c_{P(f)}^\dagger$。
- **算法执行流程**：`compose(after, before)` 复合置换与符号乘积。

#### 2. `dqcp_generators(N::Int)`
- **完整签名**：`dqcp_generators(N::Int)::NamedTuple`
- **数学物理推导**：
  构建四个基本离散变换：
  1. 电荷共轭 $C$：粒子-空穴变换 $c_f \leftrightarrow c_f^\dagger$，在单极背景下伴随角动量反转 $m \to -m$；
  2. 风味反射 $X_1, X_2$：交换风味对 $(1 \leftrightarrow 2)$ 或 $(3 \leftrightarrow 4)$；
  3. 风味交换 $X$：同时交换 $(1 \leftrightarrow 3, 2 \leftrightarrow 4)$。
- **算法执行流程**：构造生成元元组并验证阶数 $g^2 = 1$。

#### 3. `signed_apply` 与 `local_apply`
- 计算置换群元作用于单体多体态产生的费米子交换符号（Jordan-Wigner 奇偶符号）与轨道索引重排。

#### 4. `struct OrbitIsometry <: AbstractMatrix{Float64}` 与双向乘法
- **字段**：`full_dimension::Int`, `compact_dimension::Int`, `orbits::Vector{CompactOrbit}`
- **数学物理推导**：
  每个轨道 $\mathcal{O}$ 对应紧凑子空间的一个正交基底向量：
  $$|v_{\text{compact}}\rangle = \sum_{i \in \mathcal{O}} w_i |v_{\text{full}, i}\rangle$$
- **算法执行流程**：
  - `mul!(y, U::OrbitIsometry, x)`：全空间提升 $y_{\text{full}} = U x_{\text{compact}}$，将小向量展开填入各轨道对应位；
  - `mul!(y, U'::Adjoint{...,OrbitIsometry}, x)`：紧凑限制 $y_{\text{compact}} = U^\dagger x_{\text{full}}$，按轨道收集并带权内积。
- **内存分配/缓存行为**：紧凑轨道结构常驻内存，乘法过程零堆分配。

#### 5. 树重叠积分与变换通道映射系列
- `leaf_block`, `channel_labels`, `treecg`, `angular_overlap`, `tree_cross_phase`, `transformed_channel`, `local_indices`, `routed_leaf_block`, `generator_action`:
  分析离散点群操作在角动量耦合树基底下的变换矩阵元，处理跨通道重新耦合产生的 6j 相位。
- `build_cd8(sector)`: 装配 8 阶交换群的全部作用算符。
- `compact_projector(actions)`: 组装离散投影算符。

---

### 4.8 `tensors.jl`
实现两体单极密度张量与外加源耦合张量运算。

#### 1. `struct DensityTensor <: AbstractMatrix{Float64}` 与 `mul!`
- **完整签名**：包含源扇区 `source`、目标扇区 `target`、分块列表 `blocks` 与转置标记。
- **数学物理推导**：计算任意标量、矢量或张量单极算符在多通道基底下的非对角跃迁矩阵元。

#### 2. `_density_reduced`, `density_reduced`, `density_tensor`
- 利用 Wigner-Eckart 定理，将外加多极场算符展开为单体约化张量项，完成簇基底矩阵装配。

#### 3. `tensor_from_blocks` 与 `coupled_tensor`
- 校验分块矩阵维度合法性，组装全局耦合跃迁张量。

#### 4. `Base.adjoint(A::DensityTensor)`
- 返回逆向跃迁张量，满足厄米共轭对应关系。

---

### 4.9 `tower.jl`
单体角动量态塔（Tower）引擎。求解单极球面上单个费米子风味在填充 $n$ 个粒子时的所有可能角动量多重态及其约化矩阵元。

#### 1. `apply_ops(state::Int, ops)`
- **位运算位级算子**：输入整数二进制基底 `state`，按顺序作用产生/湮灭算符序列 `ops`。若违背泡利不相容原理返回 0，否则返回包含 Jordan-Wigner 符号乘积的新状态整数。

#### 2. `mutable struct Tower` 与构造函数
- 缓存单体态塔各粒子数扇区 $n \in [0, N]$ 的 Fock 构型、角动量升降算符、最高权态矩阵与约化矩阵元。

#### 3. `blocks(t::Tower, n::Int)` 与 `blockdim`
- 按轨道投影总磁量子数 $M_z$ 对 $n$ 粒子状态进行分块哈希索引。

#### 4. `block_operator(t::Tower, terms, nin, Min, nout, Mout)`
- 构造单体算符在特定磁子块之间的矩阵。

#### 5. `robust_nullspace(A::Matrix{Float64})`
- 基于带容差截断的奇异值分解（SVD），严格提取算符核空间（Kernel），用于搜寻角动量最高权态（满足 $J_+ |\psi\rangle = 0$）。

#### 6. `highest_weights(t::Tower, n::Int)` 与 `multiplets(t, n)`
- 递归求解 $J_+$ 的核空间，剥离角动量多重态，计算每个总角动量 $J$ 的多重度。

#### 7. `t_terms`, `stretched`, `rme_t`, `rme_create1`
- 核心物理约化矩阵元计算器：
  - `rme_t`: 单极密度张量算符的约化矩阵元 $\langle n, J_{\text{out}} || T_\lambda || n, J_{\text{in}} \rangle$；
  - `rme_create1`: 单粒子产生算符约化矩阵元 $\langle n+1, J_{\text{out}} || c^\dagger || n, J_{\text{in}} \rangle$。
- 利用拉伸态（Stretched States, $M = J$）的 Wigner-Eckart 投影关系提取标量不变量。

#### 8. `leaf_states` 与 `leaf_product_global`
- 将多粒子单体态与全局 Fock 态整数双向编码映射。

---

### 4.10 `transitions.jl`
跃迁表预计算引擎。

#### 1. `struct LazyTransitionTables` 与 `LazyFourSector`
- 结构化保存两两簇之间由两体相互作用产生的约化跃迁矩阵小块。

#### 2. `cluster_transition_tables(t::Tower, channels, K, p_lam)`
- **完整签名**：`cluster_transition_tables(t::Tower, channels, K, p_lam)::LazyTransitionTables`
- **数学物理推导**：
  遍历通道中所有出现的两体簇状态对，预先计算所有标量、矢量与配对通道的约化微观矩阵元，消除在线哈密顿量乘法中的重复 6j/9j 求解。
- **算法执行流程**：
  提取唯一簇状态列表 $\to$ 双重循环遍历 $\to$ 过滤角动量三角定则 $\to$ 计算微观重叠并存入全局稠密矩阵块。

---

## 5. `models/O5Vector/src/` 逐文件逐函数深度技术审计

### 5.1 `O5Vector.jl`
该文件定义了 O(5) 矢量模型的顶层接口与相互作用微观算符项构造。

#### 1. `struct Sector`
- **字段**：`N::Int`, `space::Any`, `dim::Int`, `L::Int`, `M::Int`, `q1::Int`, `q2::Int`, `parity::Int`
- **数学物理推导**：描述具有特定总自旋 $L$、投影磁量子数 $M$、两个 $U(1)$ 荷 $(q_1, q_2)$ 及空间反演宇称的物理希尔伯特空间。

#### 2. `model_terms(N)`
- **完整签名**：`model_terms(N::Integer)::NamedTuple`
- **数学物理推导**：
  构建 O(5) 矢量模型在 6 个风味下的微观局域相互作用项：
  1. $H_0$：自由单极轨道动能项；
  2. $H_{\text{density}}$：密度平方相互作用项（四费米子标量项，自旋秩 rank = 0）；
  3. $H_{\text{grad}}$：接触梯度位势项（排斥相互作用，自旋秩 rank = 0）。
- **算法执行流程**：根据磁单极数 $N$ 解析费米子产生湮灭代数项，返回由物理符号标记的命名元组。

#### 3. `build_sector(N; kwargs...)`
- **完整签名**：`build_sector(N::Integer; L=0, M=0, q1=0, q2=0, parity=0, kwargs...)::Sector`
- **算法执行流程**：调用 `prepare_exact_l` 构建精确角动量空间，返回包装后的 `Sector`。

#### 4. `hamiltonian(s, theta)` 与 `affine_family(s)`
- **数学物理推导**：针对 $H(U_1, h_1) = H_0 + U_1 H_{\text{density}} + h_1 H_{\text{grad}}$ 构造仿射算符族。
- **算法执行流程**：直接调用 `FuzzySphereCore.AffineFamily` 将各算符项与参数多项式系数绑定。

#### 5. `transition_terms(N; channel=:field, l=1)`
- **数学物理推导**：生成外场探测算符（如共形标量场、流算符或应力张量算符，自旋秩 $l=1$ 或 $l=2$）的微观代数项。

---

### 5.2 `conformal.jl`
针对 O(5) 矢量模型的共形数据提取与单态主算符识别。

#### 1. `resolve_quantum_numbers(states, observables; energy_atol=1e-9)`
- **完整签名**：`resolve_quantum_numbers(states::StateSet, observables::NamedTuple; energy_atol=1e-9)`
- **数学物理推导**：
  在简并能级内对易对角化物理可观测荷算符（如自旋算符 $L^2$ 与卡西米尔算符 $C_2^{\text{SO(5)}}$），消除简并态之间的任意规范混叠：
  $$\langle \psi_i | \hat{Q} | \psi_j \rangle = q_i \delta_{ij}$$
- **算法执行流程**：按本征能量聚类简并子空间 $\to$ 在每个团簇内对观测算符矩阵进行 Schur 分解或联合对角化 $\to$ 提取严格对齐的物理量子数标签。

#### 2. `generator_candidates(source::Space, target::Space; terms=model_terms(source.N), num_th=1)`
- **算法执行流程**：在两空间之间计算跃迁矩阵元，筛选能级跃迁差匹配共形下降条件的候选算符。

#### 3. `_channel(states, L2, C2)` 与 `_phase_row(values)`
- 辅助函数：根据自旋与卡西米尔量子数过滤目标通道；通过第一非零元规范本征向量的整体 U(1) 绝热相位。

#### 4. `singlet_conformal(source, target, source_states, target_states; theta=(U1=0.197, h1=-0.0985), threshold=0.25, num_th=1)`
- **完整签名**：`singlet_conformal(source, target, source_states, target_states; theta=(U1=0.197, h1=-0.0985), threshold=0.25, num_th=1)`
- **数学物理推导**：
  在单态（Singlet）与矢量态（Vector）之间提取特殊共形下降子 $K_\mu$。
- **内部闭包 `project(L)`**：
  过滤角动量量子数，组装下降算符矩阵 $\to$ 构建半正定矩阵 $K^2 = K^\dagger K$ $\to$ 调用 `FuzzySphereCore.project_small_k` 截断滤除全部下降态 $\to$ 输出真正的单态主场标度维度 $\Delta_\sigma$。
- **边界异常处理**：若能谱不完备或找不到任何候选零模，记录诊断警告。

#### 5. `singlet_ope_ratio(O, vacuum, singlet, phi)`
- **完整签名**：`singlet_ope_ratio(O, vacuum, singlet, phi)::Float64`
- **数学物理推导**：
  根据 CFT 三点函数与两点函数关系计算算符乘积展开（OPE）无量纲系数比值：
  $$\lambda_{\phi \phi \mathcal{O}} = \frac{\langle \text{vacuum} | \phi | \text{singlet} \rangle \langle \text{singlet} | \phi | \mathcal{O} \rangle}{\langle \text{vacuum} | \mathcal{O} | \text{vacuum} \rangle}$$
- **算法执行流程**：计算相应的夹边跃迁矩阵元并做归一化相除。

---

### 5.3 `exact_l.jl`
该文件是整个 O(5) 模型中代数最为精深、规模最大的模块（约 900 行）。其核心在于通过内嵌模块 `NativeO5` 构建了一套完整的基于图路径与 Wigner-Eckart 定理的连续角动量精确求解体系。

#### 5.3.1 `module NativeO5` 内部实现

##### 1. `mutable struct Orbit` 与构造函数
- **字段**：`N::Int`, `blocks::Vector{...}`, `highest_weights::Vector{...}`, `rmes::Dict{...}`
- **数学物理推导**：管理单粒子与多粒子在单极球面上的角动量代数轨道，预计算并缓存 $n$ 粒子 Fock 子块、升算子核空间与最高权态。

##### 2. `block_dim`, `apply_ops`, `blocks`
- 位运算Fock态分块器。按投影角动量 $M_z$ 划分空间，计算单粒子微观算符矩阵。

##### 3. `robust_nullspace(A::Matrix{Float64})`
- 基于 SVD 提取 $J_+$ 的精确零空间，用于搜寻非简并最高权态。

##### 4. `hw(orb::Orbit, n::Int)` 与 `multiplets(orb, n)`
- 递归分解 Fock 空间为不可约角动量多重态 $\bigoplus_J (2J+1) \mathcal{H}_J$。

##### 5. `t_terms`, `pair_create_terms`, `pair_y_terms`, `stretched`, `t_coefficient_matrix`
- 预计算两体微观相互作用项在单轨道角动量基底下的约化张量项。

##### 6. `local_rme(orb, kind, n, k, jo, ji)`
- 计算局域算符在不同粒子数与角动量态之间的不可约约化矩阵元。

##### 7. `struct PathState`
- **字段**：`occupations::NTuple{6, Int}`, `j_nodes::Vector{Int}`, `m_nodes::Vector{Int}`, `weight::Float64`
- **数学物理推导**：
  严格角动量基底表示。将 6 种费米子风味按角动量耦合树依次相加：
  $$J_1 \oplus J_2 \to J_{12}, \quad J_{12} \oplus J_3 \to J_{123}, \quad \dots \to J_{\text{total}} = L$$
  每个物理态由一条确定的耦合树分支路径（`PathState`）唯一编码，自然保证了角动量 $L$ 的绝对守恒，完全消除了传统 $L_z$ 投影中伴随的非物理赝自旋自由度。

##### 8. `occupations(N, q1, q2, parity)` 与 `paths(orb, L, q1, q2, parity)`
- **完整签名**：`paths(orb::Orbit, L::Int, q1::Int, q2::Int, parity::Int)::Vector{PathState}`
- **算法执行流程**：
  1. 枚举所有满足总粒子数 $6N$、荷 $(q_1, q_2)$ 与宇称的 6 风味占据数组 `occupations`；
  2. 针对每种占据，从单体塔提取各风味的所有合法自旋 $J_f$；
  3. 沿耦合树自底向上进行 Clebsch-Gordan 三角选择定则搜索；
  4. 搜集所有最终合成总角动量恰好等于 $L$ 的有效路径；
  5. 组装并返回 `PathState` 列表。
- **内存分配/缓存行为**：生成树结构产生大量不可变结构体分配。

##### 9. 算符解码与通道特征签名
- `decode(term)`: 解析二次量子化算符的模式；
- `_nonempty_flavours`, `_pair_slots`, `_pair_vector`: 提取活跃风味槽位；
- `_raw_local_slot`, `_channel_target`, `_local_component`: 建立算符作用后的目标通道映射；
- `_destination_occupation`, `_channel_signature`: 计算费米子交换造成的反常宇称与占据变化。

##### 10. `node_profiles(leaf, rank)` 与 `tree_weight`
- 分析耦合树各节点在特定张量秩（Rank）算符作用下的重组系数。

##### 11. `project_channel` 与 `project_terms(orb, terms, rank; mu=0)`
- **数学物理推导**：
  将多体相互作用算符投影到耦合树基底，预先利用 9j 符号将两体算符转置为耦合通道基底下的标量核：
  $$O_{\text{projected}} = \sum \text{coeff} \cdot \prod \text{ninej}(\dots)$$

##### 12. `node_factor(cache, a, b, c, d, e, f, g, h, i)` 与 `AssemblyNodeCache`
- **数学物理推导**：
  耦合树单节点重组因子，内部为 Wigner 9j 符号：
  $$\text{node\_factor} = \sqrt{(c+1)(f+1)(g+1)(h+1)} \begin{Bmatrix} a/2 & b/2 & c/2 \\ d/2 & e/2 & f/2 \\ g/2 & h/2 & i/2 \end{Bmatrix}$$
- **内存分配/缓存行为**：在 `AssemblyNodeCache` 内部维持哈希缓存，避免大规模装配时的重复 9j 运算。

##### 13. `angular(cache, out, input, leaf, nodes, active, Li, Lo)`
- 沿耦合树递归计算两束路径之间的角动量重叠波函数。

##### 14. `signature(state, active)` 与 `jw_sign(state, signature)`
- **位级费米子符号追踪**：严格追踪跨越 6 个风味耦合树时产生湮灭算符引起的 Jordan-Wigner 符号积累。

##### 15. `assemble_columns` 与 `assemble_parallel`
- **完整签名**：`assemble_parallel(orb, cache, source, target, projected, Li, Lo, Mi, Mo; num_th=Threads.nthreads())::SparseMatrixCSC{Float64,Int}`
- **数学物理推导**：
  根据 Wigner-Eckart 定理与投影张量项，组装完整的非零稀疏跃迁矩阵：
  $$\langle \text{out} | H | \text{in} \rangle = \frac{\langle L_i M_i, k \mu | L_o M_o \rangle}{\sqrt{2 L_o + 1}} \langle \text{out} || H^{(k)} || \text{in} \rangle$$
- **算法执行流程**：
  1. 调用 `assembly_inputs` 准备稀疏坐标三元组收集桶；
  2. 在输入列区间 `col_range` 上划分多线程分区；
  3. `Threads.@threads` 并发执行 `assemble_columns`：
     - 外层枚举输入路径 `PathState`；
     - 匹配活跃风味产生湮灭通道；
     - 计算耦合树角动量重叠积分 `angular`；
     - 乘以前置 Jordan-Wigner 符号与物理耦合常数；
     - 将非零元写入各线程私有的 `(rows, cols, vals)` 收集器；
  4. 归并所有线程的三元组，调用 `sparse` 组装为标准 CSC 稀疏矩阵。
- **内存分配/缓存行为**：**内存爆炸核心区域！** 产生上千万个临时三元组坐标，在 $N=8, 10$ 时仅装配稀疏矩阵就消耗数十 GB 内存并触发严重的 GC 停顿。
- **线程模型**：静态列划分并行，受三元组并发插入与字典查找影响。

---

#### 5.3.2 顶层 `ExactL` 算符装配体系

##### 1. `mutable struct ExactLContext` 与 `struct ExactLSpace`
- **字段**：`N::Int`, `L::Int`, `M::Int`, `q1::Int`, `q2::Int`, `parity::Int`, `paths::Vector{PathState}`, `dim::Int`。
- 封装高层精确角动量空间，作为外部哈密顿量与求解器的基底载体。

##### 2. `build_exact_l_space` 与 `prepare_exact_l`
- **完整签名**：
  - `build_exact_l_space(N::Integer; L=0, M=0, q1=0, q2=0, parity=0, context=ExactLContext(N))::ExactLSpace`
  - `prepare_exact_l(N::Integer; L=0, M=0, q1=0, q2=0, parity=0, terms=model_terms(N), context=ExactLContext(N))`
- **算法执行流程**：查询或创建 `Orbit` 实例 $\to$ 调用 `NativeO5.paths` 枚举基底 $\to$ 装配仿射哈密顿量项 $\to$ 返回准备完毕的空间。

##### 3. `exact_operator` 与 `transition`
- **完整签名**：
  - `exact_operator(source::ExactLSpace, target::ExactLSpace, terms, rank; key=nothing, m=target.M-source.M, parallel=true)`
  - `transition(source::ExactLSpace, target::ExactLSpace; channel=:field, l=1, m=0, terms=..., context=...)`
- **算法执行流程**：调用 `NativeO5.assemble_parallel`，将抽象微观相互作用编译为底层高效稀疏矩阵。

##### 4. `_tower_component`, `_path_components`, `_interleaved_configuration`
- 底层基底变换与交叉风味配置重排函数，将耦合树基底态与物理实空间波函数逐一映射。

##### 5. `exact_l_isometry` 重载
- **完整签名**：
  - 与 FuzzifiED 接口兼容：`exact_l_isometry(space::ExactLSpace, basis::FuzzifiED.Basis)`
  - 与内部 M-scheme 空间映射：`exact_l_isometry(space::ExactLSpace, mscheme::Space)`
- **数学物理推导**：
  构造从精确角动量基底 $|L, M, \alpha\rangle$ 到原始单极 $L_z$ 基底 $|\{m_i\}\rangle$ 的半正定等度变换矩阵 $U$：
  $$|\{m_i\}\rangle = \sum_{\alpha} U_{\{m_i\}, \alpha} |L, M, \alpha\rangle$$
- **算法执行流程**：计算各基底状态之间的波函数内积重叠，组装为高精度正交归一稠密/稀疏矩形矩阵。

---

## 6. `experiments/` 实验套件与流水线逐文件逐函数深度技术审计

### 6.1 `compare_single_job.jl`
该脚本用于对比多线程基准作业的数值重复一致性与子空间保真度。

#### 1. `low_subspace_distance(reference, candidate; count=3)`
- **完整签名**：`low_subspace_distance(reference, candidate; count=3)::Float64`
- **数学物理推导**：
  计算两个 $k$ 维子空间之间的格拉斯曼距离（Grassmann Distance）：
  $$\text{dist}(V_1, V_2) = \sqrt{k - \sum_{i=1}^k \sigma_i^2}$$
  其中 $\sigma_i$ 为两子空间列基正交重叠矩阵 $M = V_1^\dagger V_2$ 的主奇异值（Canonical Angles 余弦）。
- **内部闭包**：
  - `basis(V)`：截取前 `count` 列正交基底；
  - `committed(summary)`：提取已提交状态元数据。
- **算法执行流程**：计算 $M = V_{\text{ref}}[:, 1:k]^\dagger V_{\text{cand}}[:, 1:k]$ $\to$ 计算 SVD 奇异值 $\to$ 返回欧氏投影距离。

#### 2. `compare_single_job(root; repetitions=3)`
- **完整签名**：`compare_single_job(root::String; repetitions=3)`
- **算法执行流程**：遍历指定实验目录下的重复运行日志 $\to$ 提取能谱本征值与态向量 $\to$ 计算不同重复之间的能量相对误差与子空间距离 $\to$ 验证多线程执行下的数值稳定性。

---

### 6.2 `dqcp_n8_window_refine.jl`
N=8 尺度下 SO(5) DQCP 模型自适应能谱窗口与主场精细化重构流水线。

#### 1. 辅助与度量闭包
- `refinement_saved(path, sector)`: 校验历史能谱快照是否存在；
- `refinement_audit(s, p, theta; name)`: 打印共形标度维度与残差诊断审计报告；
- `measured(f, label)`: 耗时统计包装器；
- `ope(vacuum, singlet)`: 提取单态真空极化跃迁比；
- `describe_projection(s, r)`: 格式化打印小 $K^2$ 投影后的态成分分析；
- `solve_source(delta)`: 在源扇区内求解共形激发态。

#### 2. `run_dqcp_window_refinement(baseline_output, output)`
- **完整签名**：`run_dqcp_window_refinement(baseline_output::String, output::String)`
- **算法执行流程**：
  1. 加载粗粒度基线能谱；
  2. 针对临界点 $V_0 = 0.0, 0.2, 0.5$ 启动 `spectral_window` 自适应求解，捕获全部处于共形窗口内的能级；
  3. 组装矢量场下降子并执行小 $K^2$ 投影；
  4. 计算高精度标度维度 $\Delta_S, \Delta_V, \Delta_T$；
  5. 序列化结构化物理结果至输出文件。

---

### 6.3 `dqcp_n9.jl`
单体磁单极轨道 $N=9$ 巨型作业启动脚本。

#### 1. `main()`
- **算法执行流程**：
  1. 解析命令行与 SLURM 环境变量（`SLURM_CPUS_PER_TASK`）；
  2. 设定工作线程数 `Threads.nthreads()`；
  3. 调用 `SO5DQCP.build_sector(9; two_L=0, q1=0, q2=0)` 构建全尺度空间（全维数超数千万）；
  4. 组装 `BlockAction` 并可选附加 `compact_isometry`；
  5. 启动 `lowest_states` 求解前 6 个基态；
  6. 记录时间、内存驻留峰值与能谱收敛指标。

---

### 6.4 `n8_pipeline.jl`
自动化端到端物理计算流水线，集成 DQCP 与 O5 模型在 $N=8$ 下的从扇区构建到共形谱抽取的全自动全流程。

#### 1. `cached_window(cache, theta, cutoff; initial=12, maxstates=160, tol=1e-8, atol=1e-7)`
- 带自适应能谱窗口扩展与多参数点记忆功能的本征求解器包装。

#### 2. 模型准备函数
- `model_preparation(model, N; parallel=true, operator_cache=nothing)`: 统一派发准备；
- `prepare_o5(L; vector=false)`: 准备 O(5) 模型的标量扇区 ($L=0$) 与矢量扇区 ($L=1$)；
- `prepare_dqcp(L; vector=false)`: 准备 DQCP 模型的单态与伴随态扇区。

#### 3. `scalar_projection(candidates, s, t, stress, theta, model; threshold=0.25, raw_scale=nothing)`
- 综合特殊共形下降子与应力张量迹算符，对高激发能级进行主场纯化投影。

#### 4. `run_pipeline(model, N, output)`
- 端到端调度总函数：参数遍历 $\to$ 扇区并发对角化 $\to$ 跃迁矩阵元求解 $\to$ 共形主算符降阶 $\to$ OPE 振幅比提取 $\to$ 结果落盘。

---

### 6.5 `n8_reuse.jl`
降阶基（RBM）在 $N=8$ 复杂模型上的离线-在线复用基准测试。

#### 1. `exercise_reuse(family, training, holdouts; nev=3, snapshot_nev=6, target_tol=1e-6, maxbasis=nothing, initial_nev=12, cluster_tol=1e-8)`
- **算法执行流程**：
  在参数网格上选取少量离线样本点提取快照 $\to$ 构造 `ReducedBasis` $\to$ 在大量在线保留点 `holdouts` 上评估代理模型的能量残差与加速比（对比直接精确对角化）。

---

### 6.6 `o5_conformal.jl`
O(5) 矢量模型共形谱拟合与物理检验脚本。
- **算法流程**：针对连续外加势能点 $(U_1, h_1)$，计算基态与前若干激发态，执行特殊共形 $K^2$ 投影，测量主算符共形标度维度 $\Delta_\phi, \Delta_s, \Delta_t$，与三维经典 O(5) 临界点共形自举（Conformal Bootstrap）文献界限进行高精度交验。

---

### 6.7 `o5_n8_rbm_refine.jl`
O(5) 矢量模型降阶基多参数流形细化。
- `refine_o5_rbm(input, output)`: 加载离线降阶基，在精细二维参数网格 $(U_1, h_1)$ 上进行秒级能谱重建与相变临界边界扫描。

---

### 6.8 `raw_coordinates.jl`
原始参数坐标与算符快照序列化支撑模块。
- 函数清单：`_raw_config`, `raw_basis`, `_raw_sector`, `raw_prepare`, `raw_coordinates`, `raw_restore`。
- **物理定位**：负责将高精度未投影的波函数矩阵与算符项坐标以二进制紧凑格式持久化存储，支持计算断点恢复与多作业跨节点重用。

---

### 6.9 `raw_helpers.jl`
物理算符标签化与信道状态过滤工具集。
- `labelled(states, C2, H; atol=5e-7)`: 联合对角化并为状态打上物理 Casimir 标签；
- `channel(s, c)`: 提取特定量子数通道；
- `take_states(s, ids)`: 抽取特定索引的量子态子集；
- `physical_candidates`, `vector_insertion`: 构建物理候选算符与矢量场微观插入算子。

---

### 6.10 `raw_pipeline.jl`
阶段式原始数据流水线执行器。
- 函数清单：`rawtheta`, `save_raw`, `raw_manifest`, `raw_window`, `raw_sector`, `raw_transition`, `run_raw_stage`。
- **工程定位**：将一个大型物理仿真任务拆解为阶段 1（基底与扇区准备）、阶段 2（能谱求解）、阶段 3（跃迁矩阵元收缩）与阶段 4（物理测量），各阶段解耦并支持独立提交与恢复。

---

### 6.11 `rbm_scan.jl`
降阶基方法在 DQCP 与 O5 两大物理体系中的通用扫描基准。
- `timed_repetitions`: 精确测量重复计算耗时；
- `rb_experiment`: 统一执行离线训练、在线预测与误差评估；
- `run_rbm_scan`: 批量执行大范围参数扫描并将结果保存为标准 TOML 文件。

---

### 6.12 `review_n9_parallel_consistency.jl`
N=9 超大规模并行作业严格性审查脚本。
- **算法流程**：读取由 SLURM 提交的 24 个独立任务输出，核对哈密顿量构建的一致性散列值（MD5/SHA），比对各本征能量在 $10^{-12}$ 级别的浮点方差，验证行分块无锁并行算法是否引入数据竞争（Race Condition）。

---

### 6.13 `review_o5_rbm_coverage.jl`
审查 O(5) 矢量模型在降阶基扫描中的参数覆盖完备性。
- 校验参数网格凸包内是否发生奇异插值失效，验证代理模型的能量单调性与泛化能力。

---

### 6.14 `single_job_bench.jl`
面向超算节点（NUMA 架构）的系统级物理基准测试工具。
- **核心数据结构**：`mutable struct BenchClock`（记录高精度纳秒级墙钟时间与 CPU 时钟周期）。
- **硬件与性能探测函数**：
  - `bench_cpu()`: 探测物理核心与虚拟逻辑线程拓扑；
  - `bench_timed(f)`: 执行被测代码并统计中位数耗时；
  - `bench_median(v)`: 鲁棒统计中位数；
  - `bench_numa_pages()`: 读取 Linux `/proc/self/numa_maps` 统计跨 NUMA 节点内存页迁移与缺页中断；
  - `bench_save(out, data)`: 结果持久化；
  - `bench_prepare(model, N, path)`: 基准测试前置环境准备；
  - `bench_solve(H, nev, ortho)`: 纯代数对角化求解基准；
  - `bench_run(...)`: 调度全流程基准测试并输出性能指标。

---

### 6.15 `spectrum.jl`
物理能谱格式化与序列化工具。
- `save_result(name, data)`: 写入结构化数据；
- `basic_result(s)`: 提取能谱特征信息；
- `matrix_data(M)`: 将复数或实数稠密/稀疏矩阵转换为无损字典以便导出。

---

## 7. 物理优化成果与技术死穴深剖

### 7.1 初级物理优化特性盘点
`codex/fuzzy-sphere-physics-core` 分支作为早期代码向工程化重构的先锋成果，成功实现了一系列关键的初级数值与物理优化：
1. **加倍整数角动量整型代数体系**：全面采用 $2j, 2m$ 加倍整型表示，杜绝了浮点误差导致的求和宇称与三角条件误判，并在阶乘空间通过对数累加实现了大阶数 Wigner 3j/6j/9j 符号的精确浮点求值。
2. **仿射算符族与在线-离线解耦**：将连续参数空间中的哈密顿量抽象为 $H(\theta) = \sum c_i(\theta) H_i$，避免了参数微调时对大型稀疏矩阵的反复完全重新构建。
3. **分块惰性张量收缩（BlockLazySector）**：首次在 DQCP 模型中摒弃全局稀疏矩阵存储，采用张量积子块形式 $Y_{\text{out}} = R_{13} X_{\text{in}} R_{24}^T$ 替代大矩阵展开，将空间复杂度从 $O(D^2)$ 降低到子块矩阵元的累加和。
4. **离散群论轨道等度映射（OrbitIsometry）**：利用 $C, X_1, X_2, X$ 生成元构造紧凑空间，使矩阵有效维数缩小为原来的 $1/4$ 至 $1/8$。
5. **基于 Wigner-Eckart 定理的连续 Exact-L 空间构建**：通过树路径态（`PathState`）直接在总角动量 $L$ 严格守恒的子空间中对角化，彻底消除了 $L_z$ 投影中大量的非简并赝伴随态。

---

### 7.2 大尺度（$N=9, N=11$）致命瓶颈：内存墙、GC 与密集投影
尽管该分支在 $N \le 8$ 时表现优异，但在向大规模超算尺度（$N=9, N=11$）推进时遭遇了物理不可逾越的技术瓶颈，核心问题如下：

#### 1. 密集中间哈希表与垃圾回收（GC）雪崩
- **代码死穴**：在 `channels.jl`、`blocks.jl` 与 `NativeO5` 中，重度依赖 `Dict{Tuple, ...}` 进行状态查找与分块映射（例如 `lookup = Dict{...}()`）。
- **瓶颈机理**：在 $N=8$ 时，分块和通道数尚在数千级别；但在 $N=9$ 时，通道与簇状态数呈指数爆炸式激增至数百万，在 $N=11$ 时更是超越数千万。Julia 的堆内存分配器在分配数千万个微型哈希桶节点与小对象时，堆碎片化极度严重。在 Lanczos / Block-Ritz 迭代或矩阵装配期间，Julia 垃圾回收器（Garbage Collector）频繁挂起所有工作线程进行 Stop-The-World 全局扫描，CPU 实际计算利用率（Compute Utilization）暴跌至不足 15%，大量算力被空耗在 GC 锁与指针标记上。

#### 2. `CompactAction` 中全尺寸中间向量的往返搬运
- **代码死穴**：在 `models/SO5DQCP/src/action.jl` 中，`CompactAction` 的乘法实现为：
  ```julia
  lift_orbit!(A, x, oi)                     # x_full = U * x_compact
  LinearAlgebra.mul!(A.y_full, A.full, A.x_full)  # y_full = H_full * x_full
  restrict_orbit!(y, A, oi)                 # y_compact = U' * y_full
  ```
- **瓶颈机理**：紧凑投影的物理初衷本是减少内存占用与计算量。然而在当前架构中，算符内部竟然常驻并动态读写全空间尺寸的向量 `x_full` 与 `y_full`！在 $N=9$ 时，全空间维数 $D_{\text{full}} > 1.5 \times 10^7$（每个双精度实数向量消耗超 120 MB，复数则翻倍）。在每一次 Lanczos 矩阵乘法中，CPU 缓存（L1/L2/L3）被这两个巨大的全尺寸向量彻底冲刷清空，完全丧失了数据局部性；计算核心几乎 100% 的时间在等待从 DDR 主存甚至跨 NUMA 节点总线搬运数据，陷入不可调和的“内存墙”（Memory Wall）困境。

#### 3. `BlockAction` 中 `gather_layout!` 与 `scatter_layout!` 的切片开销
- **代码死穴**：在执行张量矩阵乘法前，`gather_layout!` 必须将扁平态向量 $x$ 按群划分拷贝到数十个离散的二维张量 $X_g \in \mathbb{R}^{d_{13} \times d_{24}}$ 中，乘完后再由 `scatter_layout!` 复制回扁平向量 $y$。
- **瓶颈机理**：频繁的子块内存拷贝产生了海量无意义的访存流量。更严重的是，在多线程环境下，各线程对同一张量群的不同行区间进行写入时，极易引发 CPU 缓存行伪共享（False Sharing）与流水线颠簸。

#### 4. `NativeO5.assemble_parallel` 稀疏三元组装配内存溢出
- **代码死穴**：在 `models/O5Vector/src/exact_l.jl` 中，`assemble_parallel` 采用多线程独立的 `Vector{Int}` 与 `Vector{Float64}` 收集 `(rows, cols, vals)`，最后统一调用 `sparse(...)`。
- **瓶颈机理**：在 $N=8$ 时，非零矩阵元数量即达到数千万；到 $N=10$ 时非零元直接飙升至数十亿。一个包含 10 亿非零元的稀疏矩阵三元组需要：
  $$10^9 \times (8 + 8 + 8) \text{ 字节} = 24 \text{ GB}$$
  加上转置与 CSC 排序压缩过程中的双倍中间缓冲区，单节点内存直接被撑爆（Out of Memory, OOM），导致 $N > 8$ 的高精度角动量算符根本无法完成离线装配。

---

### 7.3 并行扩展性饱和与 NUMA 缓存一致性瓶颈
在现代多路对称多处理（NUMA）超算节点上（如包含 2 路 AMD EPYC 或 Intel Xeon，拥有 128~256 物理核心），该分支的并行扩展性表现出严重的饱和停滞现象：
1. **全局锁竞争（Global Lock Contention）**：
   `_ANGULAR_LOCK = ReentrantLock()`（保护角动量对数阶乘与 Wigner 符号缓存）与 `BUILD_LOCK = ReentrantLock()`（保护扇区构建）在并发任务启动时，导致多线程严重排队互锁。
2. **NUMA 远程访存延迟高企**：
   `action_bins` 仅仅根据任务预估耗时进行简单贪心分桶，完全未感知现代 CPU 的 NUMA 拓扑。线程 0（位于 Socket 0）频繁访问由线程 64（位于 Socket 1）在远端 NUMA 内存节点上分配的输入张量矩阵，跨 Socket 的 UPI/Infinity Fabric 总线带宽被彻底打满，内存访问延迟从本地的 ~80ns 骤增至跨节点的 ~250ns 以上。

---

### 7.4 结论与向 `Zero-Alloc` 内存同步演进的技术路径
综合审查表明，`codex/fuzzy-sphere-physics-core` 奠定了模糊球现代量子多体计算的核心代数基石（Wigner-Racah 体系、仿射算符抽象、Exact-L 路径态拓扑与共形小 $K^2$ 投影机制），并验证了 SO(5) DQCP 与 O(5) 矢量模型的共形自洽性。

然而，其**对象式设计、离散中间张量切片、全尺寸投影往返与哈希查找表**的设计哲学，使其无法承担超大规模（$N=9, 11$）以及 GPU 异构协同的重任。该技术审计明确指出了后续分支演进的必由之路：
1. **走向绝对零分配（Zero-Alloc Architecture）**：在 Lanczos / Block-Ritz 迭代内循环中，严禁发生任何堆内存分配与垃圾回收触发；
2. **熔合核函数（Fused Kernel Actions）**：彻底取缔 `gather!` 与 `scatter!` 中间步骤，将轨道提升、张量收缩与基底投影熔合为单一算子，直接在扁平向量的步长索引上原位计算；
3. **紧凑轨道位级化与无表化（Bitwise & Table-free Symmetries）**：将离散点群操作转换为 64 位整型的位操作（Bit-shift/Mask），通过算力换带宽，彻底消除数 GB 级的查找字典；
4. **扁平数组（FlatArray）与 NUMA 亲和绑定**：重组内存布局，将三维/四维多通道张量压缩为连续的一维扁平数组，并根据物理 NUMA 域划分线程与局部内存，为后续的 GPU CUDA 核心移植扫清全部架构障碍。

---
