# CPT 对当前 FS OPE 拟合的约束与低参数建议

日期：2026-10-22。仅检查原文、冻结 v0.3 数据和生产算符构造；未在此拟合 OPE，未改冻结源，未提交任务。

## 判断

当前 S 插入**消去的是 vacuum→stress 的 rank-2 通道，不是 □S**。因此仍有理论充分支持的 `1/N` 后裔与曲率修正；但是 `1/N` 不是所有有限尺寸效应的唯一来源。应把 Hamiltonian 的无关形变、局域插入的高维算符污染、归一化分母、逐 N 调参和可能的 walking 分开建立模型，然后按谱证据合并无法分辨的项。

可用于现有五至六点的低参数条件模型是

\[
f_N=F_\infty+\frac aN+bN^{-p},\qquad
p=\frac{\Delta_{S'}-3}{2}\quad\hbox{或}\quad
p=\frac{\Delta_{S'}-\Delta_S}{2}.
\]

指数由独立谱固定，不能让 OPE/Bootstrap 目标决定。这个模型的解释必须附加：存在真实固定点、该逐 N 定标路径已经压低未显式保留的 relevant/running 方向、近 `1/N` 项可以打包、所选 `S'` 项代表下一阶。它给出的是条件截距敏感性，不能仅靠小残差、回归 SE 或某个最接近 Bootstrap 的结果宣布唯一无限尺寸 OPE。

## 原始来源及用途

1. [Läuchli–Herviou–Wilhelm–Rychkov, arXiv:2504.00842v2](https://arxiv.org/html/2504.00842v2)，§3.2–3.3 的式 (17)–(23)、§5.5.1 的式 (37)–(38)、§6 的式 (39)–(40)：球面 CPT 耦合按 `G R^(3−Δ)` 缩放；曲率会改变 microscopic Wilson 系数；能级对 detuning 的导数提供独立 OPE 路径。
2. [Zhou–Hu–Zhu–He, arXiv:2306.16435v3](https://arxiv.org/html/2306.16435)，§II.3 的式 (10)–(21)、§III.5 的式 (23)–(24)、§III.6 的式 (26)–(32)：walking 的 tan(log R) 流；其 bare 参数依赖；局域密度的 primary/descendant 展开；角积分后的 OPE 后裔修正。
3. [Fardelli–Fitzpatrick–Katz, arXiv:2602.04958v1](https://arxiv.org/html/2602.04958v1)，§2 的式 (2.8)–(2.10)、§4 的式 (4.1)、(4.4)、(4.6)、(4.9)–(4.12)、附录 A：Wilson 系数的曲率展开；特别是 scalar diagonal OPE 的 `T00` 污染和归一化分母。下文将这些结构应用到 SO(5)，不是移植 Ising 的数值维度。

## 1. 本项目实际改进了什么

直接证据：

- `E:/CodeXFiles/fuzzy sphere计算优化/analysis/xy_ope_final_20261017/inputs/code/ope3.jl` 第 11–12 行说明局域算符；第 219–220 行选出 L0 的 S 和 L2 的 stress；第 247–259 行实现二条件校准。
- 第 250–253 行的 `stress_raw` 来自 rank-2 vacuum→L2 stress 边；`S_raw` 来自 rank-0 vacuum→S 边。线性方程为 `R \ [0,1]`。
- 第 254 行构造 `OS0,OS2`；第 269 行的 SSS 使用 `(OS0[iS,iS]−v0)/z_raw`。
- `.../inputs/N10/ope3.toml` 记录 `stress_null_residual=3.943076308944593e−17`、`Z_S_raw=−1`。冻结 normalization 台账中 N5–10 的 `Z_S_raw` 均为 −1。

因此两条条件是

\[
\langle\mathscr T|O_S^{(2)}|0\rangle=0,\qquad
\langle S|O_S^{(0)}|0\rangle=Z_S=\pm1.
\]

没有用到 □S 的真空边。两项算符的两个自由系数已由上述条件消耗，不能声称还单独消除了一个 descendant coefficient。`Z_S=±1` 只是有限 N 的归一化约束，并不意味着其 primary Wilson 系数不含后裔修正。

在理想 CFT 态和 leading operator expansion 下，rank-2 真空边正好测量局域 `T00` 系数，故本项目的条件是有意义的 stress 改进。有限 N 的 stress 态仍可能有混合；stress 后裔与其它允许项也可能参与 rank-2 边。因此零矩阵元不等于逐项证明整个 stress family 的 Wilson 系数均为零。

还应区分：`<vac|O|□S>` 一般连 leading S 插入本身都会贡献；若未来测量这条边，应按规范化的 S 与 □S 真空边组合隔离 descendant Wilson 系数，不能把单一矩阵元置零就解释为消去 □S。

## 2. 三类修正的推导

### 2.1 Hamiltonian 无关形变

在固定 cutoff 单位、`R²=N` 下，写无量纲 Hamiltonian

\[
\widetilde H=D+\lambda_S(R,g_N)V_S+
\sum_i \bar u_i(R,g_N)V_i,
\quad
\bar u_i(R,g)=R^{3-\Delta_i}
\left[u_i(g)+\frac{u_{i,\mathcal R}(g)}{R^2}+\cdots\right].
\]

SO(5) singlet、允许宇称的非守恒 spacetime spin-2、spin-4 等算符的 time components 也能组成球面旋转标量；精确 SO(3) 不会把它们全排除。守恒 stress 本身的积分主要改变速度，已由能标定标吸收。

对一个无量纲 OPE 估计，一阶态混合和矩阵元修正均可产生

\[
\delta f_H=\sum_i A_i\bar u_i
=\sum_i A_i u_i(g_N)N^{-(\Delta_i-3)/2}+\cdots.
\]

系数 `A_i` 不由 `f_SSS` 单独决定：OPE 的形变涉及态混合或积分四点函数。`1/√N` 只有当允许且未被改进的主导 Hamiltonian 算符维度约为 4，或有独立的 gap-1 插入污染时才自然出现；它不是普适 fallback。

### 2.2 局域插入污染及 rational 分母

以圆柱上的插入写

\[
O_S=a_1(R)\mathbf1+a_S(R)S+a_T(R)T_{00}
+a_{\partial_0^2S}(R)\partial_0^2S
+a_{\nabla^2S}(R)\nabla^2S
+\sum_A a_A(R)A+\cdots.
\]

这里 `A` 也包括允许的高 primary 的旋转标量 time components。Wilson 系数本身还有 `a_A(R)=a_A^(0)+a_A^(1)/R²+…`。对当前实、Hermitian、rank-0 的 diagonal scalar 通道，角 Laplacian 积分为零，时间二阶导数在 numerator 带 `(Δ_X−Δ_X)²=0`；在 vacuum→S denominator 却带 `Δ_S²`。于是理想 primary 态下

\[
f_{XSX}^{FS}(N)=
\frac{
F_X(\lambda_S,\bar u_i)
+t(N)W_X N^{-(3-\Delta_S)/2}
+\sum_A b_A(N)F_{XAX}N^{-(\Delta_A-\Delta_S)/2}
+\cdots
}{
1+d(N)\Delta_S^2/N+\cdots
}.
\]

这解释了三个不同的指数：

- `descendant / curvature`：`p=1`；
- 未改进的 leading `T00` 插入：`p_T=(3−Δ_S)/2`；
- 高 primary 插入：`p_op=(Δ_A−Δ_S)/2`，不是 `(Δ_A−3)/2`。

本项目 stress-null 在理想 leading order 消掉 `t^(0)`。但仍允许 `T00` 的后裔/曲率项 `p=(5−Δ_S)/2`，以及由有限 N 态混合诱导的 cross terms。□S 对应的 `1/N` 也仍然存在。

在同一 primary Wilson 系数的 numerator/denominator 比值中，纯 `a_S(R)` 的共同乘法曲率修正首先抵消；不能把它另算一份独立 `1/N`。同时，有限 N 归一化 `Z_S=−1` 是先选定了含这些效应的 N 依赖归一化，不能据此删掉 rational denominator。

当前 SSS 还有一个无需拟合的限制。冻结整数路径 N5→10 的有号序列是

\[
(0.72377109,0.32478249,0.09188108,-0.06027819,-0.16759190,-0.24773866).
\]

统一 `S→−S` 会整体反号，不会消除跨零。纯分母模型 `F/(1+c/N)` 在没有极点的区间不能跨零，因此不足以解释这六点；需要 numerator 修正或 RG 漂移。不能靠把分母极点放在数据附近来宣称 CPT 收敛。

### 2.3 曲率对 relevant coupling 的影响

例如 curvature×S 在 microscopic matching 时给 `u_{\mathcal R S}/R²`，随后 RG 给

\[
\delta\lambda_S\sim R^{3-\Delta_S}\frac1{R^2}
=N^{-(\Delta_S-1)/2}.
\]

若这条 relevant 方向没有被调参消除，它不应被误写成严格 `1/N`。只有当前定标确实把该 running 方向压低，才可把它从主模型中省略。

## 3. 逐 N 定 g_N 的含义

本项目不是 fixed bare g：`g_N` 从约 0.864、0.861 上升至 N10 的 0.9437，约束是 `2(E_stress−E0)/(E_J−E0)=3`，再以 J 定能标。这一路径必须进入 EFT 解释。

写该约束的一阶 CPT 形式

\[
0=K_S\lambda_S(R,g_N)+\sum_i K_i\bar u_i(R,g_N)+\cdots.
\]

若 `K_S≠0` 且灵敏度足够，才可消去 `λ_S` 并得到

\[
\delta f=\sum_i\left(A_i-A_SK_i/K_S\right)\bar u_i+\cdots.
\]

因此定标通常只去掉一个线性组合，并不去掉全部 irrelevant correction。若 `K_S` 很小，约束还可能对该 running 方向不敏感。2306.16435 的 leading walking 分析特别指出 conserved-current 对 singlet 的一阶响应受保护性约束抑制，进一步说明不能仅凭锚定 J/stress 就认定 `λ_S=0`。

还存在 `u_i(g_N)`、`a_A(g_N)` 随 bare 参数变化的问题。只有渐近地 `g_N→g_*`，且这些 Wilson 系数平滑时，才可将它们当常数振幅加更高阶修正。当前六点不能自行证明该前提。

## 4. Walking 与无限尺寸截距

按照 2306.16435 所用变量，最低阶流是

\[
\frac{d\lambda}{d\log R}=-\alpha(\lambda^2+y^2),\qquad
\lambda_N=y\tan\!\left[
\arctan\frac{\lambda_0(g_N)}y
-\frac{\alpha y}{2}\log\frac N{N_0}\right].
\]

其 `λ0(g)` 的 bare 匹配在论文 §III.5 用有理函数 ansatz 表示。**本项目 g_N 每 N 变化，故不能把相位固定成一个常数后直接拟合 `tan(B log N+C)`。** 单条六点路径同时拟合 bare 映射、tan 流、OPE 响应和污染分母，会严重过参数化。

对 OPE 至多可作局域 CPT 展开 `F_X(λ)=F_X,0+A_X λ+…`；近 complex fixed point 时这是有限 walking 窗口的量，不是已证明存在的真实 `N→∞` 极限。对 SSS，近边际 beta-function 的 quadratic coefficient 与其三点系数有关，但不能据此把完整 OPE 的漂移机械等同于某个 dimension 的 tan 曲线。

若 running coordinate 已由独立谱 CPT 拟合得到，可以拟合

\[
f_N=F_{\rm ref}+A[\lambda_N-\lambda_{N_{\rm ref}}]+B/N,
\]

或在小窗口中用独立、未被锚定的 `Δ_S(N)` 作为其一阶 proxy。此时应报告 `F_ref` 及有限窗口漂移；不要称作 infinite-size CFT OPE。没有独立 running coordinate 时，log N 也只能是探索性形状，不能升级为理论确定的主拟合。

## 5. 当前谱给哪些指数候选

以下只用冻结 `primary_tracks.csv` 的 N10 值作可复核尺度估计，**不把既有 1/N 的谱截距循环当成精确理论维度**：

| 候选 | N10 的 Δ | 由该机制得到的 p | 证据限制 |
|---|---:|---:|---|
| S | 2.831338019 | curvature×S: 0.915669009 | residual running 未独立测定 |
| S′：T0003，singlet spin0 | 5.904197056 | Hamiltonian: 1.452098528 | 六尺寸、κ 稳定；Δ 仍是 finite-N |
| 同一 S′ | 同上 | local insertion: 1.536429518 | 还需其 O_S overlap 非零 |
| T′：T0006，singlet spin2 | 4.874133518 | Hamiltonian: 0.937066759 | κ 稳定性未全通过 |
| C：T0010，singlet spin4 | 4.906899752 | Hamiltonian: 0.953449876 | κ 稳定性未全通过 |
| stress 的 gap-2 后裔 | 5（若 CFT） | insertion: 1.084330991 | leading stress-null 不消整族 |
| S 的 gap-2 后裔 | Δ_S+2 | insertion: 1 | 系数未由 null 条件置零 |

这些近 1 的候选可以解释把 leading correction 打包成 `1/N` 的实用性，但不能证明其唯一来源，更不能证明 S′ 是整个 Hamiltonian 中唯一的 leading irrelevant operator。Hamiltonian S′ 导致的态混合与 residual stress 污染的乘积还可产生

\[
p_H+\frac{3-\Delta_S}{2}
=\frac{\Delta_{S'}-\Delta_S}{2}=p_{op},
\]

因此即使识别某个幂，也未必能用单条 OPE 曲线区分其机制。

对 V/T 插入应分别使用其自身 next primary 的同表示维度差，而不是把 S′ 的 operator gap 套给所有通道。只有 Hamiltonian perturbing spectrum 才是各插入通道共享的指数来源。

## 6. 五至六点的可识别性与建议

N5–10 的 `log R` 范围仅 0.3466；N6–10 更只有 0.2554。仅比较设计函数、不拟合 OPE，N6–10 上 `1/N` 与以下基函数的 Pearson 相关系数为：

- `N^−1.452098528`：0.9994403；
- `N^−1.536429518`：0.9992144；
- `N^−0.915669009`：0.9999802。

所以一个小残差不能区分这些机制。三参数配五点只有两自由度；确定性数值误差很小也不等于剩余 CPT 项很小。不要同时释放 exponent、numerator 两种幂、rational denominator 和 walking 参数。

建议冻结比较以下有限模型，而不是从与 Bootstrap 的接近程度选优：

1. `M0: F∞+a/N`：两参数 leading benchmark，有后裔/曲率根据，但不能独占解释。
2. `MH: F∞+a/N+b N^−pH`：三参数，`pH` 从独立 S′ 谱固定；解释为条件 Hamiltonian sensitivity。
3. `MO: F∞+a/N+b N^−pop`：三参数，`pop` 从独立 same-rep gap 固定；解释为条件 operator-contamination sensitivity。
4. `MR: (F∞+a N^−p)/(1+c/N)`：三参数的 rational sensitivity，仅在 denominator 没有近极点且修正系数处于受控区间时使用。不要与 MH/MO 的额外自由 numerator 幂一起加入。

`M0/MH/MO/MR` 的差别、删窗结果、谱指数的不确定性，应作为模型条件敏感性展示，不能通过任选一个模型消除。若剩余 running 无法排除，主报告应保留 finite-N 和 finite-window 结果；所谓 `F∞` 明确标注“真实固定点且 relevant/running 方向已调去时的条件截距”。

最有用的后续独立输入是：允许 singlet spin0/2/4 无关 primary 的可靠 Δ 与身份；O_S 对 S、其 scalar descendant、stress 及高 primary 的 vacuum overlaps；同一 N 下绕 g_N 的少量独立谱 detuning，用以测 `K_S` 和 running coordinate；以及归一化 numerator/denominator 的单独 N 依赖。它们分别约束指数、污染振幅和定标路径，不能用 Bootstrap 目标代替。

