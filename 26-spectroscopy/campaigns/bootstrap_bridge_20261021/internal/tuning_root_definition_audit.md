# 耦合零点、选态与临界性含义的独立审计

日期：2026-10-23。范围：实际 Tcc v0.2.7 Git 对象、Zhou v0.0.5 求根代码与 N12 收据、冻结配置、现有独立 raw-energy 检查。没有修改冻结源、重新求谱或提交集群任务。

## 最强可验证结论

1. 未发现 F 定义或共同能标的错误。实际求的是
   \(F(g)=2(E_{\rm stress}-E_0)/(E_J-E_0)-3\)。这里 stress 为 SO(5) singlet、spacetime L=2；不是内部 14 表示的 T，也不是整个 L=2 块的最低能态。
2. N5–12 保存能量独立重算均满足既定 `|F|≤1e−5`；最大 `|F|=7.29038e−6`。因此现有证据不支持“代码根本没把所定义的零点调到”的猜测。
3. N12 有实际变号括区、独立种子/求解器复核与近邻态重叠收据，不是只把最终 delta 列重标为 3。其局部 secant 斜率约 −0.21491，没有显示数值上的平根奇异。
4. 达到 F=0 只证明有限 N 的谱匹配；它不能独立证明真实临界点、`g_S=0`、所有无关形变已消除或没有 walking。代码自己的 claim 也仅限 finite-N gap matching。
5. 选态是每个 g 在指定 C2 扇区内按能量重新取最低态；overlap 是连续性检验，不是保持一个固定 diabatic 本征分支的定义。PH parity 不在 root 筛选条件中，须另作后验检查。局部连续性和最终谱间隙不能证明整个耦合范围没有交叉或根唯一。

## 1. 实际读到的源对象

生产 tag `Tcc_v0.2.7` peel 到 commit
`232da369f399e6ec09574dc5f1a67df1e6352a6a`。实际工作树没有该历史 Tcc 子目录，因此用只读 `git show refs/tags/Tcc_v0.2.7:<path>` 读取，避免把其它当前分支文件当成生产源。

| Git 路径 | 核对位置 | SHA-256 |
|---|---|---|
| `Tcc_v0.0.1/src/model.jl` | `H(g)=H_den−g H_pair`、`set_g!` | `4a5144bb39250e1f29cff4ae54cb6af4ecaca91157d054d422392fbc66834068` |
| `Tcc_v0.0.1/src/tuning.jl` | target、求根、选态、final validation | `ab09d832a7eaba3daabd2e323b58060b2677ab1a697726ac70bb4918c55cb752` |
| `Tcc_v0.0.1/src/pipeline.jl` | 第131行 `tuning_F`；summary 共同能标 | `ed65341f99dbfce36f3d42e43542aaf1d92b57107d71b8bdeb660ff44f69e783` |
| `Tcc_v0.0.1/test/regress.jl` | 第231–247行 tune→full-spectrum 回归代码 | `8d229d75387067404e624c186f565286acfd9b818c3b68839d54c302ab2c6f9c` |

同时检查现存文件：

- `E:/CodeXFiles/fuzzy sphere计算优化/zhou_v0.0.5/code/coordinator.py` 第66–115行：实际 Python root controller；第385–398行：独立 final checks。
- 同目录 `sector_worker.jl` 第10行 target；第125–176行 selected_state：C2、residual、window guards。
- `.../zhou_v0.0.5/physics/so5_g_scan.jl` 第44–46、264–334行：较早 scanner 的选态、目标和明示限制。
- `.../zhou_v0.0.5/physics/v004_locked_g_scan.jl` 第69–142、257–319行：locked scanner 的门槛和 root controller。
- `.../zhou_v0.0.5/n12_gstar_20261008/code/run_tuned_spectrum.jl`：这是在已选 g 重新求谱的 runner，不是独立求 g 的主 controller。其第304行以后仍用 L2/C2=0 筛 stress candidate。

N12 `selected_g.json` 记录的 `coordinator.py / launch_worker.py / sector_worker.jl` 三个代码 SHA 与现存文件逐字节计算相符。

## 2. 目标态究竟如何选

Tcc `tuning.jl` 第14–16行固定：

| 名称 | segment (sA,sB) | L | SO(5) C2 | 能量次序 |
|---|---|---:|---:|---|
| ground | (0,0) | 0 | 0 | 此 C2 内最低 |
| current | (0,1) | 1 | 3，即 10 表示 | 此 C2 内最低 |
| stress | (0,0) | 2 | 0，即 singlet | 此 C2 内最低 |

`tune_state` 第99–118行先求低能窗口，再筛 `|C2−target|≤1e−5` 且 C2 residual≤1e−6，选 `first(ids)`。窗口按能量排序；要求目标上方仍有 guard、末端简并簇闭合、下方态的 C2 已解析，H residual/orthogonality 也须通过。对角 segment 可在 exchange X=+ 子空间求解，这是内部交换标签，不能当成 PH parity P=+。

`pipeline.jl:tuning_F` 与 OPE 所用目标定义相同；`ope3.jl` 第198–199行先取相同 E0/EJ，令 `alpha=2/(EJ−E0)`，第220行同样选择 L2/C2=0 的最低态。

具体反例可排除“取整个 L2 最低态”的解释：N12 final receipt 中，L2 最低能 `18.3703886948` 的 C2≈2，未被当成 stress；实际选 index2，能量 `18.9645886541`、C2≈0。内部 T14 则是 C2=5、L0，N12 的 delta≈1.46950。

### 分支与 parity 限制

每次 g 改变都按同一量子数内的最低能重新选，不按与上一点 overlap 最大来固定本征支。较早 `so5_g_scan.jl` 甚至明确写出 rank 可能在同标签 crossing 时切换。当前 controller 接受点还需最近 distinct-g 的三锚 overlap≥0.95，足以强力支持所选根附近的局部连续性，但未排除较远处同 C2 分支交叉。

root target 没有 PH parity 条件；该量应从 parity 后处理逐态核对。N12 当前独立 raw 表对物理 parity 标记为 unresolved，因此不能写成“已证明 N12 stress 是 P+”。这是一项尚待身份补全的检查，不构成已有 C2/能量选态错误的证据。

代码只承诺 ground 是指定 `(0,0,L0,C2=0)` 的最低态。独立 raw 表中它也是所有已保存态的最低能；这与已保存窗口内的真空身份相容，仍不是对所有未计算扇区的严格全局证明。

## 3. 同能标与所谓“恒等操作”

共同能标为

\[
\alpha(g)=\frac2{E_J(g)-E_0(g)},\qquad
\Delta_i(g)=\alpha(g)[E_i(g)-E_0(g)].
\]

所以 `Δ_J=2` 是能标定义，而 `Δ_stress=3` 是另外通过 g 求解的条件。对任意共同仿射变换 `E_i→aE_i+b`，F 不变；仅改变单位不能使一个非零 F 变零。

因此 F=0 是一个非平凡的有限 N 谱匹配条件，可能在允许区间根本没有解。接受 g 后，`Δ_stress≈3` 已是定标输入，不能再充当独立验证 CFT 的证据。

保存 raw-energy 复算见本桥 `internal/tuning_raw_energy_audit.json`，其中 N5–12 的最大 |F| 是 `7.290377092239453e−6`。这也验证 summary/OPE 共同使用 current 能标，没有把 stress 单独缩放、再用另一套 J 能标混算。

## 4. root controller 的实际保证与测试范围

Tcc `find_root` 与实际 Zhou Python controller 都维护变号括区；在边界和 distinct-g 次数预算内，用受保护割线更新，必要时二分。停止条件同时要求：

\[
|F(g_{best})|\le10^{-5},\qquad g_b-g_a\le10^{-4}.
\]

只有 F 小、括区仍宽时，会主动在 best 两侧缩小括区。预算耗尽或没有 signed bracket 会报错。之后还进行 distinct-g overlap 和独立 final 求谱检查。

Tcc 版本用 final seed offset 7919，要求 final F 再次过门、final/main 三锚最大能差≤1e−7。N12 实际 Python controller 同时做 independently seeded ordinary final 与 locked final；原始 H 的 residual、C2、正交、上窗口 guard 分别检查。

这里有两个必须区分的“root test”：

- `analysis/scientific_audit_v1_20261019/tools/root_audit.py` 的 root 指审计目录根。其 `tests/root_tests.json` 中21项测试覆盖拟合、来源、缓存/路径等，**没有测试数值求根 F、括区或根身份**。不能以它通过来证明 gstar root。
- `zhou_v0.0.4/code/tuning_root_test.jl` 确实抽取 controller loop，用 exact initial/near/left/right root 和无根 scalar oracle 回归；保存 log 显示通过。它检查控制逻辑，不替代物理本征求解和分支证据。Tcc `test/regress.jl` 还包含 tune 后重新求 full spectrum、复现 F 的物理测试代码；本轮没有重新执行该计算。

N5–10 冻结 `coverage_run.toml` 是固定 g 的后续生产 replay，例如 N10 为 `g=0.9437`，没有 `[tune]` 段。其重算 F 已通过；但这不能自动补全每个尺寸原始 root search 的完整日志。controller 的设计门槛与每次历史运行的收据是不同层级的证据。

## 5. N12 的局部根灵敏度

现存 `.../n12_gstar_20261008/receipts/selected_g.json` 给出：

\[
g_a=1.0091893457693275,\quad F_a=+6.52761276764835\,10^{-6},
\]
\[
g_b=1.0092383457693275,\quad F_b=-4.0030589980588616\,10^{-6}.
\]

括区宽 `4.9e−5`，三锚 distinct-g overlap 均高于 `0.99999999988`。独立 final 求谱 F=`−4.0030589514e−6`；ordinary/locked 与 fresh ordinary 的能差约 `1e−13`、同点 overlap≈1。

由端点直接得局部割线估计

\[
F'(g)\simeq-0.2149116687,
\quad g_{\rm linearized\ zero}\simeq1.00921971924.
\]

选择的 g 比该局部线性零点高 `1.86265e−5`；既定 F 容差换算成局部 g 容差约 `4.65e−5`，与括区相容。线性零点只用于说明现有误差尺度，不应在没有新谱计算时替换已冻结 g。

根处一般有

\[
F'=\frac{2E_T'-3E_J'+E_0'}{E_J-E_0},\qquad
E_i'=-\langle i|H_{\rm pair}|i\rangle.
\]

这给出独立 Hellmann–Feynman 检验方法。当前上述数值斜率来自保存 F 端点，不是已测 HF 期望值。要称为 HF 验证，需要三锚的 H_pair 对角期望，并核对其与割线/中心差分一致。

根处对三个能量的误差灵敏度分别约为 `(2,−3,1)/(EJ−E0)`。当前约1e−13的 H residual 与1e−6的 F 停止残差之间有很大间隔；因此小非零 F 主要体现既定 root stopping tolerance，而非已显示的 eigensolver 精度不足。

但是 `δg` 小不自动保证任意 OPE 的 `δf` 小；若要判断该 root tolerance 对 SSS 的影响，还需独立 `∂f_SSS/∂g`。

## 6. 单个 F=0 在 CPT 中能说明什么

在近 CFT 的共同速度单位下，写真空相对能量

\[
e_J=2+2\delta v+\sum_k\lambda_k\mu_{Jk},\qquad
e_T=3+3\delta v+\sum_k\lambda_k\mu_{Tk}.
\]

其中 `μ` 已包含 vacuum subtraction。对比值展开：

\[
F=\frac{2e_T}{e_J}-3
=\sum_k\left(\mu_{Tk}-\tfrac32\mu_{Jk}\right)\lambda_k
+O(\lambda^2).
\]

共同速度项抵消。令 `K_k=μ_Tk−3μ_Jk/2`，F=0 至多约束一个组合

\[
K_S\lambda_S+\sum_{i\neq S}K_i\lambda_i+\cdots=0.
\]

只有在唯一重要形变是 S 且 `K_S` 非零并有足够灵敏度等额外条件下，才可将该条件解释为一阶的 `λ_S=0`。多个 irrelevant/curvature 项可以与 relevant/running 项抵消，也可能主要调掉某个无关组合。因此“root 求准”与“位于真临界流形上”不是同一个待检验命题。

[2306.16435 §II.3](https://arxiv.org/html/2306.16435) 采用 stress/current 定标讨论 walking，并在式 (11) 脚注指出其近 complex-CFT 分析中 current 的一阶 singlet 响应受 im-reflection/protected-dimension 约束。该论证不能推广成任意 CFT/任意 relevant S 都有 f_JJS=0；在此足以提醒我们，不能先验把该锚定当作对 running coupling 的强灵敏测量。该文的 walking 图景本身也说明 finite-size stress/current matching 可以与无真实实轴固定点并存。

## 7. 现有独立物理信息及必要剩余检查

现有跨家族后裔间隔、非锚定态的 generator 范数和谱组织支持一个有限尺寸近共形窗口；已审计 report 中 φ/T 的生成元范数比趋近1是有用的交叉检查。S 的生成元归一化、J/stress 的目标维数是输入。最低态 `K≈0` 还可能受降能窗口和量子数可达性限制，应优先看未被锚定的后裔关系、shortening、跨家族 Ward 一致性。

已有 Ward 比值在 N10 仍有明显通道差，后裔间隔也并非精确整数。这些说明有限尺寸形变尚存；它们不能单独归因于“g 根错了”，也不能被 F 已调零抹掉。

尚需的检查按问题对应如下：

1. **根的数值稳定性**：补齐各 N 的实际括区、近邻重叠和历史 receipt；在所选根附近测 HF/中心差分。无需把所有 N 的 g 随意重新调一遍。
2. **身份/分支**：核对 J/stress 物理 parity、低能同 C2 候选间隙和邻近 g 的连续性；N12 parity 当前未完成。不同 branch/pseudo-critical point 的全局排除需要更宽耦合扫描。
3. **是否 λS≈0**：用至少另一组未被定标的谱/后裔差及其 detuning 响应做多耦合 CPT；先测 `K_S`，而不是把 F=0 当成其结果。
4. **真实临界性**：比较未被逐 N 锚定的 dimensionless observables 的 size flow、交叉/step-scaling，以及独立 Ward/shortening、序参量/相关长度证据。一个能隙比不足以区分真实固定点与 walking。
5. **是否影响当前 SSS**：以实际根误差区间测 `∂f_SSS/∂g`，区分 root stopping error、算符污染、调参路径与拟合形状。当前尚无证据把大的 OPE 外推模型差异归因于约1e−5的 g 截断。

因此本轮合适的结论是：所定义的 finite-N root 已有强数值复核；真实临界性与 remaining running coupling 的判定仍需独立可观测量。现有证据不支持先验宣布“fine tuning 已经调坏”或“已经证明真临界”。
