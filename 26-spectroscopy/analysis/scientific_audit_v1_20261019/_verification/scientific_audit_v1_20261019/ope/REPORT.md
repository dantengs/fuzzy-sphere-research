# OPE 独立科学审查 v1

日期：2026-10-19。主范围为 N=5–10；N=11 仅用于旧源态裁尾比较与来源辨析。审查输出只写入本目录。没有更改旧结果、提交作业或重新调参。

本审查独立构造球谐积分、SO(5) 低表示 STF 不变量和 16 维局部 Fock 代数；不调用 `code/ope.py`、`safe_cg.py` 或旧验证脚本。高表示检查仅把 `trusted_reps_numeric_v1.npz` 的数值基当作输入，明确使用 `allow_pickle=False`，然后重新计算生成元、Casimir 和交换作用。此处没有把已有“通过”文件当作科学证明。

先运行 `oracle.py` 的 24 个正负夹具，全部通过后才处理正式矩阵元。夹具覆盖正确/错误/遗漏归一化、零归一化、漏球谐因子、错表示维数因子、PH 禁戒、PH 未定、未定重数、未证奇秩 tensor、带符号 S 真空减除和稀疏拟合。算术容差统一为 `1e-10 max(1, |expected|)`。结果见 `fixtures.json`。

## 结论与判定

| 断言 | 判定 | 证据与适用范围 |
|---|---|---|
| canonical-I 标量×标量→自旋 l 的球谐因子为 sqrt((2l+1)!!/l!) | 已验证 | 独立 STF/Legendre 积分；l=0…8 正向夹具均通过。只适用于两个标量外腿及明确的同一球谐模式规范。 |
| λ3j=sqrt(dim Z) λiso | 已验证 | 单位等距 CG 的总 Frobenius 范数平方为 dim Z。重数一时模长可作排列比较；有符号比较还需相位。 |
| λtrace=λ3j/K，K551=√5、K5514=√14 | 已验证 | 新建 14 个正交 STF 矩阵直接完整缩并；另得 K141414²=189/10。 |
| 普通实数 CG 模长足以给所有 diagonal-T 的 canonical 有符号系数 | 错误 | 内部 signed CG 随 SO(4) 分量改变符号；107 行需明确分量符号，详见下文与受影响行 CSV。 |
| fH=√(15/8)r，λI=2 fH | 已验证 | 新做张量/球谐积分，并视觉核对 SO(5) 论文 C1/C4/C17/C21 及 Ising 论文 S11–S17。 |
| 绝对 stress 系数可直接乘 √5/14^(1/4) | 错误 | 14 只能从以 vvt 为分母的比值或另行指定的场规范进入；绝对 singlet stress 系数本身不含内部 14。 |
| stress 在目标 bootstrap 中的 b2 已知为 1 | 未核实 | 内部 CG 与四点张量不能固定时空 block 的归一化；未取得该 block 的明确等式。 |
| S 的 PH 奇部满足 dodd=8 podd；须用 S_even | 已验证 | 新的局部 Fock 算符代数与 2245 条正式 fullQ 异宇称行交叉核对。 |
| 真空减除为对任一正规化对角态减去 ⟨0∣S∣0⟩ | 已验证 | 恒等算符矩阵元为 δXZ；对 half 正规化局部投影态也相同。其场符号仍须保留 ZS 与既定 S 相位锚。 |
| odd-T 的全局物理插入已由旧跨 sector JSON 充分证明 | 未核实 | 当前 fullQ 仅有两组严格纯态跨 sector 对照，其中一组能区分正负组合；不能把有限窗口内部协变升级为所有 N、所有混合态的时空/PH/primary 证书。v1 应保守关闭全局物理发布，保留诊断值。 |
| 两种插入路线已因规范对齐而相等 | 错误 | 在同一 trace 规范下仍有明确差异；这是有限 N 插入内容、后继场混合等物理系统问题。 |
| 所有未定重数可视为禁戒或零 | 错误 | 35×14→35 有两份，81×14→81 有两份；35×35→14 的两份均为交换对称，Bose 条件也不消除重数。 |
| N5–10 拟合就是已认证连续 CFT OPE 及完整物理误差 | 需限定 | 数值拟合、规范、态身份、插入混合及极限模型是不同层次的证据。根审查负责全拟合算术，本子审不重复全部拟合。 |
| 旧 620 条记录可凭纯态回归测试整体宣称可靠 | 错误 | 13754 条旧整数矩阵行中有 804 条在 fullQ 重算后超过审查容差改变；另增加 3985 行。 |
| N11 源数据与算符计算全链均为 v0.2.7 | 错误 | 最新分阶段 producer manifest 显示 basis 为 v0.1.16（e772bab9），spectrum、targets、KK、summary、OPE 均为 v0.2.7（232da369）。应保留真实的跨阶段来源限制；不能从 `supp_v0116` 目录名推断 spectrum 生产版本。 |

## 球谐和内部不变量的一阶原理

取三维单位 m=0 STF 极化 E_l。令 N_l²=l!/(2l−1)!!，则 E_l:n^l=N_l P_l(cosθ)。对通常单位正规化 Y_l0 和 Y_00 积分，标量×标量→自旋 l 的矩阵元比为

`r_l = λ_I N_l / sqrt(2l+1)`，

因此 `λ_I = sqrt((2l+1)!!/l!) r_l`。`oracle.spin_factor()` 实际用 Gauss–Legendre 积分获得该系数，而不直接调用发布代码的乘积公式。其适用前提是有限 N 微观插入的球谐与真空锚采用相同模式规范。该公式不会证明一个能量邻近态是 primary，也不会处理多个 spinning 外腿。

对内部 SO(5)，令 `U: Z→X⊗O` 是单位等距嵌入，`U†U=I_Z`。则 `||U||²_F=dim Z`，单位三腿不变量为 `U/sqrt(dim Z)`，立即得到 λ3j=sqrt(dim Z)λiso。在一维不变量空间中，排列只改变相位，所以模长可比较；有符号排列一致性仍需额外相位证书。

本次另外新建了 14 个正交、无迹对称 5×5 矩阵 E_A。完整缩并 `v_i v_j E_Aij` 的范数平方为 14；`δij` 为 5；`tr(E_A E_B E_C)` 为 189/10。由此得到 K551=√5、K5514=√14、K141414=4.34741302385683。选择 G=diag(−1,−1,−1,−1,4)/√20，以及 SO(4) half/(1,1) 的显式复极化，17 个独立 CG 模长与冻结表相符。该验证不依赖旧 `safe_cg` 的本征向量选择。

对九个已保存表示，本次重新施加十个基本 SO(5) 生成元并计算 Casimir；正交性与 Casimir 残差均低于 1e−10。再对 5×5、14×14、35×14、81×14 重新对角化 Casimir，得到 35×14→35 的 70 维目标空间和 81×14→81 的 162 维目标空间。对 35×35 的 C2=5 空间施加交换，得到两份对称 14、零份反对称 14。不能用一次 scalar division 解析这两个独立 OPE。数值证据在 `geometry_checks.json`。

## stress、current 与 bootstrap 的不同换算

采用 canonical-I 两点函数的 spin-2 单位态，取 Q=diag(−1,−1,2)/√6。其角向三点矩阵元为 `λ_I(3cos²θ−1)/√6`。直接球谐积分给

`r = √(2/15) λ_I`，即 `λ_I=√(15/2)r`。

SO(5) 原论文 C4 的 `H=(x²/2) z1·I·z2`，C1 使用 H²，所以相对于标准 I_STF 两点张量其系数是 1/4。C2 三点仍使用未附同样 1/2 的 V²，因此 `T_I=2 T_H`，`λ_I=2f_H`；C21 正好给 `f_H=√(15/8)r`。C15 的 Thomas derivative 分量正规化不能再当作另一个补偿因子乘一次。Ising S17 又独立印出 `r=√(2/15)λ=√(8/15)f`。本次已将这些整页渲染并视觉检查，PNG 保存在本目录。

当前 N10 primitive `|M20|=0.024217008665926368`、`Zphi=0.2613267697524514`，给 `λ_I=0.253785747518151`，与冻结 canonical-I 数值相符。主包给出的 N6–10 主拟合 `λ_I=0.349702±0.008224` 在规范上等于 `f_H=0.174851±0.004112`；不能为靠近论文表值 0.121 而另调因子。

原论文主文 Eq.32 的 current 系数与附录 C21 的球谐因子相差 √2。应明确选择附录规范。按 C1 的内部反对称投影 A 和 H，half 分量的 `f_J=√3 |M10|/Zphi`；本次独立 unit-isometry CG 得 `λ3j/√20=f_J`。N10 当前 half 局部投影数据给 `0.757585174950239`。这一规范核查不自动把 half 与 integer 的混合态作跨 sector 身份合并。

2310.08343 附录 A 的内部四点张量采用 `T_R=P_R/√dim R`。若时空 block 相同，物理单位等距系数 a_R 对应的四点系数满足 `λ_R=d_R^(1/4)a_R`。对 vvS 有 a_S=√5 f_vvS，对 vvt 有 a_t=f_vvt；所以在比值中有

`λ_vvS/λ_vvt = (√5/14^(1/4))(f_vvS/f_vvt)`。

这推不出“绝对 f_H 直接乘 √5/14^(1/4)”。stress 的内部表示是 singlet；14 来自分母 vvt。若 stress block 被定义为 `g_boot=b2 g_I`，还必须将对应 stress 系数除以 √b2。没有明确的时空 block 等式时，本审查把 b2 标为未核实。后来的三标量外腿对称规范桥接 `βabc=fabc Kabc/(d_a d_b d_c)^(1/4)` 可自洽用于其已说明的标量系统，但同样不替代 stress block 的证据。

正文给 `CT=(3Δphi/(4f_H))²`；按 Δphi≈0.584 和表 III f_H=0.121 得 CT≈13.1032，正文却报 6.561。把 f 和 λ 都一致转换后这个冲突仍在。它是论文公开定义/报告中的不一致，不能据此反向修正当前矩阵元。

主要来源：[SO(5) 原论文](https://arxiv.org/abs/2306.16435) C1/C4/C17/C21、[Ising 原论文](https://arxiv.org/abs/2303.08844) S11–S17、[bootstrap 原论文](https://arxiv.org/abs/2310.08343) Appendix A。本报告的积分与不变量计算为本次独立推导。

## S_even、减除和相位

令 `{c_a,c_b†}=κδab`、n=Σc†c、Δ=c1c2+c3c4，κ=1/(4π)。由四模 exterior/Fock 代数直接得到 PH(n)=4κ−n，PH(Δ†Δ)=ΔΔ†，以及

`dodd=4κ(n−2κ)`，`podd=(κ/2)(n−2κ)`，`dodd=8 podd`。

因此对 `S=βrho d+βDelta p`，

`S_even = S − κ(4βrho+βDelta/2)n + κ²(8βrho+βDelta)I`。

本次 Fock 检查还验证 CAR、配对对易子、PH 对合和两个偶部 counterterm，均通过。正式 N5–10 fullQ 数据有 2245 条精确异宇称行，最大 `|me_density−8me_pair|=1.08031e−12`，但未投影的 β 组合最大为 8.36349234683。这不是“原始值近零”：投影后零来自新定义的算符。

物理 parity 已包括 `(-1)^L` 时，scalar-source 的偶标量球谐矩阵元为 `ME_even=(1+PX PZ)ME_raw/2`。仅在两态 parity 已认证时可使用；不能用能量相近代替该条件。对任何正规化态的 rank-0 对角元，连接部分均须减 `⟨0|S|0⟩`，half 的正规化局部投影态也一样。S 的对角有符号系数应除以带符号 `ZS_raw`；该符号依赖预先说明的 S 场锚。非对角态的任意相位不能因为取了模长而恢复。

从正式 primitive rows 独立检查了每 N 的 phi 真空锚、T 真空锚、S 真空锚模长和 S 真空期望值，共 24 项，均通过。它们验证当前归一化参数与矩阵元的一致性，不证明截去全部高场后微观 S 就是纯 CFT S。见 `primitive_calibration.csv`、`PH_forbidden_S.csv`。

## odd-T：有限窗口协变与全局证明的边界

本次重新读取当前 fullQ，而不是重放旧 `tensor_odd_crosssector_audit.json`。要求 source/target 的 sigmaE≤1e−6、同一表示及 Delta 匹配到 8 位后，只剩两组非零跨 sector 对照。N5 的 55(L0,Δ=3.95157418)→55(L3,Δ=6.27360520) 在三个 sector 给：

| 组合 / CG模长 | s0_s0 | s1_s1 | s2_s2 |
|---|---:|---:|---:|
| `abs(me1−me2)/CG` | .00417966280354243 | .00417966280354247 | .00417966280354244 |
| `abs(me1+me2)/CG` | .00776223092086457 | .0155787431768401 | .0208983140177122 |

minus 的相对散差 1.06e−14，plus 为 62.857%。这是 minus 在这个已测有限窗口中的有力内部 SO(5) 协变证据。另一组 14→55 的 plus 和 minus 都协变，不能区分选择。

另一方面，1326 条奇秩 tensor 行中 696 条按偶 T 的物理 PH 规则禁戒。plus 与 minus 的最大禁戒残差分别只有 `2.89e−12 ZT` 和 `1.02e−12 ZT`，两者都通过。因此 PH 禁戒检验不能选择奇秩相对号。内部 SO(5) 协变也不自行认证时空反射/时间反演属性、所有 l 的配对角动量约定、primary 身份及高混合态。

源代码对 pairing 反向球分量的 `(-1)^l` 解释与 minus 选择相容，但本次没有得到覆盖发布代码路径所有奇秩模式的四味 direct-operator 等价证书。v1 安全判定是：**narrow finite-N covariance 已验证；global odd-T physical extraction 未核实。** 应保存两种 primitive 组合及诊断值，关闭无范围的全局 `tensor_odd_sign_validated=true` 物理声明。未知不等于已证明 minus 错误。见 `odd_tensor_PH.csv` 和 `primitive_summary.json`。

## diagonal-T 的有符号 CG 缺口

对 G 作为内部 14 插入，三点不变量的对角分量是 `v†Gv` 或 `tr(V†GV)`。它们随 sector 可为负。`cg_factors.json` 存的是模长，直接用其除一个有符号对角矩阵元，只得到“分量符号系数”。

N10 最低 T 的 s0_s0 primitive row 345 给 `ME=+0.0134481367331789`；s1_s1 row 1577 给 `ME=−0.00448271224439290`。发布表除以正 CG 后分别为 λ3j=±11.495669444767。实际上显式 STF contraction 的 signed CG 在 s0 为正、s1 为负，故二者对应同一个正 trace 系数 2.644255188473。该例的区别不能解释为物理三点函数本身在不同表示分量有两个不同符号。

`affected_signed_tensor_components.csv` 列出全部 107 条有符号 diagonal-T 分量，其中 77 条进了 route fit；本次可为其中 60 条提供低表示 signed-CG 符号，24 条为负号。其余高表示需要单独 signed invariant 证书。主 s0 优先的最低 TTT 锚可保留当前正号；不能据此把所有跨 sector 符号推广为已认证。

修正应保留原分量符号、逐 N 的安全模长和 signed CG 证据。**不得对负的拟合截距再取绝对值，把它重新标成物理正 OPE。** 先确定逐 N 的对象与相位，再拟合；负模长截距仍应标为诊断，不是正系数。

## 同规范后仍存在的路线差异

下表完全从 N10 fullQ primitive 两个矩阵部分及独立低表示 CG 得到；系数均为同一 trace 规范，stress 另标 canonical-I。

| 通道 | 插入路线 | N10 |
|---|---|---:|
| φφS | gamma/phi | .191191004186238 |
| φφS | S_even 对角、真空减除 | .294849004129276 |
| φφt | gamma/phi | 1.186177087226883 |
| φφt | T 对角 | 1.445844732108699 |
| ttS | T 插入 | .777605463269040 |
| ttS | S_even 对角、真空减除 | .791736378547341 |
| ttt | T 插入，s0 相位锚 | 2.644255188472693 |
| φφstress | canonical-I | .253785747518151 |

φφS 两路线在同一场/群规范后仍明显不同；ttS 的主拟合也分别为 `.706326±.003510` 与 `.649792±.010768`。这里的“±”来自主包 SE/窗口定义，不包括 RouteDiff 的完整物理系统误差。不能通过选择一条路线的有限尺寸截距、或乘通道外的统一常数，消去这些差别。微观插入含高维 primary 与 descendant 的混合、两个插入趋近主场的速度等，均是待量化物理内容。有限 N 相等的 Hermitian 反向测量只验证同一矩阵，不是两种不同微观插入的独立一致性证明。

本次核心原始证据保存在 `primitive_core.csv`、`primitive_half_core.csv`。本子审没有把 half 局部投影 namespace 按最近能量强并入 integer mixed candidate。

## 旧源态裁尾的实证影响

旧 `xy_blocks_half.jl` 先取 raw-energy≤5 的列 `low`，对 KK source 只保留 `xc=coeff[low]`，要求其丢弃范数平方<1e−6；超过该值的 source 完全排除。这个阈值既不等于矩阵元误差<1e−6，也不控制大 β 的线性组合误差。即使 `||δX||²` 小，`|δME|≤||O†Z|| ||δX||` 仍需算符范数信息；弱通道还可能有很大相对误差。

逐键 `(sector,insertion,rank,X_label,Z_label)` 比较 N5–11，旧整数行 13754，fullQ 行 17739，旧行全部存在。新增 3985 行中 1287 行来自旧范围未包含的 source，2698 行来自已有 source 的新增 S edges；因此不能把全部新增行都归因于裁尾。共同旧行中有 **804 条**原始部分矩阵元改变超过 `1e−10 max(1,|x|)`。

11478 条 sigmaE≤1e−6 的旧纯 source 控制行最大差仅 2.78e−16，全部通过；这恰好说明只做纯态控制不能审查混合尾。804 条改变都在混合 source。例：

| N / 混合 source→target | 量 | 旧裁尾 | fullQ | 改变 |
|---|---|---:|---:|---:|
| N5 s0，C2=5 m2→C2=2 m2，gamma rank0 | me1 | .0913268458077335 | .0912641445677755 | −6.27012e−5 |
| N5 s0，C2=5 m2→C2=5 m3，S rank0 | λ3j（同一 β/未投影比较） | 1.58764831639232 | 1.67232023604800 | +.0846719，即 +5.33% |
| N5 s0，C2=5 m2→C2=5 m4，S rank0 | λ3j（同一 β/未投影比较） | .217576126683717 | .261768827470488 | +.0441927，即 +20.31% |

这些比较固定归一化公式，不把 S_even 改定义与 fullQ 修复混成一个差异。低阶纯态锚因此基本不受影响，但高混合通道有可观改动，且旧表缺失 source/edge。旧“620 条”可以作为历史截断定义的记录保留；**不能整体宣称是完整 KK source 的可靠连续物理 OPE**。需用 fullQ 逐条替换或核验，再处理态身份、重数与物理混合。见 `legacy_source_comparison.csv`。

进一步逐原始键与旧 `tables/per_N_rows.csv` 精确匹配：804 条全部有且仅有一个匹配，零未匹配；其中 603 条进入旧 `per_N_selected.csv`。再用原始 row ID 与真正的 `combined_tables/final.csv`（620 行）相交，得到 **97 个最终通道的 preferred 曲线含已改变原始量**。清单见 `legacy_620_affected_channels.csv`，其逐行映射在 `legacy_changed_rows_old_mapping.csv`。这证明至少 97 个历史 preferred 曲线需要 fullQ 重算；不等于 97 个物理结论全错，也不认证其余 523 个通道。

N11 比较使用明确的 `report_20261017_2141/fullQ/N11`。根据本次最新现场快照和 `results/N11_producer_stages.json`，basis 的 producer 为 v0.1.16、commit `e772bab9e5aaff5c6f319fb1ef4fc8a3f7dd6742`；spectrum、targets、KK、summary、OPE 的 producer 均为 v0.2.7、commit `232da369f399e6ec09574dc5f1a67df1e6352a6a`。目录名 `supp_v0116_20261012/N11` 没有证明 spectrum 来自 v0.1.16；此前仅据路径作该推断不成立，现已按分阶段 manifest 更正。真实限制是较早 basis 与较新计算阶段的组合。本审查没有把 N11 加入 N5–10 主结论。

## 可复现入口与剩余未知

在本目录依次运行：

```powershell
$env:PYTHONIOENCODING='utf-8'
$env:OPENBLAS_NUM_THREADS='2'
$env:OMP_NUM_THREADS='2'
python oracle.py
python audit_geometry.py
python audit_primitives.py
python audit_component_signs.py
python join_legacy_affected.py
python extract_papers.py
python freeze_receipt.py
```

前五个程序每次都先执行强制夹具门。`audit_geometry.py` 再做 17 个低 CG、九表示和四个 tensor product、35×35 交换、PH Fock、stress 积分。`audit_primitives.py` 检查 24 个正式真空锚、核心与 half 局部矩阵量、全部异宇称 S 与 odd-T 对照，并比较旧/新 source。`audit_component_signs.py` 给受影响原始行号与安全标签；`join_legacy_affected.py` 精确映射到历史最终通道。全目录文件与关键输入的摘要见 `receipt.json`。

尚未核实的内容有：目标 mixed spinning bootstrap 的 b2；全代码路径 odd-T direct four-flavour 角动量等价；全部高表示 signed invariant 相位；未定重数的两个独立耦合；高混合候选跨 N/跨 sector 的同一场身份；高场混合与有限 N/拟合模型引起的完整物理不确定度。这些未知不影响已验证的球谐、factor2、低表示模长和 S_even 代数结论，也不能被这些已验证结论替代。
