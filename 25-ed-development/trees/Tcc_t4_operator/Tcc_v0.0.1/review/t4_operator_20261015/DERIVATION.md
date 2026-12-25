# t4 的局域 55 插入：阶段 0 推导与代数验证

日期：2026-10-15。测试分支 `test/t4-operator-derivation`，基线 Tcc v0.2.7，commit `232da36`。

后续阶段 1 已完成 N4–N7 本地全基测试，见 [STAGE1_RESULTS.md](STAGE1_RESULTS.md)。下文保留阶段 0 当时的验证范围。

本阶段得到可直接实现的四体团簇和八费米子插入，并完成精确群论及 N4–N7 的四粒子角动量检查。**尚未求解 N4–N7 半填充 Hamiltonian，尚未提取任何新的 OPE 数值，也未提交集群作业。** 此处的四粒子 Fock 真空记作 `|empty>`，与半填充体系的物理真空态 `|0>` 区别开。

## 1. 结论及约定

令轨道数为 N，单粒子角动量 s=(N−1)/2，团簇角动量

\[
J=4s-2=2N-4.
\]

选归一化四费米子创造算符 \(C^\dagger_{A,JM}\)，味指标 A 属于 SO(5) 的 14。在固定轴的 SO(4) 下，\(14=9\oplus4\oplus1\)。定义

\[
\boxed{
O_{\rm av}=\frac1{(2J+1)3\sqrt{42}}\sum_{M=-J}^J
\left[\sum_{\mu=1}^9 C^\dagger_{\mu,JM}C_{\mu,JM}
-6\sum_{i=1}^4 C^\dagger_{i,JM}C_{i,JM}
+15C^\dagger_{0,JM}C_{0,JM}\right].}
\]

它是纯 SO(5) 55、轨道标量、厄米的数守恒四体算符。这里平均的测度归一到 1。省略 `1/(2J+1)` 得到 `O_sum`，也可以使用，但标定 Z 时必须采用相同规范。整个算符的正整体倍数不影响用它提取的 OPE 比值。

本文抽象固定轴称 e5；**实际仓库对应 Γ²，不是 Γ⁵**。`src/ope3.jl` 中

\[
\Gamma=(I\otimes\tau_x,I\otimes\tau_z,
\tau_x\otimes\tau_y,\tau_y\otimes\tau_y,\tau_z\otimes\tau_y).
\]

因此味段 A=(1,3)，B=(2,4)，Γ²=diag(+1,−1,+1,−1)。所有导出 CSV 使用仓库味编号。这里的 T 或 t 表示内部 14 的空间标量，不是自旋 2 的 stress tensor。Casimir 使用仓库的半标准规范：5、14、55 分别为 C2=2、5、14。

## 2. 同点障碍与四体最小性

同一个轨道的四味 Fock 空间为

\[
\mathcal F=3\cdot1\oplus2\cdot4\oplus5.
\]

数守恒算符代数为

\[
\bigoplus_{k=0}^4\operatorname{End}(\wedge^k4)
=6\cdot1\oplus4\cdot5\oplus3\cdot10\oplus14,
\]

维数 70。费米子偶算符也只含 1、5、10、14 这些表示类型。原设计中的“完整 End 只有这四种表示”不严格：完整 End 还含 4、16，具体为

\[
\operatorname{End}\mathcal F=14\cdot1\oplus16\cdot4
\oplus10\cdot5\oplus5\cdot10\oplus14\oplus4\cdot16.
\]

维数 256。上述三种代数都没有 55，因此同点无导数插入不可行的结论不变。

k 体数守恒算符含 2k 个 SO(5) 旋量。每个旋量的选定 Cartan 权不超过 1/2，而 STT4 的最高权是 (4,0)，所以必须 k≥4。四体是最小体数。

## 3. 为什么最大 J 恰为 4s−2

先看四个创造粒子。M=4s 时只能四个都在轨道 s，味空间是 \(\wedge^4 4=1\)。M=4s−1 时只能是 `(s,s,s,s−1)`，味空间是

\[
\wedge^3 4\otimes4\simeq4\otimes4=1\oplus5\oplus10.
\]

均无 14，故 14 团簇不可能有 J>4s−2。

M=4s−2 时，`(s,s,s,s−2)` 仍无 14；`(s,s,s−1,s−1)` 给出

\[
(\wedge^2 4)\otimes(\wedge^2 4)=(1\oplus5)\otimes(1\oplus5),
\]

其中恰有一份 14，即两份 5 的对称无迹部分。它自动被 L+ 湮灭，故是唯一的最大 J 团簇副本。这也说明北极只需最高两个轨道；不是随意选两个轨道就有正确 J。

一个直观的味最高权种子是两个允许味各占 s、s−1 一次的 Slater 行列式。同味对各需至少一个相对零点，因此轨道亏损共 2。更一般地，“相对角动量 2”在这里指四体通道的总亏损 4s−J；不要将它当成任意指定两粒子对的独立守恒量。

## 4. 全部 14 个北极创造算符

设 \(P^\dagger_{ab}(m)=c^\dagger_{m,a}c^\dagger_{m,b}\)，a<b，\(\Omega=i\tau_y\otimes I\)。五个单位归一化矢量配对是

\[
B_a^\dagger(m)=\frac1{2\sqrt2}(\Gamma_a\Omega)_{\alpha\beta}
c^\dagger_{m,\alpha}c^\dagger_{m,\beta},
\]

也就是

\[
\begin{aligned}
B_1^\dagger&=(P_{14}^\dagger+P_{23}^\dagger)/\sqrt2,&
B_2^\dagger&=(P_{13}^\dagger-P_{24}^\dagger)/\sqrt2,\\
B_3^\dagger&=i(P_{12}^\dagger-P_{34}^\dagger)/\sqrt2,&
B_4^\dagger&=(P_{12}^\dagger+P_{34}^\dagger)/\sqrt2,\\
B_5^\dagger&=i(-P_{14}^\dagger+P_{23}^\dagger)/\sqrt2.
\end{aligned}
\]

另一个配对 `(P13+P24)/√2` 是味单态，不用于下面的 14。

取任意实对称无迹矩阵正交基 Eᴬ，满足 `tr(Eᴬ Eᴮ)=δ_AB`。令 u=s、v=s−1，则

\[
\boxed{C^\dagger_{A,JJ}=\sum_{ab}E^A_{ab}B_a^\dagger(u)B_b^\dagger(v).}
\]

由于两个轨道相互正交，\(\langle empty|C_{A,JJ}C^\dagger_{B,JJ}|empty\rangle=\delta_{AB}\)。这不是多体物理真空上的归一化条件。

令 q=2，横向指标有序列表 I=(1,3,4,5)，\(D_a=B_a^\dagger(u)B_a^\dagger(v)\)。可直接选：

- 9：横向六个对称非对角组合 `(B_i(u)B_j(v)+B_j(u)B_i(v))/√2`，i<j；以及三个对角组合 \((\sum_{a=1}^kD_{i_a}-kD_{i_{k+1}})/\sqrt{k(k+1)}\)，k=1,2,3。这里 B 均为创造算符。
- 4：\(C_i^\dagger=[B_i^\dagger(u)B_q^\dagger(v)+B_q^\dagger(u)B_i^\dagger(v)]/\sqrt2\)，i∈I。
- 1：\(C_0^\dagger=(4D_q-\sum_{i\in I}D_i)/\sqrt{20}\)。

解析基可能含 i；最终 O 的 Fock 系数是实数。`north_creators.csv` 导出的是另一套**实、精确、正交**的基，在 9、4、1 各子空间内与上面基酉等价。单个基向量不可混用标签，但加权投影和 O 严格相同，脚本已核对。

## 5. 任意 M 的波函数与 O(N³) 生成式

归一化降低递推为

\[
C^\dagger_{A,J,M-1}=
\frac{[L_-,C^\dagger_{A,JM}]}{\sqrt{(J+M)(J-M+1)}},\qquad
[L_-,c^\dagger_{m,f}]=\sqrt{(s+m)(s-m+1)}c^\dagger_{m-1,f}.
\]

等价的闭式是

\[
C^\dagger_{A,JM}=\sqrt{\frac{(J+M)!}{(2J)!(J-M)!}}
(\operatorname{ad}L_-)^{J-M}C^\dagger_{A,JJ}.
\]

还有便于实现的多项式系数形式。定义

\[
a_f(z)=\sum_{r=0}^{2s}\sqrt{\binom{2s}{r}}z^r c^\dagger_{s-r,f},\qquad
b_f(z)=\frac{\partial_z a_f(z)}{\sqrt{2s}}.
\]

在北极表达式中分别以 a_f(z)、b_f(z) 代替轨道 u、v 的创造算符，得到 F_A(z)。则

\[
\boxed{C^\dagger_{A,JM}=\frac{[z^{J-M}]F_A(z)}{\sqrt{\binom{2J}{J-M}}}.}
\]

这是精确的四粒子波函数定义，所有费米反对易符号由标准顺序合并。对 M=0，四轨道的磁量子数和固定为 0，只需三个独立轨道索引，因而单个创造/湮灭分量的朴素生成量级为 N³。N≥2 时 J 为整数，M=0 始终存在。

## 6. 14⊗14→55 的固定轴耦合与 trace CG

在抽象五维实矢量基中，取 n=e5，

\[
t_{ab}=\frac{\sqrt5}{2}(n_an_b-\delta_{ab}/5),
\]
\[
u_{abcd}=\frac{\sqrt{42}}4\left[n_an_bn_cn_d
-\frac{\mathrm{sym}_6(nn\delta)}9+\frac{\mathrm{sym}_3(\delta\delta)}{63}\right].
\]

sym 表示不同项的**和**，不是平均。二者范数均为 1，u 完全对称且任意迹为 0。令

\[
G_{AB}=E^A_{ab}u_{abcd}E^B_{cd}.
\]

它在 `9、4、1` 子空间上的本征值分别为

\[
g_9=\frac1{3\sqrt{42}},\quad g_4=\frac{-6}{3\sqrt{42}},\quad
g_1=\frac{15}{3\sqrt{42}},\qquad
9g_9+4g_4+g_1=0,\quad9g_9^2+4g_4^2+g_1^2=1.
\]

因此前述 O 不是混入单态或 14 的任意 SO(4) 不变量，而是从 STT4 直接嵌入得到的纯 55。脚本另用味 Casimir 双对易核对 `C2_ad(O)=14 O`，独立于上述张量收缩。

沿用仓库 trace 缩并约定得到

\[
\begin{aligned}
c_{224}&=t_{ab}t_{cd}u_{abcd}=5/\sqrt{42},\\
c_{442}&=u_{abcd}u_{abce}t_{de}=7/(6\sqrt5),\\
c_{444}&=u_{abcd}u_{cdef}u_{efab}=20/(9\sqrt{42})
=\sqrt{200/1701}.
\end{aligned}
\]

这里 G 的单位 Hilbert–Schmidt 范数与三点 trace 缩并是两个不同概念；不能把 `g1`、约化矩阵元或旋转 CG 混作统一的一个 CG。

## 7. 北极、转动平均和 M=0 内积：相差哪些因子

令

\[
O_M=\sum_{AB}G_{AB}C^\dagger_{A,JM}C_{B,JM},\quad
O_{\rm pole}=O_J,\quad O_{\rm sum}=\sum_MO_M.
\]

对外态 L=0，旋转不变性/Schur 引理给出

\[
\langle a|C^\dagger_{A,JM}C_{B,JM'}|b\rangle
=\delta_{MM'}\,k_{AB}(a,b).
\]

所以

\[
\boxed{\langle a|O_{\rm pole}|b\rangle
=\langle a|O_{M=0}|b\rangle
=\langle a|O_{\rm av}|b\rangle
=\langle a|O_{\rm sum}|b\rangle/(2J+1).}
\]

湮灭算符在本文定义为创造算符的直接厄米共轭：`C_JM=(C†_JM)†`。它作用在 L=0 的态后产生 L=J、Lz=−M 的中间态。若接口要求通常的球张量湮灭分量，应改用 \(\widetilde C_{JM}=(-1)^{J-M}C_{J,-M}\)。本题 J=2N−4 为偶数，因此 M=0 处额外符号为 +1；其余 M 不可略去此约定。

矩阵元由

\[
\langle a|O_{\rm av}|b\rangle
=\sum_{AB}G_{AB}\langle C_{A,J0}a|C_{B,J0}b\rangle
\]

计算，像态处于 `2N−4` 粒子、L=J 空间。若库返回的是约化矩阵元而非实际 M=0 像，还需按该库的 Wigner–Eckart 约定换算，不能直接套本式。

**实现上的简化：在上述 SO(4) 正交基里 G 已对角，不必存不同 A、B 的交叉内积。** 但仍需不同外态 a、b 的交叉 Gram 矩阵 `Y_A†Y_A`，不能只保存每列范数。当前 `src/edges.jl` 的 `image_gram[p,q,j]` 只对同一输入列 j 做内积，还不足以提取非对角跃迁。若分段算符接口采用不正交的味分量，G 重新变成非对角，才需相应交叉项；不同段粒子数/味扇区的像也必须正确分块和合并。

旋转依据可参见 [MIT 5.73 的 Wigner–Eckart 讲义](https://ocw.mit.edu/courses/5-73-introductory-quantum-mechanics-i-fall-2005/e0e5a4bc2fd5769e863a19ffe8bf28ec_sec9.pdf)。这里的 55 构造及系数由本项目精确代数独立得出。

## 8. 相位、零元与物理宇称

记原始实本征矢中的 `z4=<4_raw|O|0>`，取 `a4=sign(z4)`、`|4>=a4|4_raw>`，使 Z4=|z4|>0；真空相位固定。类似令 aT 使 `<T|Q_G|0>` 为正。于是

\[
\lambda_{444}^{(O)}=\frac{\langle4_{raw}|O|4_{raw}\rangle}{|z_4|c_{444}},
\]
\[
\lambda_{224}^{(O)}=\frac{\langle T_{raw}|O|T_{raw}\rangle}{|z_4|c_{224}},\qquad
\lambda_{442}^{(O)}=\frac{a_4a_T\langle4_{raw}|O|T_{raw}\rangle}{|z_4|c_{442}}.
\]

如果尚未固定本征矢相位，不能直接用带任意符号的 z4 除对角元来报告带号 λ444。t4 整体反号会改变 λ444、λ224，λ442 则不变。已有 ttt4 表保存的是绝对值，因此第一项交叉核对也应比较绝对值；混合矩阵元必须先做上述相位配准。还必须检查 z4 非零且数值稳定；表示论不保证特定物理基态到最低 55 态的重叠足够大。

对纯表示态，`<0|O|0>`、`<S|O|S>`、`<φ|O|φ>` 严格为零，因为 `1⊗1` 与 `5⊗5` 不含 55。更强地，任意同属 1 或同属 5 的不同能级之间该矩阵元也为零。这些是表示纯度检查；**本阶段尚未在 Hamiltonian 本征态上执行这些零元测试**。厄米性和算符 Casimir 纯度已在精确代数中执行。

物理 P 按 `src/parity.jl` 的既有实基约定，采用反线性的粒子–空穴变换，味配对 1↔3、2↔4、符号 (+,+,−,−)，并带轨道翻转 m↔−m。对北极两轨道的完整 256 维 Fock 空间，脚本精确验证带味配对的局域 PH 将 O 保持不变，包括正常排序的所有收缩项；加入轨道翻转则把北极 O 映为南极 O。每个团簇最高分量有两粒子在 s−1，故轨道附加相位抵消。因此平均后的 O 在该规范下为 P 偶。这个结论来自明确变换，不仅来自“rank 4 为偶”。

较低体数的 PH 收缩不可能留下 55：少于八个旋量的最高 Cartan 权小于 4。脚本的完整 Fock 检查也确认所有这些项抵消。物理本征态的 P 标签仍应使用仓库已验证的规范。

## 9. 可复现证据与规模

运行：`python verify_derivation.py`。依赖 Python、SymPy、NumPy；不需要 Julia、FuzzifiED 或集群。脚本直接覆盖本目录三个导出文件。

- `verification.json`：所有精确门槛和 N4–N7 的角动量检查。
- `north_creators.csv`：14 个归一化北极创造算符，共 40 个非零四费米子系数。
- `north_operator.csv`：正常排序的 148 个八费米子项；系数列存储的是真实系数乘 `3√42`，即使用时除以 `3√42`。

CSV 中 `top_flavors=ab,next_flavors=cd` 表示

\[
F_I^\dagger=c^\dagger_{s,a}c^\dagger_{s,b}c^\dagger_{s-1,c}c^\dagger_{s-1,d}.
\]

`bra_*、ket_*` 一行代表 `F_I† F_J`。F_J 是这个字符串的厄米共轭，湮灭次序必须反过来。脚本中轨道先按 `s,s−1,...` 排序，再按味 `1,2,3,4`；接入 FuzzifiED 的轨道顺序时必须显式重排并带费米符号。

| N | J | 全部 M 的最大正交误差 | 单个 M=0 创造分量的非零项数范围 |
|---|---|---|---|
| 4 | 4 | 4.45×10⁻¹⁶ | 8–52 |
| 5 | 6 | 2.34×10⁻¹⁵ | 16–116 |
| 6 | 8 | 1.12×10⁻¹⁵ | 29–196 |
| 7 | 10 | 7.78×10⁻¹⁶ | 47–316 |

最高分量 L+、最低分量 L− 的残差均为 0（脚本浮点清理阈值 10⁻¹⁴）；Pauli 排除和 Casimir、耦合、PH 的核对使用精确代数。另用第 5 节生成多项式独立计算 N4–N7 的全部 14 个 M=0 分量，与角动量降低递推的最大系数差为 3.34×10⁻¹⁶。N4–N7 的检查是**四粒子团簇多重态**检查，不是阶段 1 的半填充全基计算。

“北极十几项”可理解为 14 个团簇密度的分解式；按八费米子字符串完全展开实际为 148 项，仍很小，但后续任务预估应使用真实项数。

## 10. 下一阶段的验收边界

阶段 1 应将这些明确系数转换成 FuzzifiED Terms，在同一模型参数、半填充、L=0 纯表示态上比较 pole 与 M=0 Gram；同时重算 Q_G 已有 TTT、ttt4、t4t4t，确认轨道顺序、正负号及归一化。再检查三个零元、厄米性、P、z4 稳定性，并在共同相位规范下比较两条插入路线。

不同插入的有限 N 差别不受 STT 的约 1% 经验值约束，不能以 1% 作为先验通过阈值；应报告实际 N 依赖并外推。更高 55 态或后代混合的幅度尚未测量；“t4′≈6”只是前期设计输入，不是本阶段新确认的谱结果。两个候选插入消除高态污染还需证明其耦合矩阵独立且条件数可接受。

分离两点的 Q_G 乘积会引入双局域/四点问题，不能直接使用上述单局域三点归一式。但若将点分裂乘积严格投影、取局域极限并完成减除，原则上可定义另一个局域复合插入；本阶段没有采用这条路线。
