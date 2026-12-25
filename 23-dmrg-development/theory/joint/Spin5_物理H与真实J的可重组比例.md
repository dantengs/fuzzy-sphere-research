# 物理 H 能把真实 J 的可重组比例限制到什么程度

**后续进展。** [跨切口耦合与谱间隔给出的 J 方向数界](Spin5_跨切口耦合与谱间隔给出的J方向数界.md) 直接约束固定丢弃误差下须新增的完整多重态份数，区分一般绝对谱间隔与更强的最低根谱隙假设。

**2026-12-22 · 解析研究 · N=20 的半链切口与全链成本**

承接[补空间压缩篇](Spin5_J补空间压缩与按需切换.md)的 (D14) 至 (D28)、[物理约束审查篇](Spin5_真实J复用率的物理约束与历次结论审查.md)的 (A1) 至 (A9)、[半链篇](Spin5_M0真空复用与半链收缩.md)的 (M4) 至 (M12) 和[三档成本篇](Spin5_N20_对称性层级选择与最低成本收缩.md)的 (C22) 至 (C27)。沿用内部生成元归一化 $\operatorname{tr}(t^at^b)=\delta_{ab}/2$ 及物理耦合 $H=H_d-gH_p$。全部为解析恒等式、条件不等式和代价推导。未作数值计算、能谱求解或性能测试，没有读取运行记录、盲测或参考答案，未修改项目代码。

## 结论

物理 H 限制了独立方向的来源。对给定的 J 施密特截断，两侧同时落在所留空间正交补的直接作用完全来自跨切口相互作用。接触模型中它有一个解析的切口范数上界，并可用两侧环境的投影涨落进一步收紧。真实真空的流源、低能谱隔离与半链交叉密度若能得到足够强的界，就可限制 J 在原有行数下能重新容纳多少额外权重。

现有解析信息尚不能给出 N=20 真实低能 J 的有用的无条件最低可重组比例，也未给出达到三个目标同等精度的实际行列数。特别是，跨切口范数上界不会自动变成小于目标容差的谱尾。不能从这些结果确认峰值内存不增加时全流程快十倍。

## 1. 明确三种不同的比例

### 1.1 固定背景与真实 J

固定轨道 $L=1$ 的一个磁分量，优先考虑 $M=0$。在完整轨道切口处，把真实伴随的十个内部极化按

$$
|\mathbb J\rangle=10^{-1/2}\sum_{a=1}^{10}|J_a\rangle|\bar a\rangle
\tag{R1}
$$

放入同一内部单态。辅助伴随放在右侧，H 对它取恒等。左密度 $\rho=\operatorname{Tr}_{R,\mathrm{aux}}|\mathbb J\rangle\langle\mathbb J|$ 与 G 即 Spin(5) 对易。左背景 P 可为真实真空的有限施密特截断，或实际拟共用的真空、S、T 基。P 须保持粒子数、轨道磁量子数和 G。固定 P，令 $Q=I-P$。

用波函数系数矩阵 $Y$ 表示 (R1)，定义

$$
X=PY,\quad Z=QY,\quad
A=XX^\dagger,\quad C=ZX^\dagger,\quad D=ZZ^\dagger,\quad
d=\operatorname{Tr}D .
\tag{R2}
$$

$d$ 是 J 落在左背景外的概率。若 $d=0$，这一侧不需要补方向，以下涉及除以 d 的比例不定义。下文可在展开空间计算迹，或按 (D14) 在归一化重数块中求和。单个拷贝的权重已包括全部内部磁分量。

### 1.2 原系数固定时能重组多少

在右列指标中记 $\Pi=X^+X$ 为 X 行空间的正交投影，广义逆仅在支撑上取。则

$$
w=\|Z\Pi\|_F^2=\operatorname{Tr}(CA^+C^\dagger),\qquad
u=\|Z(I-\Pi)\|_F^2=d-w=\min_F\|Z-FX\|_F^2 .
\tag{R3}
$$

最小化在 $F=QFP$ 的 G 交织映射中进行，$F=CA^+$ 达到最小值。$w/d$ 衡量保持原背景上方系数 X 时，补空间权重中可用同一批右侧组合描述的比例。若 X 的一条奇异值任意接近零，伪逆允许极大的系数，故这一理想比例对态的小扰动可能不稳定。这里的 $\Pi$ 来源于 J 自己，与右真空保留投影 $P_R$ 一般不同。

### 1.3 不增加活跃行数时能容纳多少

按粒子数、磁量子数和 G 分块，记 P 在块 b 的重数为 $m_b$。$\rho$ 的每块整份拷贝权重降序记为 $p_{bi}$。如果仅在计算 J 时可重新取基，定义

$$
e_{\boldsymbol m}=\min_{\mathrm{rank}_b L\le m_b}
\|(I-L)\mathbb J\|^2
=\sum_b\sum_{i>m_b}p_{bi},
\qquad
f_{\rm rot}=1-\frac{e_{\boldsymbol m}}d .
\tag{R4}
$$

L 在本式中表示左侧不变投影，秩指重数。证明为逐块最大迹原理。$Y\Pi$ 在每块至多有 $m_b$ 行独立方向，因此

$$
0\le e_{\boldsymbol m}\le u\le d,\qquad
0\le w/d\le f_{\rm rot}\le1 .
\tag{R5}
$$

$f_{\rm rot}$ 允许重新优化上方系数。若只能在固定公共候选空间内转动，则必须用 (D15) 在该空间内重新求最优值，不能套用无限制的结果。只要包含 P，受限后的丢弃量也不超过 d。保存真空的原有空间和重组后的 J 基可能仍需两套不同方向。

### 1.4 达标要新增多少份

对给定额外预算 $\boldsymbol k=(k_b)$，把 (R4) 的 $m_b$ 换成 $m_b+k_b$ 即得最小丢弃量。要求 $e_{\boldsymbol m+\boldsymbol k}\le\epsilon$。不同的 $\boldsymbol k$ 即使总拷贝数相同，代价也会不同。若要完整保留 P，另按 (D15) 第一项即 D 的谱尾计数。即使 $f_{\rm rot}$ 很高，少量剩余权重也可能分布在很多独立方向上。

**判定零增量的准确门槛。** 当 $d>\epsilon$ 时，无需增加 J 活跃行数的充要条件为 $f_{\rm rot}\ge1-\epsilon/d$。当 $d\le\epsilon$ 时直接使用 P 即可。这两句仅对该切口的丢弃概率成立。

## 2. 真实物理 H 对两类未解释权重的直接作用

### 2.1 固定 X 时的三块方程

写 $H=H_L\otimes I+I\otimes H_R+V$，其中 V 为跨切口的全部物理相互作用。在向量表示中令 $T=\Pi^{\mathsf T}$ 作用在含辅助指标的右侧，使右乘 $\Pi$ 对应作用 T。令

$$
\mathcal P=P\otimes T,\quad
\mathcal A=Q\otimes T,\quad
\mathcal B=Q\otimes(I-T),\quad
\mathcal Z=P\otimes(I-T).
$$

真实态在这四块的权重依次为 $1-d,w,u,0$。投影本征方程得

$$
(\mathcal B H\mathcal B-E_J)\mathcal B|\mathbb J\rangle
=-\mathcal B V\mathcal P|\mathbb J\rangle
-\mathcal B(I\otimes H_R+V)\mathcal A|\mathbb J\rangle .
\tag{R6}
$$

第一项必须同时改变左右两侧，纯左或纯右作用都为零。第二项左边已在 Q，右侧局域作用仍可能产生独立行。因此不能宣称 (R3) 中所有不可重组的权重都只受 V 影响。

在 $\mathcal B$ 的像内令 $\delta_B=\operatorname{dist}(E_J,\operatorname{spec}\mathcal B H\mathcal B)$，令 $v_B=\|\mathcal B V\mathcal P\|$、$h_B=\|\mathcal B(I\otimes H_R+V)\mathcal A\|$。有

$$
\delta_B\sqrt{d-w}\le v_B\sqrt{1-d}+h_B\sqrt{w}.
\tag{R7}
$$

若 $d>0,\delta_B>0$，设 $b=v_B\sqrt{(1-d)/d}$。当 $b<\delta_B$，解出

$$
\boxed{\frac{w}{d}\ge
\left(\frac{\delta_B\sqrt{\delta_B^2+h_B^2-b^2}-b h_B}
{\delta_B^2+h_B^2}\right)^2.}
\tag{R8}
$$

这是令 $x=\sqrt{w/d}$ 后比较递减的 $\delta_B\sqrt{1-x^2}$ 与递增的 $b+h_B x$ 所得。当 $b\ge\delta_B$ 时本式的推导只能给下界零。即使有低能谱隙，$\delta_B$ 仍是压缩 H 的距离，不能用未压缩的第一激发能隙直接代替。

### 2.2 转到最优活跃空间后可消掉第二项

按 (R4) 取真 J 每块前 $m_b$ 份的左右施密特方向，记成 $P_*,T_*$。两侧必须是同一批配对方向，辅助伴随放右。取

$$
\mathcal U=P_*\otimes T_*,\qquad
\mathcal W=(I-P_*)\otimes(I-T_*).
$$

真态在其余两个混合块中恰为零。记 $e=e_{\boldsymbol m}$，当 $0<e<1$ 时令 $\phi=\mathcal U\mathbb J/\sqrt{1-e}$。直接投影得

$$
(\mathcal W H\mathcal W-E_J)\mathcal W|\mathbb J\rangle
=-\sqrt{1-e}\,\mathcal W V|\phi\rangle .
\tag{R9}
$$

设 $\delta_*=\operatorname{dist}(E_J,\operatorname{spec}(\mathcal W H\mathcal W)|_{\mathrm{ran}\mathcal W})$，$\Lambda_*=\|\mathcal W(H-E_J)\mathcal W\|$，$\nu_*=\|\mathcal W V\phi\|$。取范数平方后解得

$$
\boxed{
\frac{\nu_*^2}{\Lambda_*^2+\nu_*^2}\le e_{\boldsymbol m}
\le\frac{\nu_*^2}{\delta_*^2+\nu_*^2}.}
\tag{R10}
$$

分母为零时相应一侧退回平凡界。$e=0$ 时 $\nu_*=0$，$e=1$ 时归一化 $\phi$ 不存在。若 $\delta_*>0$，右侧可用 $\nu_*/\delta_*\le\sqrt{\epsilon/(1-\epsilon)}$ 作为该切口够用的充分条件。左侧超过 $\epsilon$ 时该组行数不够。

式 (R9) 和 (R10) 说明，局域项不直接把已保留的配对分量送到两侧都未保留的方向，但它们影响分母和真实施密特基。式中投影依赖真实 J，直接用途是给出需要估计的物理量。第 5 节改用可独立构造的试态。

## 3. 将跨切口项落实到接触哈密顿量

### 3.1 中央切口的解析范数界

按磁量子数递增排列，取 $N=2h$，$s=N-1=2j$，$q_c=2N-1$。沿用[物理 H 篇](Spin5_N20_固定精度分块与收缩成本.md)式 (1)，球面测度归一为一，

$$
H=q_c\int [n_x(n_x-1)-g p_x^\dagger p_x]\,d\mu(x),
\quad p_x=c_{x3}c_{x1}+c_{x4}c_{x2}.
$$

选方位使相干模在第 $i=m+j$ 个轨道上的概率为 $\binom{s}{i}t^i(1-t)^{s-i}$。球面平均中 $t\in[0,1]$ 均匀。令

$$
a(t)=\sum_{i=0}^{h-1}\binom{s}{i}t^i(1-t)^{s-i},\qquad b(t)=1-a(t).
$$

每味湮灭算符都可写成 $\sqrt{a}\,l_f+\sqrt b\,r_f$，左右归一化费米模的算符范数至多一。切口费米奇偶符号吸收到左算符中，不改变范数。上述被积式按无序味对展开，四个非配对味对的对角系数为 2，两对辛配对味的对角系数为 $2-g$，交叉系数为 $-g$。系数绝对值和

$$
c_g=8+2|2-g|+2|g|.
$$

每条四费米单项式中，四腿全在一侧给纯局域项。三腿与一腿的跨切口项系数模之和为 $4\sqrt{ab}$。二腿与二腿原有六种，其中两种对应双粒子同向跨越切口，因保持 M 且左右轨道严格有序，在方位积分后为零。余下之和为 $4ab$。所以

$$
\|V\|\le\Gamma_N(g)
:=q_c c_g\int_0^1[4\sqrt{ab}+4ab]\,dt
\le 6 q_c c_g\sqrt{\frac{\pi}{N-1}} .
\tag{R11}
$$

最后一步的证明如下。$t\ge1/2$ 时左尾 $a(t)$ 是二项变量 $I\sim{\rm Bin}(s,t)$ 落在 $s/2$ 以下的概率。对 $z=(1-t)/t\le1$，用 $\Pr(I\le s/2)\le z^{-s/2}(1-t+tz)^s$ 得 $a\le[4t(1-t)]^{s/2}$。另一半区间对 b 同理，端点取极限。故 $\sqrt{ab}\le [1-(2t-1)^2]^{s/4}\le\exp[-s(2t-1)^2/4]$，积分至多 $\sqrt{\pi/s}$。再用 $ab\le\sqrt{ab}/2$ 即得结论。

**解释限度。** 对固定 g，中央跨界范数的这个上界是 $O(\sqrt N)$。这是上界，未证明实际范数的渐近等式。它控制 (R7) 的 $v_B$ 与 (R10) 的 $\nu_*$，还没有包含真态保留空间的投影抑制效应。尤其不能由全 H 的尺度较大、跨界项相对较小，推出它相对低能级间隔也很小。

### 3.2 用实际保留空间的涨落收紧

把上述归一化左右费米模展开写成 $V=\int\sum_\gamma w_\gamma(x)A_\gamma(x)\otimes B_\gamma(x)\,d\mu$，系数吸收 $q_c$，两侧算符范数不大于一，$\int\sum_\gamma |w_\gamma|\le\Gamma_N$。对位于 $P_*\otimes T_*$ 内的 $\phi$，定义

$$
\alpha_\gamma=\langle\phi|A_\gamma^\dagger(I-P_*)A_\gamma\otimes I|\phi\rangle,\quad
\beta_\gamma=\langle\phi|I\otimes B_\gamma^\dagger(I-T_*)B_\gamma|\phi\rangle .
$$

单项投影后的平方范数至多为 $\min(\alpha_\gamma,\beta_\gamma)$。由三角不等式及带权 Cauchy–Schwarz，

$$
\nu_*^2\le\Gamma_N\int\sum_\gamma |w_\gamma|
\,\min(\alpha_\gamma,\beta_\gamma)\,d\mu .
\tag{R12}
$$

每条路径只需一侧不离开已有空间，该路径就不能直接把态送到双侧正交补。若使用完整的交叉 Gram 矩阵，还可保留不同路径间的抵消。不能只加各路径的平方范数当成精确总残差。式 (R12) 对任意给定支撑的试态同样成立。

### 3.3 用真实谱隔离消去未知压缩谱分母

由局域接触算符的正平方分解，在半填充、完整伴随和 $g\ge0$ 时，所有轨道自旋都有共同能量底界

$$
E_{\rm f}=2q_c(1-g)+3gq_c/N^2 .
\tag{R13}
$$

第一项来自局域常数，第二项来自内部零阶球张量的伴随二次 Casimir 值 3，其余为非负平方。这里的 $E_{\rm f}$ 不是已知真空能量。若 $g<0$，下面的论证仅可换用另行证明的能量底界。

考虑 (R9) 中由真态截得的 $\phi$。在固定极化或 (R1) 的单态嵌入中，假设正确扇区内其余根都高于 $E_J$ 至少 $\Delta>0$，且 $E_J\le U_J$。令 $\ell_\phi$ 是 $\phi$ 在正确扇区外的概率，包括不正确的轨道角动量和所需的离散标签。该截断保持完整伴随、总粒子数和 M。因 $|\langle\mathbb J|\phi\rangle|^2=1-e$，谱分解给

$$
\langle H\rangle_\phi-E_J\ge
\Delta e-(\Delta+U_J-E_{\rm f})\ell_\phi .
$$

另一方面，$\chi=\mathcal W\mathbb J/\sqrt e$ 与 $\phi$ 的左右支撑同时正交，故 $\langle\chi|H|\phi\rangle=\langle\chi|V|\phi\rangle$。用本征方程在 $\phi$ 上取内积，得到

$$
\Delta e\le
\nu_*\sqrt{\frac{e}{1-e}}+(\Delta+U_J-E_{\rm f})\ell_\phi .
\tag{R14}
$$

当 $d<1$ 时用 $e\le d$，设 $a_*=\nu_*/(\Delta\sqrt{1-d})$，$b_*=(1+(U_J-E_{\rm f})/\Delta)\ell_\phi$，则

$$
e\le \min\left\{d,\left(\frac{a_*+\sqrt{a_*^2+4b_*}}{2}\right)^2\right\}.
\tag{R15}
$$

若 $\ell_\phi=0,d<1/2$ 且 $2\nu_*<\Delta$，可直接解 (R14) 得更紧的 $e\le(1-\sqrt{1-4\nu_*^2/\Delta^2})/2$。此处的小量是投影后双侧作用与目标谱隔离之比。真实 J 的施密特投影未必保留轨道自旋，不能自动取 $\ell_\phi=0$。若正确扇区有更低的竞争根，则将它们归入单独受控的污染部分，或放弃上述仅适用最低根的证书。

## 4. 仅依赖真空及流源的条件性约束

### 4.1 模型特有的流源与谱权

对真实内部和轨道单态真空 $|0\rangle$，定义 $O^a=\sum_m m\,c_m^\dagger t^a c_m$。这是轨道秩一、磁分量零的内部伴随。令 $S_0=\|O^a|0\rangle\|^2$，$v_a=O^a|0\rangle/\sqrt{S_0}$，并按 (R1) 组成 $\mathbb v$。由群协变性，可对同一 J 选统一相位，令 $p=|\langle\mathbb J|\mathbb v\rangle|^2$。审查篇 (A2)、(A3)、(A6) 给出对 $g>0$ 的严格强度下界及第一能量矩

$$
S_0\ge\frac{j}{192}(u_1-u_5)^2,\qquad
S_1=\langle0|O^a(H-E_0)O^a|0\rangle
=2j q_c\left[\frac{1-g}{12}(u_{10}-u_1)+\frac{u_{10}-u_5}{4}\right].
\tag{R16}
$$

$u_1,u_5$ 为最大轨道对角动量接触层中每一归一化单态、向量对方向的占据，$u_{10}$ 为相邻轨道对层中每一伴随方向的占据。若 $E_J-E_0\ge a_0$，流源能到达的所有其他激发能至少为 $B>a_0$，则

$$
p\ge p_0=\max\{0,(B-S_1/S_0)/(B-a_0)\}.
\tag{R17}
$$

若有独立的更高矩或谱信息可收紧 $p_0$。这里不能把 $S_0$ 的下界当成最低 J 的权重下界，也不能把另一个试态的变分能量当成 B。若流源没有正确的离散标签，则不能预设它对所需根有非零重叠。

### 4.2 从真空直接算到补空间的交叉相关

真空的左右系数矩阵记为 $\Psi_0$。对每个 a 分成 $O^a=O_L^a+O_R^a$，则源的系数矩阵可横向拼为

$$
Y_v=\frac{1}{\sqrt{10 S_0}}\left[
O_L^a\Psi_0+\Psi_0(O_R^a)^{\mathsf T}\right]_{a=1}^{10}.
\tag{R18}
$$

用 (R2) 定义 $X_v,Z_v,A_v,C_v,D_v,d_v$。这一步仅需真空及半链流作用。若 P 包含真空精确左支撑，则 $Z_v$ 只由 $QO_L^a\Psi_0$ 贡献。对有限截断不能省去 $Q\Psi_0(O_R^a)^{\mathsf T}$。精确真空支撑有可能已满，实际有用的是有限截断后的结果。

必须区别两件事。若左右真空支撑精确，则 $Q_LQ_R\mathbb v=0$，从而 $\|Q_LQ_R\mathbb J\|^2\le1-p$。但右真空支撑 $P_R$ 与 (R3) 中的 T 不同。即使 J 在双侧真空正交补中完全为零，仍可能需要单独补充独立方向。中央切口的反射对称只能强制 $\|Q_LP_R\mathbb J\|^2=\|P_LQ_R\mathbb J\|^2$，不能据此确定 $w/d$。

### 4.3 控制极小奇异值，给出原系数重组比例的下界

给定 $t>0$，令 $R_t=(A_v+tI)^{-1}$，$F_t=C_v R_t$。这是最小化 $\|Z_v-FX_v\|_F^2+t\|F\|_F^2$ 的解。残差密度与放大系数为

$$
\begin{aligned}
S_t&=(Z_v-F_t X_v)(Z_v-F_t X_v)^\dagger\\
&=D_v-C_vR_tC_v^\dagger-t C_v R_t^2 C_v^\dagger\succeq0,\\
\|F_t\|&\le\frac{\sqrt{d_v}}{2\sqrt t}.
\end{aligned}
\tag{R19}
$$

末式来自 $\max_{x\ge0}x/(x^2+t)=1/(2\sqrt t)$。密度在展开空间定义，若按重数矩阵处理则正则参数须作对应的维数归一化。将真实态写为 $\mathbb J=\sqrt p\,\mathbb v+\sqrt{1-p}\,\zeta$，$\zeta$ 是正交归一余项。映射 $Y\mapsto Z-F_tX$ 的范数为 $\sqrt{1+\|F_t\|^2}$，故由 (R3) 得

$$
\sqrt u\le U_{\rm fit}:=
\inf_{t>0}\ \max_{p_0\le q\le1}
\left[\sqrt q\,\sqrt{\operatorname{Tr}S_t}
+\sqrt{1-q}\sqrt{1+\|F_t\|^2}\right].
\tag{R20}
$$

内层两项的系数一个递增、一个递减，不能把两处 q 均简单替换为 $p_0$。写作 $a\sqrt q+b\sqrt{1-q}$ 时无约束最大点为 $a^2/(a^2+b^2)$，将它限制到区间即可。若 $d$ 的已证下界为 $d_->0$，则 $w/d\ge[1-U_{\rm fit}^2/d_-]_+$。还可去掉 $S_t$ 的前若干份完整多重态，以其尾重替换迹，得到允许额外独立行后的充分界。

更简单的无逆检验来自 $C=Z\Pi X^\dagger$。有 $\|C\|_1\le\sqrt{w(1-d)}$，其中 $\|\cdot\|_1$ 是迹范数。两纯态的迹距离以 $\eta=\sqrt{1-p_0}$ 为上界。偏迹收缩，且对任意自伴差矩阵 B，用 $P-Q$ 共轭后相减可得 $2\|QBP\|_1\le\|B\|_1$。故 $\|C-C_v\|_1\le\eta$。当 $0<d<1$ 时

$$
\boxed{\frac{w}{d}\ge
\frac{[\|C_v\|_1-\eta]_+^2}{d(1-d)}.}
\tag{R21}
$$

未知 d 时可用 $1/4$ 或已证区间内 $d(1-d)$ 的最大值代替分母。式 (R20)、(R21) 均适用于可信试态，但只在误差足够小或源中交叉相关足够强时才能给出正的保证。

## 5. 固定精度下真正要用的判据

### 5.1 将估计传播给最优行数和可重组比例

给定归一化试态 $\psi$ 和真实 J，若夹角至多为 $\theta$，则任一投影的丢弃角 $\arcsin\|(I-L)\psi\|$ 与真实丢弃角相差至多 $\theta$。由两者对同一个投影集合取极小，最优角也满足相同结论。可用 $\psi=\mathbb v,\theta=\arccos\sqrt{p_0}$，或采用下一节的残差证书。定义

$$
s_\pm(x)=\sin^2\!\left(\operatorname{clip}_{[0,\pi/2]}
\left[\arcsin\sqrt x\pm\theta\right]\right).
$$

在试态上得到背景损失 $d_\psi$ 及允许转动时的最优丢弃量 $e_\psi(\boldsymbol m)$。真实量位于

$$
d_\pm=s_\pm(d_\psi),\qquad e_\pm=s_\pm(e_\psi(\boldsymbol m))
$$

给出的各自区间。若 $d_->0$，

$$
\boxed{\left[1-\frac{e_+}{d_-}\right]_+
\le f_{\rm rot}\le 1-\frac{e_-}{d_+}.}
\tag{R22}
$$

$d_-=0$ 时不从该比值给正下界，优先直接比较 $e_+$ 与误差目标。对任何 $\boldsymbol m+\boldsymbol k$，若 $e_+\le\epsilon$ 则行数足够，若 $e_->\epsilon$ 则不够。若二者夹住目标则没有结论。试态只给某个候选投影的损失时，可作可行性判断，排除整个预算需要在同一候选集上最优化或给其严格下界。

举例，若试态在给定行数下损失 $x\le\epsilon$，要用此充分条件保证真态也达标，流源谱权下界需满足

$$
p_0\ge \cos^2\!\left(\arcsin\sqrt{\epsilon}-\arcsin\sqrt{x}\right).
\tag{R23}
$$

即使 $x=0$，仍要求 $p_0\ge1-\epsilon$ 才能通过这一条检验。严格的正流源强度本身不能满足该条件。这是充分检验的门槛，并非所有方法都必须依赖流源饱和。

### 5.2 用物理残差替换流源饱和假设

取当前试态 $\psi$ 的配对施密特支撑 $L_\psi,T_\psi$，定义 $\mathcal W_\psi=(I-L_\psi)\otimes(I-T_\psi)$。令 $\mu_\psi=\langle H\rangle_\psi$，$r_\psi=(H-\mu_\psi)\psi$。不论试态是否收敛，都有

$$
\|r_\psi\|^2=
\underbrace{\|\mathcal W_\psi V\psi\|^2}_{\text{同时离开两侧}}
+\underbrace{\|(I-\mathcal W_\psi)r_\psi\|^2}_{\text{其他残差}} .
\tag{R24}
$$

第一项可用 (R12) 估计。对于单切口固定秩且允许在所有合法行、列和中心系数方向自由变分的驻点，第二项在相应完整切空间内为零。证明是将系数矩阵按支撑写成仅左上角有可逆奇异值的形式，固定秩的一阶变化恰可填充左上、左下和右上三个块。驻点对这些方向的导数均为零。若某块未满秩、还有限制其他切口的张量、固定背景、强制轨道角动量或正交条件，上述变化可能不再允许。不能仅凭局部求解收敛删掉第二项。

若已选对目标扇区且其他同扇区根到 $\mu_\psi$ 的距离至少为 $\Delta_\psi>0$，用错扇区权重 $\ell_\psi$ 可取

$$
\sin^2\theta\le \min\{1,\ell_\psi+\|r_\psi\|^2/\Delta_\psi^2\}
\tag{R25}
$$

作为实际夹角的上界，按该右端确定 (R22) 所用的保守角度。若精确在目标扇区、其余谱均不低于 $B_\psi>\mu_\psi$，可进一步用补空间篇 (D25)。式 (R24) 提供区分两类工作的一种方法。如果主要是允许的一阶变化未优化，先在已有行数中优化。若主要来自同时离开两侧的部分，再对其耦合方向考察增加行数。这里的优先级不保证全局最优。

## 6. 能精确检查的参考态为何值得警惕

半链篇 (M9) 至 (M12) 中的参考态为 $O^a\Omega$ 归一化后的 $J^*_{M=0}$，中央切口以参考真空 $\Omega$ 的完整支撑为背景。沿用其中 $R_\ell,C_\ell,G_\ell,H_\ell$，下标符号为参考概率。原有 $(\ell,0)$ 块的左重数密度为

$$
\begin{pmatrix}R_\ell+C_\ell & \sqrt{C_\ell G_\ell}\\
\sqrt{C_\ell G_\ell}&G_\ell\end{pmatrix}.
$$

背景未包含的 $(\ell,1)$ 块仅有 $H_\ell$。取 $1\le\ell\le h-1$ 求和，端点无新增权重。代入 (R3)、(R4) 得

$$
\begin{aligned}
d^*&=\sum_\ell(G_\ell+H_\ell),\\
w^*&=\sum_\ell \frac{C_\ell G_\ell}{R_\ell+C_\ell},\\
u^*&=\sum_\ell\left(H_\ell+\frac{R_\ell G_\ell}{R_\ell+C_\ell}\right),\\
e_{\boldsymbol m}^*&=\sum_\ell(H_\ell+p_{\ell,-}),
\end{aligned}
\tag{R26}
$$

其中 $p_{\ell,-}$ 是该二阶矩阵较小的本征值。中间各层的行列式为 $R_\ell G_\ell>0$，所以 $w^*>0$ 并未令任何一个两行块精确变成一行。额外的 $(\ell,1)$ 也不能与原有的 $(\ell,0)$ 混合。N=20 时，沿用前文闭式，参考态零丢弃需要 29 份，参考真空 11 份，额外 18 份在零误差下没有因重组少掉任何一份。固定非零误差时，需要比较 $p_{\ell,-}$ 和 $H_\ell$ 的尾重。

这个参考态检验还说明 $\|Q_L Q_R\mathbb J^*\|=0$ 可以和 $u^*>0$ 同时成立。把双侧离开真空的权重小直接解释为补空间几乎可以全部重组，会给出错误结论。非零耦合时上述参考态没有被证明是真实最低物理 J，不能把这些份数套给真实体系。

## 7. 将条件落回 N=20 的时间与内存

对每个切口保留同一套真空、S、T 背景。针对 J，在满足同一误差的候选行数中比较完整 G、中间群、双 SU(2) 的实际执行费用。若用 (R22) 检验，把原本固定的 $\boldsymbol m$ 换成候选的 $\boldsymbol m+\boldsymbol k$。补空间篇 (D13) 约束的是给定子群截断下改用完整群的补充拷贝数，它不提供原有子群的真实拷贝数。不得将其与权重比例相乘当作计时结果。

假设旧方案中 J 特有工作占比为 $f_J$，其余不重叠任务的旧占比和加速比分别为 $f_i,r_i$。新增开销占旧总时间的比例为 a，不含已经放进各项的工作。若要求总时间不超过原来的十分之一，令

$$
b_J=1/10-a-\sum_{i\ne J}f_i/r_i .
$$

当 J 仍需正耗时时，必须有 $b_J>0$ 且 $r_J\ge f_J/b_J$。只有假设 J 的主耗时完全由同形状等比例缩小的稠密乘法决定、路径和迭代次数及吞吐均不变时，才可把行列比 $\alpha$ 的门槛写作 $\alpha^3\le b_J/f_J$。真实问题应按分块收缩、重耦合、准备环境、变换和求解次数计总成本。切换只在节约量覆盖额外费用时采用。

同时检查所有时刻的背景、补充和混合环境、J 活跃副本、转换、分解、轨道约束和迭代临时区。即使 J 的活跃维数完全不用增加，后台环境与新旧方向交叉矩阵也可能增加峰值。独立切口的最优方向必须满足 (D28) 的递推相容性，或只作单中心临时变换。$M=0$ 反射奇性不能排除更高奇角动量，需保留严格 $L=1$ 的核或认证泄漏。真空、S、J、T 的物理残差、根序、能隙和所需矩阵元均须分别验收，特别要保护两个能隙比共同的 J 分母。

**最终判断。** 这轮把要求收紧到可审核的三个量，即双侧投影后的跨切口作用、与竞争根的可靠谱隔离、选定行数下的真实谱尾或带误差证书的替代量。它们可以给出足够或不够的条件，也允许在原有行数内先重组、必要时再补方向。现在还缺能在指定物理点同时使这些条件有效的界。不能证明 N=20 同等精度和低峰值内存下十倍加速，也没有证明不可能。
