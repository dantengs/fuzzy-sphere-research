# 球面场平滑与双标度哈密顿量截断 · 段落导读

Field Smearing Is All You Need: From ϕ⁴ to the 3D Ising CFT via Hamiltonian Truncation on the Sphere

Yin-Chen He · [arXiv:2612.37773v1](https://arxiv.org/abs/2612.37773v1) · 2026-12-22 · [原文 PDF](https://arxiv.org/pdf/2612.37773v1) · 8 页中文推导 (`field_smearing.pdf`) · [可编辑的 LaTeX 笔记](field_smearing.tex)

每一条的英文问题是本导读设计的阅读提示，点击可定位作者原段。中文解释指向推导和检验步骤。图表链接直达原图与图注，页码按 PDF v1。

**建议路径**　先看 [表 IV](#T004) 的反例，再读 [模型](#S018)、[共形代数](#S021)、[内外两层求解](#S054) 和 [自旋依赖](#T003)。

## 术语

| 英文 | 中文 | 这里的含义 |
|---|---|---|
| Hamiltonian truncation | 哈密顿量截断 | 按多体自由能量选态 |
| field smearing | 场平滑 | 热核作用于每个场因子 |
| double scaling | 双标度极限 | 使平滑动量尺度随截断一起增大 |
| CFT | 共形场论 | conformal field theory |
| primary / descendant | 初级算符 / 后裔 | 后裔由平移生成元作用得到 |
| OPE | 算符乘积展开 | operator product expansion |
| RMS | 均方根 | root mean square |
| LLL | 最低朗道能级 | lowest Landau level |

## 页码

[1](https://arxiv.org/pdf/2612.37773v1#page=1)　[2](https://arxiv.org/pdf/2612.37773v1#page=2)　[3](https://arxiv.org/pdf/2612.37773v1#page=3)　[4](https://arxiv.org/pdf/2612.37773v1#page=4)　[5](https://arxiv.org/pdf/2612.37773v1#page=5)　[6](https://arxiv.org/pdf/2612.37773v1#page=6)　[7](https://arxiv.org/pdf/2612.37773v1#page=7)　[8](https://arxiv.org/pdf/2612.37773v1#page=8)　[9](https://arxiv.org/pdf/2612.37773v1#page=9)　[10](https://arxiv.org/pdf/2612.37773v1#page=10)　[11](https://arxiv.org/pdf/2612.37773v1#page=11)　[12](https://arxiv.org/pdf/2612.37773v1#page=12)　[13](https://arxiv.org/pdf/2612.37773v1#page=13)　[14](https://arxiv.org/pdf/2612.37773v1#page=14)　[15](https://arxiv.org/pdf/2612.37773v1#page=15)　[16](https://arxiv.org/pdf/2612.37773v1#page=16)　[17](https://arxiv.org/pdf/2612.37773v1#page=17)　[18](https://arxiv.org/pdf/2612.37773v1#page=18)　[19](https://arxiv.org/pdf/2612.37773v1#page=19)　[20](https://arxiv.org/pdf/2612.37773v1#page=20)　[21](https://arxiv.org/pdf/2612.37773v1#page=21)　[22](https://arxiv.org/pdf/2612.37773v1#page=22)　[23](https://arxiv.org/pdf/2612.37773v1#page=23)　[24](https://arxiv.org/pdf/2612.37773v1#page=24)　[25](https://arxiv.org/pdf/2612.37773v1#page=25)　[26](https://arxiv.org/pdf/2612.37773v1#page=26)　[27](https://arxiv.org/pdf/2612.37773v1#page=27)　[28](https://arxiv.org/pdf/2612.37773v1#page=28)　[29](https://arxiv.org/pdf/2612.37773v1#page=29)　[30](https://arxiv.org/pdf/2612.37773v1#page=30)　[31](https://arxiv.org/pdf/2612.37773v1#page=31)

## 摘要

<a id="S001"></a>
**S001**　[p. 1](https://arxiv.org/pdf/2612.37773v1#page=1)  
**Original:** [Which claim is tested at finite cutoff?](https://arxiv.org/html/2612.37773v1#abstract1)  
**中文:** 把低能谱、自举对照和严格连续极限分开读。摘要精度针对四耦合模型的四个低标量。

## I　从球面自由场到平滑核

<a id="S002"></a>
**S002**　[p. 2](https://arxiv.org/pdf/2612.37773v1#page=2)  
**Original:** [What is varied at the transition?](https://arxiv.org/html/2612.37773v1#S1.p1)  
**中文:** 正四次相互作用下，用质量项穿过离散对称性破缺的相变。式 (1) 的裸质量和式 (4) 的共形质量偏移要区分。

<a id="S003"></a>
**S003**　[p. 2](https://arxiv.org/pdf/2612.37773v1#page=2)  
**Original:** [Why put the theory on a sphere?](https://arxiv.org/html/2612.37773v1#S1.p2)  
**中文:** 径向量子化把伸缩变成圆柱上的时间平移，球面能隙因而能测量标度维数。

<a id="S004"></a>
**S004**　[p. 2–3](https://arxiv.org/pdf/2612.37773v1#page=2)  
**Original:** [What role does the fuzzy sphere play?](https://arxiv.org/html/2612.37773v1#S1.p3)  
**中文:** 借鉴它让连续旋转对称性在有限体系仍精确成立的思路。本文换到连续实标量的玻色占据态。

<a id="S005"></a>
**S005**　[p. 3](https://arxiv.org/pdf/2612.37773v1#page=3)  
**Original:** [Which convention fixes the zero mode?](https://arxiv.org/html/2612.37773v1#S1.p4)  
**中文:** 式 (2) 的球谐函数和积分测度配套。$Y_{00}=1$ 时，单位球的零模系数恰为 1。

<a id="S006"></a>
**S006**　[p. 3](https://arxiv.org/pdf/2612.37773v1#page=3)  
**Original:** [What does a Fock state cost?](https://arxiv.org/html/2612.37773v1#S1.p5)  
**中文:** 一个角动量为 $\ell$ 的玻色子消耗 $\ell+1/2$ 的能量预算。零模虽便宜，仍有正能量。

<a id="S007"></a>
**S007**　[p. 3](https://arxiv.org/pdf/2612.37773v1#page=3)  
**Original:** [Which vacuum defines normal ordering?](https://arxiv.org/html/2612.37773v1#S1.p6)  
**中文:** 式 (4) 用自由真空。测量物理矩阵元时则取相互作用基态。

<a id="S008"></a>
**S008**　[p. 4](https://arxiv.org/pdf/2612.37773v1#page=4)  
**Original:** [Why is the space finite?](https://arxiv.org/html/2612.37773v1#S1.p7)  
**中文:** 能量预算同时限制哪些单粒子模出现、每个模最多容纳多少粒子。它仍允许粒子数不同的态混合。

<a id="S009"></a>
**S009**　[p. 4](https://arxiv.org/pdf/2612.37773v1#page=4)  
**Original:** [Does a larger basis guarantee convergence?](https://arxiv.org/html/2612.37773v1#S1.p8)  
**中文:** 每个固定截断都可以定义量子力学，移去截断时还要回答场论的紫外问题。

<a id="S010"></a>
**S010**　[p. 4](https://arxiv.org/pdf/2612.37773v1#page=4)  
**Original:** [How does a spectator affect a local process?](https://arxiv.org/html/2612.37773v1#S1.p9)  
**中文:** 远处的粒子占去能量预算，虚过程可用的相空间随外态改变。笔记第 2 页给出线性发散的示意例子。

<a id="S011"></a>
**S011**　[p. 4](https://arxiv.org/pdf/2612.37773v1#page=4)  
**Original:** [What survives normal ordering?](https://arxiv.org/html/2612.37773v1#S1.p10)  
**中文:** 三维时真空能与质量的紫外问题仍在，不能照搬低维经验。

<a id="S012"></a>
**S012**　[p. 4](https://arxiv.org/pdf/2612.37773v1#page=4)  
**Original:** [What would a counterterm approach change?](https://arxiv.org/html/2612.37773v1#S1.p11)  
**中文:** 有效哈密顿量路线直接估计被丢弃态的影响。本文通过改变顶角及取极限方式，降低对截断边界的敏感性。

<a id="S013"></a>
**S013**　[p. 5](https://arxiv.org/pdf/2612.37773v1#page=5)  
**Original:** [What behaves like an oscillator?](https://arxiv.org/html/2612.37773v1#S1.p12)  
**中文:** 模糊球的长波、低密度自旋翻转近似振子，微观费米子仍满足泡利约束。

<a id="S014"></a>
**S014**　[p. 5](https://arxiv.org/pdf/2612.37773v1#page=5)  
**Original:** [What is shared with tensor networks?](https://arxiv.org/html/2612.37773v1#S1.p13)  
**中文:** 比较不同的球面方案，抽出相互作用中局域场的空间平滑。这个观察提供动机，不能说明所有方案等价。

<a id="S015"></a>
**S015**　[p. 5–6](https://arxiv.org/pdf/2612.37773v1#page=5)  
**Original:** [Which modes are suppressed?](https://arxiv.org/html/2612.37773v1#S1.p14)  
**中文:** 热核对每个角动量模单独作用。脚注 4 把形状因子与 Wigner $3j$ 符号联系起来。笔记第 2 页给出有限乘积形式。

<a id="S016"></a>
**S016**　[p. 6](https://arxiv.org/pdf/2612.37773v1#page=6)  
**Original:** [Why avoid nested limits?](https://arxiv.org/html/2612.37773v1#S1.p15)  
**中文:** 先固定平滑再移去总能量截断，需要对许多个平滑尺度重复做外推。

<a id="S017"></a>
**S017**　[p. 6](https://arxiv.org/pdf/2612.37773v1#page=6)  
**Original:** [Which power is motivated by the LLL?](https://arxiv.org/html/2612.37773v1#S1.p16)  
**中文:** 平方根路径让两个尺度同比增长。这里的类比对象是最低朗道能级的平滑尺度。

## II　双标度哈密顿量

<a id="S018"></a>
**S018**　[p. 6–7](https://arxiv.org/pdf/2612.37773v1#page=6)  
**Original:** [How are the bare couplings defined?](https://arxiv.org/html/2612.37773v1#S2.p1)  
**中文:** 量纲分析给出 $r=\delta m^2/\kappa^2$ 与 $g=\lambda/\kappa$。式 (8) 投影的是已完成正规序的哈密顿量。

<a id="S019"></a>
**S019**　[p. 7](https://arxiv.org/pdf/2612.37773v1#page=7)  
**Original:** [Is a critical line established?](https://arxiv.org/html/2612.37773v1#S2.p2)  
**中文:** 固定不同的正 $g$ 再只调 $r$，可以检验临界线的普适性。作者把这列为后续问题。

## II A　共形塔和定标

<a id="S020"></a>
**S020**　[p. 7](https://arxiv.org/pdf/2612.37773v1#page=7)  
**Original:** [Which gap sets the unit?](https://arxiv.org/html/2612.37773v1#S2.SS1.p1)  
**中文:** 用最低两个奇标量的能差除以 2。图 1 的原始能隙和表 I 里区分混合后的初级态属于两种读数。

<a id="F001"></a>
> **[Fig. 1 · 两耦合低谱](https://arxiv.org/html/2612.37773v1#S2.F1)**　[p. 8](https://arxiv.org/pdf/2612.37773v1#page=8)　F001 / C001  
> 每个对称扇区内按能量匹配参考态。在接近简并处，光看横线和点的距离不能唯一识别态。

<a id="T001"></a>
> **[Table I · 两耦合初级态](https://arxiv.org/html/2612.37773v1#S2.T1)**　[p. 9](https://arxiv.org/pdf/2612.37773v1#page=9)　T001 / C002  
> 核对其中哪些自旋非零的初级态还经过生成元分析。

<a id="S021"></a>
**S021**　[p. 7–9](https://arxiv.org/pdf/2612.37773v1#page=7)  
**Original:** [What makes the fit self-consistent?](https://arxiv.org/html/2612.37773v1#S2.SS1.p2)  
**中文:** 每次用当前能谱确定 $\Delta_\sigma$，再用式 (9) 的湮灭与归一化关系约束生成元。具体步骤见附录 A。

## II B　OPE 与关联函数

<a id="S022"></a>
**S022**　[p. 9–10](https://arxiv.org/pdf/2612.37773v1#page=9)  
**Original:** [Which normalization cancels?](https://arxiv.org/html/2612.37773v1#S2.SS2.p1)  
**中文:** 三点与两点矩阵元作比消去局域场的首项系数。偶标量还需扣真空期望。高维算符混合仍可留下误差。

<a id="S023"></a>
**S023**　[p. 10](https://arxiv.org/pdf/2612.37773v1#page=10)  
**Original:** [How many kernels enter the correlator?](https://arxiv.org/html/2612.37773v1#S2.SS2.p2)  
**中文:** 两端各平滑一次，勒让德展开系数乘 $f_\ell^2$。笔记第 7 页补充了裸系数递推。

<a id="F002"></a>
> **[Fig. 2 · 算符匹配与角向关联](https://arxiv.org/html/2612.37773v1#S2.F2)**　[p. 11](https://arxiv.org/pdf/2612.37773v1#page=11)　F002 / C003  
> 先比较前两幅的两种外推，再看后两幅误差曲线用了哪个参考函数。

## II C　两种截断误差

<a id="S024"></a>
**S024**　[p. 11](https://arxiv.org/pdf/2612.37773v1#page=11)  
**Original:** [What does the cutoff scan control?](https://arxiv.org/html/2612.37773v1#S2.SS3.p1)  
**中文:** 改变 $W$ 和 $\rho$ 时都重新调节微观耦合。因此扫描衡量每个截断下自洽方案的表现。

<a id="S025"></a>
**S025**　[p. 11](https://arxiv.org/pdf/2612.37773v1#page=11)  
**Original:** [Which errors compete?](https://arxiv.org/html/2612.37773v1#S2.SS3.p2)  
**中文:** 删除高能基矢与模糊局域插入会带来不同误差。二者都能改动低能谱。

<a id="S026"></a>
**S026**　[p. 12](https://arxiv.org/pdf/2612.37773v1#page=12)  
**Original:** [What sets the amount of available phase space?](https://arxiv.org/html/2612.37773v1#S2.SS3.p3)  
**中文:** $W/\kappa$ 衡量保留的总能量相对单场动量尺度有多大。$\kappa$ 决定单位球能分辨多短的距离。

<a id="S027"></a>
**S027**　[p. 12](https://arxiv.org/pdf/2612.37773v1#page=12)  
**Original:** [How does increasing the prefactor change the field?](https://arxiv.org/html/2612.37773v1#S2.SS3.p4)  
**中文:** 固定 $W$ 增大 $\rho$，平滑变弱。对短距离分辨有利，但截断边界的影响也可能增大。

<a id="S028"></a>
**S028**　[p. 12](https://arxiv.org/pdf/2612.37773v1#page=12)  
**Original:** [Which states enter each score?](https://arxiv.org/html/2612.37773v1#S2.SS3.p5)  
**中文:** 三态组是 $\sigma,\varepsilon,T$。九态组再放入两个标量塔至二级的六个后裔。

<a id="S029"></a>
**S029**　[p. 12–13](https://arxiv.org/pdf/2612.37773v1#page=12)  
**Original:** [Does one prefactor optimize everything?](https://arxiv.org/html/2612.37773v1#S2.SS3.p6)  
**中文:** 图 3 的两套指标对 $\rho$ 的偏好不同。仅凭一组初级态选出的参数未必改善整座塔。

<a id="F003"></a>
> **[Fig. 3 · 两组态的截断扫描](https://arxiv.org/html/2612.37773v1#S2.F3)**　[p. 12](https://arxiv.org/pdf/2612.37773v1#page=12)　F003 / C004  
> 固定一条颜色看截断依赖，再固定最右端看哪种平滑更好。

<a id="S030"></a>
**S030**　[p. 13](https://arxiv.org/pdf/2612.37773v1#page=13)  
**Original:** [What appears to stabilize?](https://arxiv.org/html/2612.37773v1#S2.SS3.p7)  
**中文:** 图 4 要同时看无量纲耦合和有量纲耦合。无量纲比值趋稳与有量纲耦合继续增大可以同时发生。

<a id="F004"></a>
> **[Fig. 4 · 裸耦合的变化](https://arxiv.org/html/2612.37773v1#S2.F4)**　[p. 13](https://arxiv.org/pdf/2612.37773v1#page=13)　F004 / C005  
> 右图的质量偏移与四次耦合平方之比消去显式的尺度幂次。

## III　导数相互作用

<a id="S031"></a>
**S031**　[p. 13–14](https://arxiv.org/pdf/2612.37773v1#page=13)  
**Original:** [Which derivatives enter the action of the Hamiltonian?](https://arxiv.org/html/2612.37773v1#S3.p1)  
**中文:** 式 (10) 同时引入空间和实时间导数。时间导数由自由哈密顿量定义。

<a id="S032"></a>
**S032**　[p. 14](https://arxiv.org/pdf/2612.37773v1#page=14)  
**Original:** [Which coefficients are refitted?](https://arxiv.org/html/2612.37773v1#S3.p2)  
**中文:** 加入两个导数方向后重新选择全部四个微观参数。还要同时扩展生成元的候选密度。

<a id="S033"></a>
**S033**　[p. 14–15](https://arxiv.org/pdf/2612.37773v1#page=14)  
**Original:** [How should an improvement be measured?](https://arxiv.org/html/2612.37773v1#S3.p3)  
**中文:** 固定同样的态集合和能量标尺，对比原始能隙。图 5 把三态与七态分开报告。

<a id="F005"></a>
> **[Fig. 5 · 导数项的效果](https://arxiv.org/html/2612.37773v1#S3.F5)**　[p. 14](https://arxiv.org/pdf/2612.37773v1#page=14)　F005 / C006  
> 留意最右下角给出的带符号误差，特别是应力张量。

<a id="S034"></a>
**S034**　[p. 15](https://arxiv.org/pdf/2612.37773v1#page=15)  
**Original:** [What happens at larger spin?](https://arxiv.org/html/2612.37773v1#S3.p4)  
**中文:** 表 III 呈现显著自旋依赖。单看标量不足以决定同一方案对高自旋的价值。

<a id="F006"></a>
> **[Fig. 6 · 四耦合低谱](https://arxiv.org/html/2612.37773v1#S3.F6)**　[p. 15](https://arxiv.org/pdf/2612.37773v1#page=15)　F006 / C007  
> 横向同图 1 比较时保持相同能量标尺。

<a id="T002"></a>
> **[Table II · 四耦合初级态](https://arxiv.org/html/2612.37773v1#S3.T2)**　[p. 16](https://arxiv.org/pdf/2612.37773v1#page=16)　T002 / C008  
> 关注自旋 4 的初级算符 $C$ 与应力张量的二级后裔的混合。

<a id="T003"></a>
> **[Table III · 按自旋分组的原始能隙](https://arxiv.org/html/2612.37773v1#S3.T3)**　[p. 16](https://arxiv.org/pdf/2612.37773v1#page=16)　T003 / C009  
> 先看每组态数，再比较两行相对均方根偏差。参见技术笔记第 6 页。

## IV　平滑路径的对照

<a id="S035"></a>
**S035**　[p. 16](https://arxiv.org/pdf/2612.37773v1#page=16)  
**Original:** [What is special about a sublinear power?](https://arxiv.org/html/2612.37773v1#S4.p1)  
**中文:** $0<\alpha<1$ 让 $\kappa$ 和 $W/\kappa$ 都发散。这是尺度条件，仍需单独检验是否流向目标理论。

<a id="S036"></a>
**S036**　[p. 16–17](https://arxiv.org/pdf/2612.37773v1#page=16)  
**Original:** [Which alternatives were actually tested?](https://arxiv.org/html/2612.37773v1#S4.p2)  
**中文:** 主要对照为平方根路径、线性路径和完全不平滑。中间指数的相界没有测定。

<a id="S037"></a>
**S037**　[p. 17](https://arxiv.org/pdf/2612.37773v1#page=17)  
**Original:** [How is the unsmeared control defined?](https://arxiv.org/html/2612.37773v1#S4.p3)  
**中文:** 去掉热核时直接调节有量纲的质量偏移和四次耦合，避免把发散的 $\kappa$ 代入固定的 $r,g$。

<a id="S038"></a>
**S038**　[p. 17](https://arxiv.org/pdf/2612.37773v1#page=17)  
**Original:** [Can an entire tower drift together?](https://arxiv.org/html/2612.37773v1#S4.p4)  
**中文:** 图 7 的奇偶截断分支与接近整数的塔内间距同时存在。笔记第 1 页用共同偏移解释这一现象。

<a id="F007"></a>
> **[Fig. 7 · 总能量上限的奇偶效应](https://arxiv.org/html/2612.37773v1#S4.F7)**　[p. 17](https://arxiv.org/pdf/2612.37773v1#page=17)　F007 / C010  
> 将首幅的绝对维数和末幅的一级间距放在一起看。

<a id="S039"></a>
**S039**　[p. 18](https://arxiv.org/pdf/2612.37773v1#page=18)  
**Original:** [How many spacings remain independent?](https://arxiv.org/html/2612.37773v1#S4.p5)  
**中文:** 六个后裔中一个已经定标。其余五个的相对残差以实测初级维数加后裔级数为分母。

<a id="T004"></a>
> **[Table IV · 保持截断，改变平滑](https://arxiv.org/html/2612.37773v1#S4.T4)**　[p. 18](https://arxiv.org/pdf/2612.37773v1#page=18)　T004 / C011  
> 同一行对照绝对维数、一级间距和最后一列。最后一列最小的方案并未给出最准确的初级维数。

<a id="S040"></a>
**S040**　[p. 18](https://arxiv.org/pdf/2612.37773v1#page=18)  
**Original:** [Is a monotone window decisive?](https://arxiv.org/html/2612.37773v1#S4.p6)  
**中文:** 线性路径的不同观测量可以在不同截断处转向。挑选一小段平滑下降区间会遗漏反转。

<a id="F008"></a>
> **[Fig. 8 · 线性路径的反转](https://arxiv.org/html/2612.37773v1#S4.F8)**　[p. 19](https://arxiv.org/pdf/2612.37773v1#page=19)　F008 / C012  
> 纵轴为对数刻度，区分奇偶交替和总体趋势。

<a id="S041"></a>
**S041**　[p. 18](https://arxiv.org/pdf/2612.37773v1#page=18)  
**Original:** [What stays fixed for linear scaling?](https://arxiv.org/html/2612.37773v1#S4.p7)  
**中文:** $W/\kappa=1/\rho$ 不再增大。有限分辨率误差的改善有可能暂时掩盖截断误差。

## V　讨论与未决问题

<a id="S042"></a>
**S042**　[p. 19](https://arxiv.org/pdf/2612.37773v1#page=19)  
**Original:** [Could the construction use a different manifold?](https://arxiv.org/html/2612.37773v1#S5.p1)  
**中文:** 热核在其他空间流形上也可定义。球面特有的态算符对应和旋转分块需要另行考虑。

<a id="S043"></a>
**S043**　[p. 19](https://arxiv.org/pdf/2612.37773v1#page=19)  
**Original:** [Which exponent remains unknown?](https://arxiv.org/html/2612.37773v1#S5.p2)  
**中文:** 临界指数 $\alpha_c$ 的范围是作者猜想。文中没有解析证明任何一整段指数都有效。

<a id="S044"></a>
**S044**　[p. 19–20](https://arxiv.org/pdf/2612.37773v1#page=19)  
**Original:** [How could universality be tested?](https://arxiv.org/html/2612.37773v1#S5.p3)  
**中文:** 在多个固定的正四次耦合处只调质量，比较低谱和关联函数随截断的共同极限。

<a id="S045"></a>
**S045**　[p. 20](https://arxiv.org/pdf/2612.37773v1#page=20)  
**Original:** [Can irrelevant directions be reduced?](https://arxiv.org/html/2612.37773v1#S5.p4)  
**中文:** 增加对称性允许的算符或改变平滑核，可能减小有限截断修正。应预留足够的检验量。

<a id="S046"></a>
**S046**　[p. 20](https://arxiv.org/pdf/2612.37773v1#page=20)  
**Original:** [Which limit probes the renormalization group flow?](https://arxiv.org/html/2612.37773v1#S5.p5)  
**中文:** 固定有量纲耦合改变半径，可望追踪自由理论到 Ising 的流。与本文有限无量纲耦合的路径有别。

<a id="S047"></a>
**S047**　[p. 20](https://arxiv.org/pdf/2612.37773v1#page=20)  
**Original:** [What changes in a gauge theory?](https://arxiv.org/html/2612.37773v1#S5.p6)  
**中文:** 推广到规范场时，平滑和截断都需与高斯定律兼容。作者没有在本文完成这一推广。

<a id="S048"></a>
**S048**　[p. 20–21](https://arxiv.org/pdf/2612.37773v1#page=20)  
**Original:** [Why are finite matrices interesting mathematically?](https://arxiv.org/html/2612.37773v1#S5.p7)  
**中文:** 每个截断下都能明确地定义有限矩阵，空间仍连续。极限理论的局域性仍须建立。

<a id="S049"></a>
**S049**　[p. 21](https://arxiv.org/pdf/2612.37773v1#page=21)  
**Original:** [What would a rigorous result require?](https://arxiv.org/html/2612.37773v1#S5.p8)  
**中文:** 证明所构造的矩阵序列在适当极限中产生局域相互作用共形场论，超出了现有有限截断证据。

## 致谢与研究分工

<a id="S050"></a>
**S050**　[p. 21–22](https://arxiv.org/pdf/2612.37773v1#page=21)  
**Original:** [What role did AI play?](https://arxiv.org/html/2612.37773v1#S5.acknowledgements1)  
**中文:** 作者在致谢中说明 ChatGPT 6.3 Astra 编写了数值代码并辅助写作，由作者对代码、结果和稿件负责。该声明不代表独立复现。

## 附录 A　自洽调参

<a id="S051"></a>
**S051**　[p. 22](https://arxiv.org/pdf/2612.37773v1#page=22)  
**Original:** [How are raising and lowering separated?](https://arxiv.org/html/2612.37773v1#A1.p1)  
**中文:** 式 (A1)–(A2) 将能量密度偶极矩与它和伸缩生成元的对易子组合，分离平移与特殊共形变换。

<a id="S052"></a>
**S052**　[p. 22](https://arxiv.org/pdf/2612.37773v1#page=22)  
**Original:** [How many density directions are available?](https://arxiv.org/html/2612.37773v1#A1.p2)  
**中文:** 基础方案使用四项，导数方案使用六项。生成元的参数个数与微观参数个数不同。

<a id="S053"></a>
**S053**　[p. 22–23](https://arxiv.org/pdf/2612.37773v1#page=22)  
**Original:** [Why fit the dipole independently?](https://arxiv.org/html/2612.37773v1#A1.p3)  
**中文:** 无边界球面上总导数积分为零，但乘上法向量再积分却能改变偶极矩。式 (A6) 的因子来自 $\ell=1$。

<a id="S054"></a>
**S054**　[p. 23](https://arxiv.org/pdf/2612.37773v1#page=23)  
**Original:** [Which branch is followed?](https://arxiv.org/html/2612.37773v1#A1.p4)  
**中文:** 每个试探点用式 (A7) 重定标，要求最低奇标量维数高于三维自由标量的幺正下界。

<a id="S055"></a>
**S055**　[p. 23](https://arxiv.org/pdf/2612.37773v1#page=23)  
**Original:** [Where does the energy damping apply?](https://arxiv.org/html/2612.37773v1#A1.p5)  
**中文:** 两个湮灭残差以各自奇偶性下最低矢量态为能量零点，指数权重只用于这两项。

<a id="S056"></a>
**S056**　[p. 23](https://arxiv.org/pdf/2612.37773v1#page=23)  
**Original:** [Which eigenvector is used?](https://arxiv.org/html/2612.37773v1#A1.p6)  
**中文:** 绝对值最大的广义本征值确定方向。用二级标量后裔矩阵元定模长，再以自由项系数为正固定整体符号。

<a id="S057"></a>
**S057**　[p. 23](https://arxiv.org/pdf/2612.37773v1#page=23)  
**Original:** [Which part belongs to the outer fit?](https://arxiv.org/html/2612.37773v1#A1.p7)  
**中文:** 单方向的生成元作用范数在外层加入代价。每次试探都重求内层，两个归一化条件均不加指数权重。

## 参考文献

<a id="S058"></a>
**S058**　[p. 24–31](https://arxiv.org/pdf/2612.37773v1#page=24)  
**Original:** [Which sources are most useful next?](https://arxiv.org/html/2612.37773v1#bib)  
**中文:** 按 PDF 编号，先读 [18]、[20] 的生成元和混合处理，再读 [25] 的模糊球振子、[67] 的截断问题和 [74] 的连续张量网络。[80] 标为未发表。

## 阅读之后

论文把三个问题分开了。热核改变哪些高动量模能强烈耦合，总能量投影决定保留哪些多体态，共形生成元检验波函数是否符合预期的共形表示。三种作用可以分别测试。

### 与本地两条路线的关系

下列链接用于比对项目约定，不代表重新运行过这些计算。相对路径从本文件所在目录起算。

- 普通 O(5) 的六味模型 (`O5_VECTOR_BRANCH_AUDIT_AND_TARGET.md#L116>`)、生成元候选与窗口问题 (`O5_VECTOR_BRANCH_AUDIT_AND_TARGET.md#L183>`)、原扫描的拟合量 (`O5_VECTOR_BRANCH_AUDIT_AND_TARGET.md#L307>`)。
- SO(5) 退禁闭模型的四味半填充约定 (`SO5DQCP_BRANCHES.md#L8>`)、旧 N=10 定标和训练量 (`coupling_decision.json#L44>`)、当前工作区的量子蒙特卡洛模型约定 (`README.md`)。
- 关联论文包括 [模糊球生成元](https://arxiv.org/abs/2409.02998)、[初级态的 K 投影](https://arxiv.org/abs/2602.04958)、[普通 O(N) 矢量模型](https://arxiv.org/abs/2512.02234) 和 [SO(5) 退禁闭模型](https://arxiv.org/abs/2306.16435)。

原文索引 (`source_map.json`) · [版本与核对说明](translation_notes.md)
