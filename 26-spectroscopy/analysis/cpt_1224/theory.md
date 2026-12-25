# SO(5) 球面能谱的有限尺寸检验

本记录只使用已保存的精确对角化（ED）与密度矩阵重整化群（DMRG）结果。未求解新本征态。分析目标是检验修正模型能否自洽，不给未经识别的热力学耦合赋值。

## 记号与约定

$N$ 是轨道数。$g=V/U$ 是 $H_d-gH_p$ 中密度与配对相互作用的相对强度。记 $D_i=E_i-E_0$，$Y_i=2D_i/D_J$，$F=Y_T-3$。大写 $T$ 只用于应力张量，小写 $t$ 用于内部对称无迹二阶张量。原始 ED 表中的 Delta_T 对应这里的 $Y_t$，Delta_stress 对应 $Y_T$。

以磁长为单位可取 $R^2=(N-1)/2$。若用 $R\propto\sqrt{N}$，会重排解析的 $1/N$ 修正。记 $X_a$ 为经单位二点函数归一化的非恒等、偶宇称、内部单态的时空标量初级算符，维数为 $h_a$。定义 $\bar X_a=\int d\Omega\,X_a/(4\pi)$。哈密顿量在柱面单位下写为 $RH/v=D+\sum_a u_a\bar X_a+\cdots$，省略单位算符，$D$ 为膨胀生成元。若文献采用未除以 $4\pi$ 的积分，则这里的 $u_a=4\pi g_a$。公因子 $v$ 包括与 $D$ 成正比的扰动。

在没有显著近简并混合时，一阶无量纲能隙偏移为
$$
\delta_i=\sum_a u_a f_{ia},\qquad
f_{ia}=\langle i|\bar X_a|i\rangle-\langle 0|\bar X_a|0\rangle .
$$
固定点柱面真空的非恒等标量初级算符一点函数为零。令 $j=\delta_J$，$\tau=\delta_T$。则
$$
Y_i=\Delta_i^*+\delta_i-\frac{\Delta_i^*}2j+O(u^2),\quad
F=\frac{2\tau-3j}{2+j}.
$$
最后一个等式按完整偏移定义时精确成立。仅从两个能隙无法区分共同的速度修正和 $j,\tau$。以下是增加后裔输入后对特定微扰模型的相容性检验。

## 一阶检验的推导

先考虑一个维数 $h$ 的标量 $X$。$J$ 的外态取正交归一化，内部指标固定。定义 $F_{ij}(x)=\langle J_i|X(x)|J_j\rangle$，$n=x/r$。由旋转对称和原点电流守恒，偶宇称部分为
$$
F_{ij}=r^{-h}b[(2-h)\delta_{ij}+h n_i n_j].
$$
对一般 $A\delta_{ij}+B n_i n_j$，守恒给 $-hA+(2-h)B=0$。球平均给 $f_J=2(3-h)b/3$。$b$ 是本式定义的张量结构系数。文献的另一种等价归一化见 [O(2) 球面工作，附录 F](https://arxiv.org/pdf/2604.18705#page=31)。

对 $T$，采用 [Läuchli 等，附录 B.4，式 (86)–(89)](https://arxiv.org/pdf/2504.00842#page=38) 的 box basis 约定，
$$
f_T=\frac2{15}\lambda^0-\frac13\lambda^1+\lambda^2
=\frac{4(h-3)(h-5)}{5h(h+2)}\lambda^0.
$$
这里 $\lambda^k$ 是 $\langle TTX\rangle$ 的三个张量结构系数，守恒使它们仅剩一个自由系数。两式中的近边缘零点只针对球平均的一阶项，要求相应系数正则。

以下为本次推导。$P_b$ 与 $K_a=P_a^\dagger$ 分别为平移生成元和特殊共形生成元。令 $G_{ai,bj}=\langle J_i|K_aP_b|J_j\rangle$。把 $K_a$ 向右对易、$P_b$ 向左对易，使用
$$
[K_a,X(x)]=[2x_a(x\cdot\partial+h)-r^2\partial_a]X(x),
\qquad \langle J_i|X(x)P_b|J_j\rangle=-\partial_b F_{ij}.
$$
在 $r=1$ 处取角平均得到
$$
\langle J_i|K_a\bar X P_b|J_j\rangle
=G_{ai,bj} f_J + \overline{\partial_b(r^2\partial_a F_{ij})}.
$$
第二项使用 $\overline{n_an_b}=\delta_{ab}/3$ 和 $\overline{n_an_bn_in_j}=(\delta_{ab}\delta_{ij}+\delta_{ai}\delta_{bj}+\delta_{aj}\delta_{bi})/15$ 化简为
$$
\frac{(3-h)^2hb}{15}
(-4\delta_{ab}\delta_{ij}+\delta_{ai}\delta_{bj}+\delta_{aj}\delta_{bi}).
$$
对反对称、自旋二对称无迹、迹三个子空间，括号本征值依次为 $-5,-3,0$，$G$ 的本征值为 $2,6,0$。迹为守恒的零范数态，应先去掉。置 $C=h(h-3)$，归一化后两个非零子空间相对于 $J$ 的能量移动因子为 $1+C/4,1+C/20$。它们也满足加权迹检验 $3(2)/4+5(6)/20=3$。

对应 $T$ 的 $L=2,3$ 两个一级后裔因子为 $1+C/6,1+C/42$，见 [同文式 (83)–(84)](https://arxiv.org/pdf/2504.00842#page=37)。令 $e^J_L=Y_{(PJ)_L}-Y_J-1$，$e^T_L=Y_{(PT)_L}-Y_T-1$。对多个标量叠加，写 $j_a=u_af_{Ja}$，$\tau_a=u_af_{Ta}$，则
$$
(e^J_1,e^J_2)=-\tfrac j2(1,1)+\sum_a C_a j_a (1/4,1/20),
$$
$$
(e^T_2,e^T_3)=-\tfrac j2(1,1)+\sum_a C_a\tau_a (1/6,1/42).
$$
由此必须有
$$
j_J=(e^J_1-5e^J_2)/2,\quad j_T=(e^T_2-7e^T_3)/3,\quad j_T-j_J=O(u^2).
$$
若保留能隙分母，两个组合的一阶分子均给 $j/(1+j/2)$。因此单独保留分母的非线性不会消掉两个组合的差。两组数都依赖一阶标量假设，不能作为独立测得的速度。若有时空自旋非零但与球面旋转相容的扰动、近简并混合、后裔误配或高阶效应，检验可以失败。差值本身不指定这些来源的相对贡献。

## 如何使用数表

- fixed.csv 取历史 stfig5_wide.csv 的 160 个点并补入固定耦合诊断表。有能量的格子按 $Y_i$ 重算，空格保持缺失。大范围扫描按量子数的最低候选识态。单态仅限所搜交换偶区。m2 用 SO(5) 五分量和，m2_over_A2 用单分量与同分量振幅。两个量均不是动量相关比。
- matched.csv 用已冻结分类的一级亲子标签提取 32 个后裔。J1、J2 分别指流塔的 $L=1,2$，T2、T3 指应力塔的 $L=2,3$，数值为 $Y$。weight 为历史亲子投影权重，非概率误差。null_difference 是上式 $j_T-j_J$。
- responses.csv 给出定标附近小区间 ED 割线，以及同点 DMRG 态给出的 Hellmann–Feynman 斜率估计。$Y_i'=[2(E_i'-E_0')-Y_i(E_J'-E_0')]/D_J$。固定键维下不能据此给出截断误差界。N=14 只用同父态复算 A/B，两端未验收扫描未参与。
- m2_checks.csv 检查 $(N-\mathrm{shift})^p\langle m^2\rangle$ 的变号区间。线性插值仅用于展示对试探指数与尺寸约定的敏感度。空白意味着可用采样点间未见变号。没有把插值点当作实测。
- audit.py 和 plot.py 依次重建数表和图，路径相对现有项目树。只读取历史数据，写入本目录。图中未对未知截断误差画误差棒。

物理语境参见 [Zhou 等式 (13)–(21)、表 V、注 62](https://arxiv.org/pdf/2306.16435)、[Li 与 Shen 图 6 和附录 B](https://arxiv.org/pdf/2611.20214#page=24)、[Liao 图 3、图 S4](https://arxiv.org/pdf/2605.03700#page=7)。后两种研究中涉及的匹配序列和热力学转变点需要分别理解。
