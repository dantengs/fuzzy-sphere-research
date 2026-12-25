# 真空与 S 初始双根的第三个严格方向及物理矩阵元

**[后续复审](S_T_可实施性复审.md)**　以下为解析条件。关于 N=20 的可实施性，以复审中的证据范围为准。

**2026-12-23 · 纯解析 · 先解初态问题**

承接[轨道约束篇](S_T_完整轨道角动量与分层约化DMRG.md)式 (S14) 至 (S18)，并使用[物理 H 与参考态篇](Spin5_N20_固定精度分块与收缩成本.md)式 (1)、(8)、(10) 至 (14)。[一般双根、隐式约束和扫描篇](S_T_严格双根解冻与一阶约束.md)给出为何中央核会冻结、怎样鉴别左右扩基及移心条件。只读了委托指定的两份公开诊断文档。以下恒等式独立于它们的计时和数值。

## 0. 结论及适用面

取 $N\ge6$、$g>0$，初始空间严格等于 $\mathcal X=\operatorname{span}\{\Omega,H\Omega\}$，其中 $\Omega$ 是每轨道满占味 1、3 后的 Spin(5) 单态投影并归一化。下文将它与诊断所说的 $F$ 对应，适用前需确认具体初态确为此定义。全链半填充，物理 $H=H_d-gH_p$。不额外假定粒子空穴宇称。

1. 用 (S14) 的带状标量源作用在 $\Omega$ 上，减掉整个旧双根分量，必有非零的第三个严格 $(L,G)=(0,\mathbf1)$ 方向。它与物理残差有严格非零的耦合。把它完整带入后解三维物理 Ritz 问题，两个有序变分能量都会严格下降。这里无须对 $H\Omega$ 再完整作用一次 H 来构造候选。
2. 在所有单次内部单态配对作用于 $\Omega$ 的轨道标量中，能精确写出最优残差方向。接近最优的简单选择是次高对角动量投影。它在大 N 极限捕获这一层可见残差**平方**的 $80/81$。这是解析极限，分母没有包含更高配对层。下文给有限 N 的精确表达式。
3. 带状源在任一切口增加的 Spin(5) 多重态份数至多线性长大。一般单次标量源相对已保留的完整初始双根，在链较短一侧有二次上界。两者均不能推成收敛后的键维或十倍加速结论。所有非零性均要求相应支撑可用。

## 1. 参考态的配对坐标

令 $j=(N-1)/2,\ s=2j=N-1,\ Q=2s+1$，$\mathcal W=\mathrm{Sym}^2 V_j$，$D=\dim\mathcal W=N(N+1)/2$。$\Pi_l$ 为两轨道合成角动量 l 的投影，在 $\mathcal W$ 上仅 $l=s,s-2,\ldots$ 存在。写 $\Pi=\Pi_s$，$I=I_{\mathcal W}$。对称归一轨道对基为 $F_\alpha$。四味辛张量 $\mathcal J_{13}=\mathcal J_{24}=1$，反向为负。记

$$
B^\dagger(F)=\frac1{\sqrt8}\sum_{ijab}F_{ij}\mathcal J_{ab}c^\dagger_{ia}c^\dagger_{jb},\qquad
\mathcal O(A)=2\sum_{\alpha\beta}A_{\alpha\beta}B^\dagger(F_\alpha)B(F_\beta).
\tag{A1}
$$

定义 $\mathcal D(A)$ 为同一轨道核、内部配对从归一单态改成全体反对称内部对的和，系数仍为 2。于是 $H_d=\mathcal D(\Pi),\ H_p=\mathcal O(\Pi)$。设 $P_x=|x\rangle\langle x|$ 为自旋 j 相干态投影，$d\mu$ 为质量 1 的球面测度。由 $\Pi=Q\int P_x\otimes P_x\,d\mu(x)$，在粒子数 $2N$ 时 $H_d-2Q=Q\int(n_x-2)^2d\mu(x)$，$n_x$ 为该相干轨道的四味总占据数。

对轨道标量 $A=\sum_l a_l\Pi_l$，若 $\mathrm{Tr}\,A=0$，则任何单腿部分迹都为零。理由是旋转不变性与一粒子空间不可约。令 $\chi_A=\mathcal O(A)\Omega$，**本篇此符号未归一**。由前文的等距关系，

$$
\langle\Omega|\chi_A\rangle=0,\qquad
\langle\chi_A|\chi_B\rangle=\nu\,\mathrm{Tr}(A^\dagger B),\qquad
\nu=Z_{N-2}/Z_N,\quad Z_b=\frac6{(b+2)(b+3)}.
\tag{A2}
$$

令 $C=\Pi-(Q/D)I$。因 $H_d\Omega=2Q\Omega$，有 $(H-\langle H\rangle_\Omega)\Omega=-g\chi_C$。所以 $\mathcal X=\operatorname{span}\{\Omega,\chi_C\}$。所有要检验的新方向可先取实标量 K，条件为

$$
K\Pi=0,\quad \mathrm{Tr}\,K=0,\qquad
K=\sum_{l\in\mathcal L}k_l\Pi_l,\qquad
\mathcal L=\{s-2,s-4,\ldots\}\cap\mathbb Z_{\ge0}.
\tag{A3}
$$

于是 $\chi_K\perp\mathcal X$，且 $\langle\chi_K|H|\Omega\rangle=0$。问题只剩 $\langle\chi_K|H|\chi_C\rangle$ 能否非零。单凭两个向量有相同量子数不能回答它。

## 2. 物理两项的精确合并

定义正算符及其轨道投影值

$$
F_{\rm orb}=Q^2\!\iint
|\langle x|y\rangle|^2(P_x\otimes P_y)\,d\mu(x)d\mu(y),\qquad
f_l=\mathrm{Tr}(\Pi_l F_{\rm orb})/(2l+1).
\tag{A4}
$$

这里 $F_{\rm orb}$ 在有序双轨道空间上定义，用于 $\mathcal W$ 时限制到对称部分。**核心恒等式**为

$$
\boxed{\ \langle\chi_K|H|\chi_C\rangle
=-8\nu\left(1+\frac{g}{2(N-1)}\right)\mathrm{Tr}(K F_{\rm orb}) .\ }
\tag{A5}
$$

### 2.1 密度项

$\Omega$ 在任何轨道基都每轨道占据 2，故 $(n_x-2)\Omega=0$。写 $d_x=P_x\otimes I_1+I_1\otimes P_x$，$I_1$ 为一粒子恒等。由一体对配对算符的对易关系及 (A2)，

$$
\begin{aligned}
\langle\chi_K|H_d|\chi_C\rangle
&=\nu Q\int\mathrm{Tr}\, K[d_x,[d_x,\Pi]]\,d\mu(x)\\
&=-2\nu Q\int\mathrm{Tr}\, Kd_x\Pi d_x\,d\mu(x)
=-8\nu\,\mathrm{Tr}\,K F_{\rm orb}.
\end{aligned}
\tag{A6}
$$

中间两项以外的乘积因 $K\Pi=\Pi K=0$ 消失。最后用 $d_x|yy\rangle=\langle x|y\rangle(|xy\rangle+|yx\rangle)$ 以及 K 两端均对称。双对易产生的非标量部分可先投到 (A2) 所在的去部分迹空间，和 K 收缩的结果不变。

### 2.2 配对项为何不会抵消密度项

考虑两个轨道三线性型

$$
\mathcal T_W(A,B,C')=
\langle\Omega|\mathcal O(A)\,\mathcal W_{\rm mid}(B)\,\mathcal O(C')|\Omega\rangle,
\quad \mathcal W_{\rm mid}=\mathcal D\ \text{或}\ \mathcal O .
$$

三个核都取对称对空间中的无部分迹矩阵，允许非厄米。$\Omega$ 对轨道 $\mathrm U(N)$ 只取 $\det^2$ 相位，故三线性型为轨道不变量。每个核两入两出。单位群不变量用六个上指标与六个下指标的置换收缩张成。也可将六个互异基矢上的等变映射先用对角相位限制为置换，再用一般可逆换基与多线性延拓到全部张量，这里 $N\ge6$。任何自连线为零。三个顶点的入度和出度均为二，剩三类，即有向双线环的两个方向 $\mathrm{Tr}(ABC'),\mathrm{Tr}(AC'B)$，以及每两点各有一来一往的收缩。

取 $A=K,B=C,C'=C$，两个环均因 $C^2\in\operatorname{span}\{I,\Pi\}$ 消失。物理中间核原本为 $\Pi$，替换为 C 时减掉的 I 项也为零。具体地，固定中间核为 I，余下两顶点无部分迹，只有 $\mathrm{Tr}(KC)$ 型收缩。这就允许用一个独立的三角收缩样本确定两种中间作用的比值。

取六个不同轨道，$|ij\rangle$ 表示归一对称对。选

$$
A=|12\rangle\langle34|,\quad
B=|35\rangle\langle16|,\quad
C'=|46\rangle\langle25|.
\tag{A7}
$$

环收缩消失，三角收缩非零。如下逐步复核内部味系数及符号。

按味双重态 $A_f=(1,3),B_f=(2,4)$ 排列，每对另有二值指标。投影前右矢每轨道均填 $A_f$。中间作用为内部标量，所以两端群投影可合为一次 Haar 平均。左矢是每轨道填旋转后的二平面。固定右矢的 $\mathrm{SU}(2)_A\times\mathrm{SU}(2)_B$ 旋转可将其基写成 $\sqrt t\,A_f+\sqrt{1-t}\,B_f$ 的两个对应列。这由辛旋转第一列及其辛伴侣给出，群不变测度下第一列在复四维单位球面均匀，前二分量模平方和 t 的密度为 $6t(1-t)$。于是每轨道重叠为 t。设 $u=\sqrt{(1-t)/t}$。除以重叠后的单轨道收缩为

$$
P_{ab}=\langle c_b^\dagger c_a\rangle_{\rm tr}
=\begin{pmatrix}1&u\\0&0\end{pmatrix}\otimes I_2,\qquad
\langle c_a c_b^\dagger\rangle_{\rm tr}=(I_4-P)_{ab}.
$$

(A7) 的六个轨道各出现一次创建与一次湮灭。按算符从左到右的顺序，轨道 1、2、5 贡献 P，轨道 3、4、6 贡献 $I_4-P$。分轨道排列的费米符号对两个中间作用相同。对异轨道归一对，配对核的味系数为 $\mathcal J_{ab}\mathcal J_{cd}/2$，密度核为 $\delta_{ac}\delta_{bd}-\delta_{ad}\delta_{bc}$，创建顺序与入对的标记顺序一致，实际湮灭顺序反向。

两端辛张量的共同收缩用 $P\mathcal JP^t=(1+u^2)|A_f\rangle\langle A_f|\otimes\epsilon$ 与 $(I-P)^t\mathcal J(I-P)=(1+u^2)|B_f\rangle\langle B_f|\otimes\epsilon$，$\epsilon_{12}=-\epsilon_{21}=1$。剔除共同因子后，中间味张量 W 剩下

$$
\sum_{i,b=1}^2\sum_{\alpha,\beta=A_f,B_f}
 (1,u)_\alpha(-u,1)_\beta
 W_{B_f i,\alpha b\,;\,A_f b,\beta i}.
$$

密度张量直项为零，交换项强制 $\alpha=A_f,\beta=B_f$，得 $-4$。配对张量强制 $\alpha=B_f,\beta=A_f$，得 $(-u^2)\sum_{i,b}\epsilon_{ib}\epsilon_{bi}/2=+u^2$。共同权为 $t^N(1+u^2)^2=t^{N-2}$。因此两个三角系数之比为

$$
\frac{\mathrm{coef}_{p}}{\mathrm{coef}_{d}}=
-\frac{\int_0^1 6t(1-t)t^{N-2}(1-t)t^{-1}dt}
{4\int_0^1 6t(1-t)t^{N-2}dt}
=-\frac1{2(N-1)}.
\tag{A8}
$$

特别地，轨道 6 上还保留原有的 $A_f$ 粒子，不能把中间配对湮灭误判为零。式 (A6)、(A8) 及物理负号合成 (A5)。样本法对 $N<6$ 不作断言。

## 3. 可手工核查的标量偏序与严格降能

### 3.1 每个对角动量上的权

固定 x 在北极，令 $z=\cos^2(\theta/2)$，相对方向均匀时 z 均匀于 $[0,1]$。$|\langle x|y\rangle|^2=z^s$。第二个轨道的磁分量 $m=j-k$ 的概率为 $\binom{s}{k}z^{s-k}(1-z)^k$。写 $r=s-l$。用最高磁分量的角动量耦合系数，得到

$$
\begin{aligned}
p_l(k)&=\frac{N}{2l+1}|\langle j,j;j,j-k|l,s-k\rangle|^2\\
 &=\frac{N s!\,k!\,(l+s-k)!}{(s+l+1)!(s-l)!(s-k)!(l-s+k)!},
\quad s-l\le k\le s,\\
b_k&=N\binom{s}{k}\int_0^1 z^{2s-k}(1-z)^k dz
=\frac{(2s-k)!(s+1)!}{(2s+1)!(s-k)!},\\
f_l&=\frac{Q^2}{N^2}\sum_{k=s-l}^{s}p_l(k)b_k .
\end{aligned}
\tag{A9}
$$

第一式的阶乘式来自第一自旋取最高权，耦合系数阶乘和只剩一项。$\sum_k p_l(k)=1$ 也可由 $\Pi_l$ 的单腿迹验证。$b_{k+1}/b_k=(s-k)/(2s-k)<1$。在共同支撑上 $p_{l+1}/p_l$ 正比于 $(l+s+1-k)/(l-s+1+k)$，随 k 严降，且新分布多出更小的 k。两归一分布的差从正到负至多变号一次，故 $f_{l+1}>f_l$。

### 3.2 第一个带状方向和全部独立源

设 $x_l=[l(l+1)-2j(j+1)]/2$ 是 $X_o=\mathbf j_1\cdot\mathbf j_2$ 的本征值。对 $\mathcal L$ 中的值按 $w_l=2l+1$ 取加权平均，用横线记之。令

$$
K_1=\sum_{l\in\mathcal L}(x_l-\bar x)\Pi_l
=X_o-\bar x I-(x_s-\bar x)\Pi .
\tag{A10}
$$

这是把 (S14) 的标量作用于 $\Omega$ 后减去旧双根的结果。$x_l$ 与 $f_l$ 同向严格递增，因而

$$
\mathrm{Tr}(K_1F_{\rm orb})=
\frac{\sum_{l<l'\in\mathcal L}w_l w_{l'}(x_{l'}-x_l)(f_{l'}-f_l)}
{\sum_{l\in\mathcal L} w_l}>0 .
\tag{A11}
$$

更简单的一组线性无关方向为 $\Pi_{l'}/w_{l'}-\Pi_l/w_l$，按 $\mathcal L$ 相邻取对，每项耦合均与 $f_{l'}-f_l$ 成正比。若需正交方向，将 $l_1<\cdots<l_m$ 升序排列，对 $a=2,\ldots,m$ 取

$$
K^{(a)}=\frac{\Pi_{l_a}}{w_{l_a}}-
\frac{\sum_{b<a}\Pi_{l_b}}{\sum_{b<a}w_{l_b}}.
\tag{A12}
$$

这些方向两两正交，因较晚向量在较早向量支撑上为常数，每一个均与物理残差有非零重叠。共有 $m-1=\lfloor(N-1)/2\rfloor-1$ 个，$N=20$ 为八个。这里只说每一个**单独**加入初始空间都有效。$\Omega$ 的 H 像已在旧空间，故旧双根整体向外的残差秩仅一。不能把八个耦合当作八个独立梯度，也不能推成能连续降能八次。

取 $Y=\chi_K/\|\chi_K\|$ 为上述任一个耦合非零的方向，$U=\chi_C/\|\chi_C\|$。在 $\Omega,U,Y$ 基下，

$$
H_3=
\begin{pmatrix}
a&-g\sqrt{\nu}\|C\|_F&0\\
-g\sqrt{\nu}\|C\|_F&b&v^*\\
0&v&c
\end{pmatrix},
\quad
v=-8\left(1+\frac{g}{2s}\right)
\frac{\mathrm{Tr}(KF_{\rm orb})}{\|K\|_F\|C\|_F}.
\tag{A13}
$$

两条非对角元均不为零。三阶特征多项式在任一旧根 $\lambda$ 处等于 $-|v|^2(\lambda-a)$，采用 $\det(\lambda I-H)$ 约定。旧根均不等于 a，故无共同根。由主子矩阵交错，$\lambda'_1<\lambda_1<\lambda'_2<\lambda_2<\lambda'_3$。这比只证明双根能量和下降更强。与旧双根的两个非简并 Ritz 向量分别都有非零耦合。两根能隙的误差、全态残差和有限尺寸物理身份仍需另外检验。

## 4. 强方向与便宜方向的区别

令 $\mathcal Y$ 为所有满足 (A3) 的 $\chi_K$ 的线性空间。投到 $\mathcal Y$ 的物理残差由 (A2)、(A5) 唯一给出。使 $|v|$ 最大的选择及次高对自旋选择为

$$
K_*=\sum_{\mathcal L}(f_l-\bar f)\Pi_l,\qquad
K_{\rm near}=\Pi_{s-2}-\frac{2s-3}{D-Q}(I-\Pi).
\tag{A14}
$$

前者取 Cauchy 不等式等号，后者在旧支撑外仅需额外的 $\mathcal O(\Pi_{s-2})\Omega$。每个 K 的捕获比例定义为

$$
\rho(K)=\frac{|\mathrm{Tr}(K K_*)|^2}{\|K\|_F^2\|K_*\|_F^2},
\qquad
\rho(K_{\rm near})=
\frac{w_{s-2}(f_{s-2}-\bar f)^2}
{(1-w_{s-2}/(D-Q))\sum_{\mathcal L}w_l(f_l-\bar f)^2}.
\tag{A15}
$$

这是相对于 $\|P_\mathcal Y H U\|^2$ 的量。有限 N 应直接用 (A9)、(A15)，不能把下面的渐近常数作有限 N 结论。

**渐近核验。** 固定 $r=s-l$ 与 $k\ge r$，由阶乘比

$$
p_{s-r}(k)\to\binom{k}{r}2^{-k-1},\qquad
b_k\to 2^{-k-1},\qquad
f_{s-r}\to 4\sum_{k=r}^\infty\binom{k}{r}4^{-k-1}=\frac4{3^{r+1}}.
$$

因 $b_k\le2^{-k}$，有 $f_{s-r}\le4\cdot 2^{-r}$，可在 r 为正偶数的层上支配收敛。$\bar f=O(1/s)$，$\|C\|_F^2/s\to2$。于是

$$
\frac{\|K_*\|_F^2}{s}\ \longrightarrow\
2\sum_{r=2,4,\ldots}\frac{16}{3^{2r+2}}=\frac2{45},\qquad
\rho(K_{\rm near})\ \longrightarrow\ 1-3^{-4}=\frac{80}{81}.
\tag{A16}
$$

对带状 $K_1$，$\bar x=-(3s+2)/4$ 由对称空间取迹得到。对每个固定正偶数 r，有 $(x_{s-r}-\bar x)/s^2\to1/4$。同一支配界给出 $\mathrm{Tr}(K_1F_{\rm orb})/s^3\to1/12$。另用步长 $2/s$ 的黎曼和得 $\|K_1\|_F^2/s^6\to\int_0^1 t[(2t^2-1)/4]^2dt=1/96$。固定 g 时，

$$
|v(K_*)|\to\frac8{\sqrt{45}},\qquad
|v(K_{\rm near})|\to\frac{32}{27},\qquad
\sqrt{s}\,|v(K_1)|\to\frac8{\sqrt3}.
\tag{A17}
$$

归一化后带状方向的耦合随 N 变弱。实际降能还取决于 (A13) 的对角项和原有混合角。即使 $\rho$ 较大，也没有据此证明全残差小。

## 5. 新增支撑的解析上界

### 5.1 带状方向的所有切口

取前 k 个完整轨道，令 $h=\min(k,N-k)$。按 Spin(5) 不可约多重态**拷贝数**计费，不按展开后的物理维数。已携带整个 $\mathcal X$ 时，由 (A10) 只需研究 $\mathcal O(X_o)\Omega$ 的新增支撑。恒等核作用沿 $\Omega$。在未投影乘积 $\Phi$ 上先作用 $\mathcal O(X_o)$，再作内部投影，仅用于分析这个严格协变态的秩。除原态外，恰有两个 $A_f$ 空穴与两个 $B_f$ 粒子，两对各自是相应子群单态。

下表中 $u,v$ 分别为左半的 $B_f$ 粒子数、$A_f$ 空穴数，子群双自旋为 $((v\bmod2)/2,(u\bmod2)/2)$。一个“项”指固定子群耦合下轨道系数的一个左右可分离项。由前文式 (13) 的无重数分支，每项在每个允许的 G 表示内给左右各至多一份独立拷贝。以 G 正交权 $(\lambda_1,\lambda_2)$ 标记，$\lambda_1\le h$，因为单个完整轨道的 $\lambda_1\le1$，且左右对偶。

| 左右缺陷分布 | 新项数上界 | 每项可有的 G 份数上界 |
|---|---:|---:|
| 全在一侧 | 各侧新增至多一个全在本侧的源，另一侧的无缺陷分量已包含于旧真空的同标签支撑 | $h+1$，来自 $(l,0)$ |
| 两侧各一粒一穴 | 段内两腿 $q=0,\pm1$ 三项，另有跨界反向互跳一项 | $2h$，来自 $(l,0),(l,1)$ 且 $1\le l\le h$ |
| 一侧一个缺陷，另一侧三个 | 粒子或空穴乘左右位置，共四项 | $h$，来自 $(l+1/2,1/2)$ |
| 两粒和两穴分居两侧 | 总磁量子数不允许 | 0 |

第一行用到 $\Omega$ 在 $0\le l\le h$ 的 $(l,0)$ 均有非零权重。第二行用到 $X_o=j_z\otimes j_z+(j_+\otimes j_-+j_-\otimes j_+)/2$。若两腿都跨界，轨道只可能是边界两站。第三行的单缺陷在跨界端点，另一侧其余轨道系数可合为一个向量。由此任一侧相对于旧双根的新增量满足

$$
\Delta\chi_{\rm band}\le(h+1)+4(2h)+4h=13h+1.
\tag{A18}
$$

### 5.2 已有物理响应的支撑可消去两项

更一般地，对任意标量核，考察两侧各一粒一穴、左磁量子数相对 $\Phi$ 改变 $d\ne0$ 的中性块。无其他缺陷类型贡献同一块。用从 0 起的轨道号，左边 B 粒子在 i，A 空穴在 $i-d$，右边 B 粒子在 j，A 空穴在 $j+d$。各自允许的位置是连续区间。旧响应中 $\Pi$ 的最大自旋耦合系数除去正行列因子后是

$$
C_{ij}=\binom{2s}{i+j}^{-1}
=(2s+1)\int_0^\infty\frac{t^{i+j}}{(1+t)^{2s+2}}dt .
\tag{A19}
$$

取较短区间长度个连续行列，平移起点后得到正测度下单项式的严格正定矩阵，所以矩形矩阵满较小侧的秩。对于任一 G 标签，固定一侧所有轨道位置由轨道置换相连。$d\ne0$ 时不同位置的占据剖面不同，内部群平均不混合这些剖面，故同侧相应向量或全零，或两两正交非零。若一侧全零，该类新核也无贡献。否则 $\Pi$ 已覆盖较短一侧所有这些方向。单态分支系数对固定子群与 G 标签非零，可由对偶分支等距映射与其共轭收缩得到。

因此 $K_1$ 的 $d=\pm1$ 段内项在较短一侧不增秩。对偶数中央切口两侧同时有

$$
\boxed{\Delta\chi_{\rm band}\le (h+1)+2(2h)+4h=9h+1 .}
\tag{A20}
$$

$N=20$ 时每侧至多新增 91 份。该数是相对**无损双根支撑**的附加上界。外侧基、两站临时腿、物理环境与坐标对数须分别计费。若原预算已满，可优先替换不在目标联合支撑中的预留列。此界没有断言固定两腿预算一定足够，也不说明这 91 份都必要。

### 5.3 任意一个标量源的较短一侧

上面的 $d\ne0$ 证明不要求新 K 带状。一般 K 的 $d=0$ 中性一粒一穴矩阵秩至多 h，每项至多 $2h$ 份。四种单缺陷分配若有一个缺陷在长度 b 的一侧，该位置至多 b 种，每种把另一侧三缺陷合成一个源。左右两种长度合计至多 $2N$ 项。连同纯单侧，任意**一个** K 在较短一侧的额外份数保守满足

$$
\Delta\chi(K)\le h+1+2h^2+2Nh .
\tag{A21}
$$

此界对 $K_*$ 和 $K_{\rm near}$ 都成立。更长一侧不受 (A19) 的满行秩保护，可用全部 d 的秩和 $\sum_d(h-|d|)_+=h^2$ 代替 $d=0$ 的 h，得到 $h+1+2h^3+2Nh$。具体新增份数应使用下一篇的投影后展秩。按单独一个方向的上界不能直接推出较多方向合并时的精确费用。

## 6. 可否证的先后次序

1. 先确认 $F$ 的约定、$H_d,H_p$ 的归一化、两根是否完整张成 $\mathcal X$。若固定核恰是该双根，则 (A10) 必有支撑在允许范围外，否则与核维数矛盾。
2. 比较带状源、次高对自旋源和最强单次配对源。检查和旧双根的正交性、(A13) 的带符号矩阵元以及分切口的真实增秩。对现有母基，先查候选是否能由两站内自由度无损表示。不能时按缺失的左右支撑补基。
3. 在三列完整携带时，旧两根与新三根必须严格交错。若后续有损截断未保留这个三维空间，交错定理不再直接适用。三列只是可纳入严格 DMRG 的第一批方向。固定这三列反复旋转不能替代后续扩张。
4. 理论适用到真空与 S 的严格共同扇区。即使两根都降能，也未证明它们已对应所需物理根。额外离散标签、全态误差和 T 的降能方向分别处理。未运行数值计算，未触及生产代码、作业、盲测、日志或参考答案。
