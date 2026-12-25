# 从模糊球算符到有限维投影

## 约定与物理对象

轨道数为 \(N\ge2\)，单粒子角动量 \(s=(N-1)/2\)，轨道 \(i=0,\ldots,N-1\) 的磁量子数为 \(m_i=i-s\)。每轨道有 0、1、2、3 四味，粒子数 \(2N\)。以 \(V_0=1\) 为能量单位，记 \(U=2N-1\)。定义接触对

\[
 A^\dagger_{ab,t}=\sum_{i+j=t}\sqrt{\frac{B_i B_j}{D_t}}\,
       c^\dagger_{ia} c^\dagger_{jb},
 \quad B_i={N-1\choose i},\quad D_t={2N-2\choose t},\quad a<b.
\]

取 \(P_t=A_{03,t}+A_{12,t}\)，\(\mathcal V=\sum_tP_t^\dagger P_t\)，
\(H=2\sum_{a<b,t} A^\dagger_{ab,t}A_{ab,t}-g\mathcal V\)，本版本固定 \(g=1\)，
\(C=H/U-I\)。这里 \(P_t\) 未除以 \(\sqrt2\)。

每个轨道填满 03 两味的极点行列式 F 在空间转动下只取因子 \(\det(R)^2=1\)。
对 F 作内部 Spin(5) 的均匀平均得到 A，保留空间角动量 \(\ell=0\)。对 A 作用轨道秩为 \(\ell\) 的不可约球张量得到相应角动量态，标量 H 的作用保持该量子数。仅要求磁量子数 \(M=0\) 不能排除更高的总角动量。

| 方向 | 空间 \(\ell\) | 内部 SO(5) 表示 | 种子 |
| --- | --- | --- | --- |
| 真空、S | 0 | 单态 | A、CA |
| φ | 0 | 矢量 5 | 对各轨道 \(n_0+n_3-n_1-n_2\) 求和后作用于 A |
| J | 1 | 伴随 10 | 对各轨道 \(m_i(n_0+n_1-n_2-n_3)\) 求和后作用于 A |
| T | 2 | 单态 | 接触能量密度四极矩，见下文 |

设 \(q_t=3(t-N+1)^2-N(N-1)\)。
原始 T 种子使用 \(\sum_t q_t\{P_t^\dagger,P_t\}/[2N(N-1)]\)。
由于 \([P_t,P_t^\dagger]=2-\sum_i(B_i B_{t-i}/D_t)n_i\) 且每轨道有两个粒子，交换子在 F 及其内部旋转上为零。故计算两个外端点时可用
\(T'=\sum_t q_t P_t^\dagger P_t/[N(N-1)]\)。这一替换不能外推至一般壳外态。这里的 T 也不同于内部表示的对称无迹张量。

## 通用算法

记 \(y=\cos^2(\theta/2)\)、\(x=2y-1\)、\(z=\sqrt{(1-y)/y}\)。
相对取向的归一测度为 \(6y(1-y)\,dy\)，两极点的重叠是 \(y^N\)。
在顺序 0123 下，单轨道过渡密度 \(\rho_{fa}=\langle F|c_f^\dagger c_a|RF\rangle/y^N\) 的非零元为 \(\rho_{00}=\rho_{33}=1,\rho_{02}=-z,\rho_{31}=z\)。

采用[非正交行列式的 Wick 收缩](https://arxiv.org/pdf/2101.10944#page=6)。每个正规序二体顶点写为 \(c_a^\dagger c_b^\dagger c_d c_c\)，湮灭腿编号按 \((c,d)\)。生成腿与湮灭腿按排列配对，乘排列的符号。生成腿所在顶点在前或同一顶点时收缩为 \(\rho\)，在后时为 \(\rho-I\)，后者来自费米反对易关系。对每条边，轨道指标相同。两个二体顶点之间每条边贡献 \(B_i\)，每个接触顶点贡献 \(1/D_t\) 并要求流入和流出的轨道和相同。单体 J 只在边上插入 \(m_i\)。完全由 J 构成的闭环直接取磁量子数幂的迹。

对轨道图先把并行边按指标和卷积，消去自环，再用流入、流出守恒消元。为减少通用算法的求和次数，在**一个**接触顶点上按对的磁量子数 \(M=t-N+1\) 作迹。打开该顶点后，其余张量构成自旋 \(N-1\) 空间的算符。每个 J 插入至多带一个秩，每个 T 至多带两个秩。不可约秩 k 的对角元是 M 的至多 k 次多项式，这可由对最高分量 \(L_+^k\) 连续作 k 次 \(L_-\) 对易得到。若打开的是 T，也计入其自身的二次权重。于是总次数至多 \(d=\#J+2\#T\)，可用有限差分恒等式
\[
 \sum_{t=0}^{U-1} f(t)=\sum_{k=0}^{\min(d,U-1)} {U\choose k+1}\Delta^k f(0)
\]
精确求迹。这里只对轨道指标应用固定次数的恒等式，不从任何尺寸的谱值拟合另一个尺寸。其余顶点仍遍历完整轨道范围。固定本版的算符串，轨道部分至多需 \(O(N^2)\) 次整数运算，忽略位长增长。

同一轨道图的味收缩系数先带符号相加。对固定 N 再把所有图合并，检查奇次幂及 \(h>N\) 的 \(z^{2h}\) 系数精确消失。这样不会在重叠为零的端点直接除以零。剩余每项用

\[
 \int_0^1 6 y(1-y)y^N z^{2h}\,dy
 =6\,\mathrm B(N-h+2,h+2)
\]

积分，插入 x 时再乘 \((N-2h)/(N+4)\)。φ 的权重是 \(4(N+4)^2 x/5\)，其中 \(1/5\) 来自内部各向同性。对 J 取十个内部生成元的平均，六个极点稳定子方向为零。一个平行方向和三个横向方向留下权重 \((\sigma_i\sigma_j+3x)/10\)。两个翻转 \(0\to2,3\to1\) 的 \(\sigma\) 依次为 −1、+1。代码右端使用旋转后的翻转 \((c^\dagger_{\tilde i}-\sigma_i z c^\dagger_i)c_i\)，它只要求在旋转后的极点上成立。

得到原始 H 矩后用二项式变换为 \(K_{ij}=\langle C^i v|C^j v\rangle\)。其中 v 为对应种子。厄米性给出 \(K_{11}=K_{02}\)。逐行法和显式壳层法另行计算这两项。
两列的重叠矩阵和插入矩阵分别是

\[
 G=\begin{pmatrix}K_{00}&K_{01}\\K_{01}&K_{02}\end{pmatrix},
 \qquad D=\begin{pmatrix}K_{01}&K_{02}\\K_{02}&K_{12}\end{pmatrix}.
\]

在 C 基底上以 G 对角元归一化。设 \(\epsilon=10^{-9}\)，正对角元时保留两列的充要条件是
\((1+\epsilon)^2 K_{01}^2 < (1-\epsilon)^2 K_{00}K_{02}\)。
解 \(Dc=eGc\)，还原 \(E=U(1+e)\)。T 只取一列。没有求四阶矩或完整空间的残差。

## 标量专用算法

\(\mathcal V=-\partial H/\partial g\) 是微观调谐算符。由于 \(\sum_{a<b,t} A^\dagger_{ab,t}A_{ab,t} A=UA\)，
试探方向 \((C-\mu)A=-(\mathcal V-\langle \mathcal V\rangle_A)A/U\)，其中 \(\mu=\langle C\rangle_A\)，下标 A 表示先按范数归一。只加入同一接触算符不会扩大两列空间。

令 V 为接触对的**轨道**投影，\(V_{ij,kl}=\delta_{i+j,k+l}\sqrt{B_i B_j B_k B_l}/D_{i+j}\)。它满足 \(V^2=V\)、\(\operatorname{Tr}V=U\)、\(\operatorname{Tr}_2 V=UI/N\)。
从中去掉对称两体空间的迹分量，
\[
 d=N(N+1)/2,\quad a=U/d,\quad W=V-aI_{\rm sym},
 \quad Z=\operatorname{Tr}W^2=U(1-a).
\]
定义转对算符 \(X_K=\sum K_{ij,kl}c^\dagger_{i1}c^\dagger_{j2}c_{l3}c_{k0}\)。
有 \(CF=-X_VF/U\)。
把 \((0,-2),(3,1)\) 分作两个双重态，每个双重态中一对粒子和空穴的旋转核为单位核减去 \((1-y)\) 倍的取迹核。下式的 K、L 是作用在对称双轨道空间的核，分别对两个入指标、两个出指标对称。展开两个双重态给出
\[
 \langle F|R|X_KF\rangle=y^{N-1}(1-y)\operatorname{Tr}K,
\]
\[
 \langle X_K F|R|X_L F\rangle
 =y^{N-2}\left[\operatorname{Tr}(K^\dagger L)
 -2(1-y)\operatorname{Tr}\!\left((\operatorname{Tr}_2 K)^\dagger\operatorname{Tr}_2 L\right)
 +(1-y)^2\operatorname{Tr}(K)^*\operatorname{Tr}(L)\right].
\]
内部平均后，W 的迹和偏迹均为零，故 \(X_WF\) 投影后与 A 正交。
上式给出 \(X_VF-X_WF\) 投影后在 A 以外的范数为零。直接积分得到
\[
 m_0=\Vert A\Vert^2=\frac6{(N+2)(N+3)},\quad
 \mu=-\frac2{N+1},\quad
 \gamma=\operatorname{Var}_A(C)=
 \frac{(N-1)(N-2)(N+2)(N+3)}{N^2(N+1)^2(2N-1)}.
\]

当 \(Z=0\) 时，第二列线性相关。其余情形记归一化的正交方向上 C 的期望为 \(\nu\)。
最大角动量对投影可以写成 \(V=U\int |uu\rangle\langle uu|\,d\Omega\)，其中 u 为轨道自旋相干态，球面测度归一为一。这个等式来自旋转不变性及两边取迹。可固定 u 在轨道 0。对未投影的 \(X_W F\) 除以 \(\sqrt Z\) 后，指定相干轨道的两空穴概率 t 与指定粒子和空穴联合概率 w 分别为
\[
 t=\frac{(1-a)^2}{Z},\qquad
 w=\frac1Z\sum_{j=0}^{N-1}\left[\frac{B_j}{D_j}-\frac a2(1+\delta_{j0})\right]^2 .
\]
这来自 \(W_{00,ij}\) 和 \(W_{0i,0j}\) 的平方和。单粒子、单空穴概率均为 \(1/N\)。

令 \(h_i,p_i\) 为双重态 i 在该相干轨道的空穴、粒子数。展开局域密度部分并减去 C 的常量，期望为 \(6/N+2t-8w\)。偏迹为零使反向集体翻转湮灭 \(X_WF\)。因此转动该态时只有常量和两个双重态各一次正向翻转能通过 H 回到原粒子数。反向转对与两次正向翻转的双对易子给出
\(\langle(1-h_1-p_1)(1-h_2-p_2)\rangle=1-4/N+2t+2w\)。
相对角积分中 \(y^{N-2}z^2\) 与 \(y^{N-2}\) 的积分之比为 \(2/(N-1)\)。由此
\[
 \nu=\frac6N+2t-8w-\frac2{N-1}\left(1-\frac4N+2t+2w\right),\qquad
 K_{12}=m_0[\mu^3+\gamma(2\mu+\nu)].
\]
这条路径只须递推 \(\binom{2N-2-j}{N-1}\)，每步都是整数。另一条推导见[相干轨道的三次矩](validation/DERIVATION.md)。

## S 的物理边界

两列空间正交化后 \(C_{\rm proj}=\left(\begin{smallmatrix}\mu&\sqrt\gamma\\\sqrt\gamma&\nu\end{smallmatrix}\right)\)。上支态满足 \(|S_2\rangle\propto(C-e_- I)A\)，\(e_-\) 为下支根。这个态和去真空的正交种子有区别。能量间距为

\[
 S_2=E_+-E_-=U\sqrt{(\mu-\nu)^2+4\gamma}\ \geq\ 2\sqrt{\operatorname{Var}_A(H)} .
\]

由 \(0\le w\le1/N\)、\(0\le t\le1/N\) 得 \(\nu=O(N^{-1})\)，而 \(\gamma=1/(2N)+O(N^{-2})\)。
所以在固定的 \(V_0\) 单位下 \(S_2=2\sqrt{2N}\,[1+O(N^{-1})]\)。这是对所选两列试探空间的解析判断，无须拟合数据。它不推出真实最低单态间距按同一规律变化。两个变分上界之差没有通用上下界保证。不能把这里的 S2 当成标度维数，也不能据此判断系统是否临界。
