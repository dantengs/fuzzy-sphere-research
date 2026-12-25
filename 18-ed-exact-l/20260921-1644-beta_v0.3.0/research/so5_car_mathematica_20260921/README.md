# Mathematica 配对闭合递推：直接联合子空间的局部可行性测试

2026-09-21；源分支 beta_v0.3.0，基准 HEAD 4d65af9。读取了交割清单及指定对话的本地正文。本轮没有集群操作，没有改变生产入口、耦合或物理门槛。

## 结论与开发选择

**配对小矩阵路线值得继续，不需要先手写通用 SO(5) CG/CFP 库。** 已用本地 Mathematica 14.3 和 SNEG 2.1 验证配对、单体及四费米矩阵元的闭合核，并在 N8 壳层四粒子、SO(5) singlet、L=2 中直接构造完整的七维正交基。

这里的“直接”指构造端只用耦合通道及其 10×10 Gram，不先生成固定 M 的多体 singlet 大空间，也不调用 L+ 大矩阵取核。独立费米坐标仅用于测试见证，不参与求秩或生成七个基向量。

**尚未生成 N8 半填充的完整目标子空间。** 四粒子七维结果不含半填充 C 投影，不能替代16粒子 L2、C+ 的991/987完整性诊断。下一步的主要工作是高阶独立父态递推、避免收缩重复和实现最终 C；不是再从头推导基本费米代数。

## 已运行的证据

| 检验 | 实际对象 | 结果与边界 |
|---|---|---|
| SNEG 符号闭合 | 4个单粒子模式，28个独立复符号系数；一般反对称 A、B 和一般 t | 两个对易关系余项精确为0；不是随机系数测试 |
| CAR独立见证 | 6模式完整64维Fock算符，固定种子复整数系数 | 全部36个CAR、配对及单体对易关系精确一致 |
| 多对重叠 | N8壳层，四/六粒子，含非对角重叠与重复pair | 六个重叠与独立稀疏Fock展开精确一致；另有Pauli零态 |
| 矩阵元递推 | 6模式四粒子，单体、双单体、配对散射及指定四费米次序 | 与完整Fock算符作用精确一致 |
| singlet收缩降维 | N8壳层，32×32反对称矩阵降为8×8轨道矩阵 | 四粒子和六粒子结果精确一致 |
| 直接固定L建基 | N8壳层，四粒子singlet、L=2，10个有序pair通道 | 精确秩7，与Schur字符计数7一致；M2和M0 Gram精确相同 |
| 独立正交父态 | 上述10通道系数空间 | 导出10×7系数 W，精确满足 W†GW=I7；一个耦合Gram对角元另与Fock见证一致 |
| 实际H系数与归一化 | 按standalone.jl的quartics翻译；N8全496维两粒子空间 | Hdensity、Hpair分别与配对分解精确相同，分别厄米 |

首次测试的若干不满足磁量子数守恒的CG调用出现提示，已改为显式选择规则并在新内核重跑。SNEG首次导出遇到其 `out` 符号与脚本冲突，已改名，重新运行并确认JSON存在、符号余项为0。根目录启动器在受限环境无输出；获准使用本地许可环境后实际运行成功，不能根据启动器退出码单独判断成功。

## 1. 统一约定及闭合核

采用

\[
P^\dagger(A)=\frac12\sum_{ij}A_{ij}c_i^\dagger c_j^\dagger,
\quad A^T=-A,
\quad E(t)=\sum_{ij}t_{ij}c_i^\dagger c_j.
\]

湮灭算符定义为厄米共轭，复系数不能只取转置。SNEG验证：

\[
[P(A),P^\dagger(B)] = g(A,B)-E(BA^\dagger),
\qquad g(A,B)=\tfrac12\operatorname{tr}(A^\dagger B),
\]
\[
[E(t),P^\dagger(B)]=P^\dagger(tB+Bt^T).
\]

这两条关系闭合在常数、单体和配对算符上。令
\(F(\mathcal A;\mathcal B)=\langle\mathcal A|\mathcal B\rangle\)，
\(\mathcal A=(A_1,\mathcal A')\)，则

\[
F(\mathcal A;\mathcal B)=
\sum_i g(A_1,B_i)F(\mathcal A';\mathcal B\setminus i)
-\sum_{i<j}F(\mathcal A';(R_{ij},\mathcal B\setminus\{i,j\})),
\]
\[
R_{ij}=B_iA_1^\dagger B_j+B_jA_1^\dagger B_i,
\qquad F(\varnothing;\varnothing)=1.
\]

推导是把最右侧的bra湮灭pair逐个穿过ket产生pair：常数项去掉一个pair，单体项继续交换后给出负的交换收缩。每次粒子对数减少1，R仍反对称。保留全部收缩即为精确恒等式，不含seniority或SD截断。

单体矩阵元仅需将每一个ket配对依次替换为 `t B_i+B_i t^T` 并求和。双单体连续应用此替换，包含两次落在同一个pair的项。`P†(U)P(V)` 的矩阵元使用上述湮灭递推，再把U加回每一个输出配对列表。

对任意四费米项，取 `Eij=e_i e_j^T-e_j e_i^T`，有
`c_i† c_j† c_k c_l = P†(Eij) P(Elk)`。该次序和符号已独立核对，所以一般四费米作用也可交给这个核，而不需要新的高阶CAR规则。

## 2. 本模型singlet实际只需8×8轨道矩阵

项目的有序双重求和对应
\(A_{\ell\mu}=2S_{\ell\mu}\otimes J\)，其中S是精确CG矩阵，J沿用J13=J24=1的约定。这个因子2不可丢：每个允许pair的真空范数平方为8。

N8允许ell=1,3,5,7，S均对称。所有这些磁分量共36个，正好张成8×8对称轨道矩阵空间。利用 `J†J=I4`，上述递推严格化为

\[
g(S,T)=8\operatorname{tr}(S^\dagger T),\qquad
R_{ij}^{\rm orbital}=4(T_iS^\dagger T_j+T_jS^\dagger T_i).
\]

新的R仍是对称轨道矩阵；**singlet重叠递推不需要额外的内部非singlet配对通道**。原生CG负责最终L耦合，矩阵乘法负责收缩，收缩产生的任意S可以直接存成矩阵，不必每次再分解回ell通道。

这并不允许把中间总L全部截成目标L2，也不意味着只保留某个ell的pair就能完备。

## 3. 与实际Hdensity、Hpair的连接

令 `Cmn = sqrt(binomial(7,m) binomial(7,n)/binomial(14,m+n))`，这是最大轨道pair ell=7的CG系数。按现有 `quartics` 的算符次序，定义
\(Q^\dagger_{\mu,fg}=\sum_{m+n-7=\mu}C_{mn}c^\dagger_{mf}c^\dagger_{ng}\)，则

\[
H_{\rm density}=2\sum_{\mu}\sum_{f<g}Q^\dagger_{\mu,fg}Q_{\mu,fg},
\qquad H_{\rm pair}=\frac14\sum_{\mu=-7}^7P^\dagger_{7\mu}P_{7\mu}.
\]

两式已与实际四费米系数在N8完整两粒子空间逐项精确比较。这是两个正规序二体算符的完整两粒子系数检验；由于二体系数决定其在任意粒子数的二次量子化作用，支持把该分解用于更高层，但还不等于高阶递推实现已经验收。

密度项无需为了单独的Qfg引入内部非singlet父态：也可用内部标量 `Eab=Σ_f c†_(a,f)c_(b,f)` 写成

\[
H_{\rm density}=\sum_{m,n,s\atop r=m+n-s}C_{mn}C_{rs}
\bigl(E_{mr}E_{ns}-\delta_{rn}E_{ms}\bigr).
\]

由CAR直接正规序即还原代码中的 `c†_(m,f)c†_(n,g)c_(s,g)c_(r,f)`；减项不可省略。Eab对应轨道矩阵 `e_a e_b^T`，作用S为 `tS+St^T`，仍留在8×8对称矩阵内。双单体递推核已独立验证；本轮没有对16粒子全部Hdensity矩阵元求值。

因此两项H都可以沿用singlet轨道小矩阵表示。若未来处理非singlet目标，应重新分析表示与张量通道，不能直接把此简化推广过去。

## 4. 直接建基已跨过哪一关

四粒子L2通道为 `(1,1),(1,3),(3,1),(3,3),(3,5),(5,3),(5,5),(5,7),(7,5),(7,7)`，定义耦合pair乘积后，直接以小矩阵重叠求G。精确谱为

`{160,160,160,160,64,64,64,0,0,0}`。

独立Schur字符 `(4)+(2,2)` 在N8轨道j=7/2限制到SU(2)后，L2重数为7。故这组候选完整覆盖该四粒子子空间。基系数W由十维系数空间中的精确Gram-Schmidt给出；输出每列是一个正交态在上述通道中的系数。

这提供了真正可供后续使用的正交父态，但**本轮没有把W接入六粒子正交父态生成**。六粒子测试核对的是配对单项式重叠，不应混称高阶CFP已完成。

## 5. 还需要多少CFP及性能风险

不必手写的部分：基本CAR整理、pair/单体闭合、任意阶重叠公式、单体与pair散射矩阵元公式、SU(2) CG数值和精确计算。

仍须实现并测量：按需生成所有必要L的独立父态；以已正交父态系数进入下一层；共享重复收缩；稳定的秩判定和完备计数；半填充C的约化作用；16粒子的Hd/Hp与完整谱；线程和真实峰值。

朴素递推每层含p个直接收缩和p(p−1)/2个交换收缩。未剪枝、未缓存时，八对粒子的递推树叶数为 `Π_(p=1..8) p(p+1)/2 = 57,153,600`，尚未计最终L的磁分量求和及全部Gram元素。这是树结构估算，不是实测耗时。**8×8矩阵很小，不代表可以朴素计算所有八对重叠。** 必须实测父态压缩和共享收缩，否则可能把Fock内存问题换成重复算术问题。

本地四粒子M2/M0两个Gram约8秒，H两粒子系数核对约5.5秒，SNEG符号测试约0.6秒；精确计时以JSON为准。`MaxMemoryUsed[]`仅为Wolfram内核统计，不是OS进程RSS，不与集群ru_maxrss混比。本轮没有完整N8性能结论。

建议后续顺序：先将这七个父态进入六粒子必要L层，用独立计数验证各秩，比较不共享/共享的收缩数和成本；再推进16粒子。991/987诊断可独立进行，但全谱验收必须先解决该差异。

## 6. 工具、文件与复跑

优先选择SNEG，因为本阶段缺的是CAR与递推核。GroupMath/LieART本轮未安装或运行，不能声称其已接入；当前singlet的不变量J已有明确约定，重数用独立Schur字符核对，不需要以额外包替代这些已知量。

- `verify_sneg.wls` → `sneg_results.json`：符号代数。
- `verify_car.wls` → `results.json`、`exact_results.wl`：独立CAR与N8壳层见证。
- `verify_reduced.wls` → `reduced_results.json`、Gram和10×7父态系数：闭合核与直接建基。
- `verify_h_factorization.wls` → `h_factorization_results.json`：现有两项H的精确系数核对。
- `*_float64.csv`可由Julia `DelimitedFiles.readdlm`读取；`.wl`与非float CSV保留精确根式，后者的Wolfram表达式不能直接当Julia语法求值。
- `run.ps1`：新内核逐项运行；需要已授权的本地Mathematica许可环境。
- `route_efficiency_review.md`：用户指定的一个智能体独立审查，区分两种投影顺序和复用对象；主智能体核对了关键调用链、维数和阶段耗时。
- `provenance.json`：源码和vendor内容hash。

SNEG来自官方源码本地副本，保留原GPL许可头，未全局安装；本次下载SHA256为 `a960f9253c8d7d2d33538a7cc2f61d5ac985465a38636469dcd76f86cc81e27c`。

方法来源：[配对矩阵表示论文](https://arxiv.org/abs/2011.05077)，[SNEG官方源码](https://github.com/rokzitko/sneg)。本文按项目的复共轭、J和归一化重推并测试，未照搬文献的SD或seniority近似。原生非交换功能参见[Wolfram文档](https://reference.wolfram.com/language/tutorial/NonCommutativeAlgebras.html)，本次符号CAR实际由SNEG承担。
