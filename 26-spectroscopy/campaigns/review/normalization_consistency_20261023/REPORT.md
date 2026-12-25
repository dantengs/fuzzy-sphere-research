# 归一化自洽性检查：重点 phi phi T_mu_nu

2026-10-23，北京时间。对象是当前 blindpd v0.3.4（N5–N11），以及 Tcc 原始定义、历史 canonical-I 转换、揭盲和 bootstrap 桥。

**结论：主分析使用的归一化自洽，旧 stress 提取式与 canonical-I 相差2倍，而且这个2已经包含在当前主结果中。需要修正或明确区分的是“论文对照”口径：当前 stress 对照列比论文附录公式额外小 sqrt(2)。这不要求重算谱、KK或原始矩阵元。**

本次只生成本目录的检查脚本、JSON与换算表，没有改变生产代码、冻结结果或现有图。

## 1. 因子2从哪里来

令

\[
r_N=\frac{|\langle\mathcal T_{20}|n^{\Gamma^2}_{20}|\phi\rangle|}
{|\langle\phi|n^{\Gamma^2}_{00}|0\rangle|}.
\]

这里源态L0，目标态L2，SO(3)的 `C(0,0;2,0|2,0)=1`，所以正向约化矩阵元不额外带sqrt(5)。不能把反向L2→L0的约化矩阵元直接混入该公式。

采用单位STF两点张量 `I_STF`，单位极化 `Q=diag(-1,-1,2)/sqrt(6)`，并让三点系数 lambda_I 乘不含额外1/2的标准 `V_mu V_nu - trace` 结构。其角依赖为

\[
\lambda_I\frac{3\cos^2\theta-1}{\sqrt6}.
\]

使用单位球谐 `Y20=sqrt(5/(16pi))(3cos²theta-1)`、`Y00=1/sqrt(4pi)`，独立Gauss–Legendre积分得到

\[
r_N=\sqrt{\frac2{15}}|\lambda_I|,
\qquad |\lambda_I|=\sqrt{\frac{15}2}\,r_N.
\]

而原文[附录C的最后一组提取公式](https://arxiv.org/html/2306.16435v3)使用

\[
f_H=\sqrt{\frac{15}8}\,r_N,\qquad \lambda_I=2f_H.
\]

其两点函数采用 `H²`，其中 `H=(x²/2)(z1·I·z2)`，相对于标准STF两点结构有1/4；保持三点V定义不变，`T_I=2 T_H` 即给出上述转换。Thomas stripping derivative的分量因子在归一化态中消去，不能再额外乘一次。

这与项目已有 [canonical-I定义](../../../analysis/stress_canonical_I_20261013/README.md) 一致。本次角积分独立复核的转换乘数为 `1.9999999999999916`。

## 2. 不要混合内部群和时空归一化

时空stress属于内部SO(5) singlet。unitary CG采用 `delta_ij/sqrt(5)`，而固定风味分量的系数乘 `delta_ij`，故

\[
\lambda_{\rm iso}(5\otimes5\to1,\ell=2)=\sqrt5\lambda_I.
\]

完整换算如下：

| 列/定义 | 从原始比值 r 得到 | 从当前 lambda_iso 得到 |
|---|---|---|
| 旧式/论文附录 f_H | sqrt(15/8) r | lambda_iso/(2sqrt(5)) |
| 固定分量 canonical-I lambda_I | sqrt(15/2) r | lambda_iso/sqrt(5) |
| 当前 unitary SO(5) lambda_iso | sqrt(75/2) r | 原值 |
| 当前印刷表数值对照列 | sqrt(15)/4 r | lambda_iso/(2sqrt(10)) |
| 指定对角首项归一block的 beta | sqrt(5) r | sqrt(2/15) lambda_iso |

最后一行额外使用 `h_2=sqrt(2/3)`：`beta=h_2 lambda_I`。这是项目bootstrap桥所声明的对角首项为1的block约定，不能当成普适转换。此主机当前没有对应bootstrap block实现供本次直接重验，因此保留该条件；不能仅凭内部群CG确定时空block归一化。

内部 **T14** 是另一算符：SO(5)14维、空间spin0，不是stress。台账中的 `Z_T=|<T14|Q_G|0>|` 是内部张量插入的Z，不能当成stress的Z再除一次。

独立几何核对：`G=diag(-1,-1,-1,-1,4)/sqrt(20)` 给出

- `C(5×5→1)=1/sqrt(5)`；
- `C(5×5→14)`的zonal分量 `2/sqrt(5)`；
- `C(14×5→5)`的同分量 `2/sqrt(14)`；
- 唯一tensor不变量的 `C(14×14→14)=1/sqrt(3)`。

这些值与当前CG表相容。14的四次方根来自内部T14的bootstrap不变量归一化，不能直接用于绝对的phi-phi-stress系数；只在例如stress/T14比值中通过分母出现。

## 3. 当前主结果已经使用正确的canonical-I因子

检查的当前输入/结果：

- `analysis/blind_pd_pipeline/results/blind_v0.3.4_20261023/`；
- `inputs/physics_Nle11_20261023/N5...N11/ope3.toml`；
- 各N的KK导出标定、归一化台账及OPE行表。

主结果对stress使用 `spin_factor=sqrt(15/2)`、`CG_iso=1/sqrt(5)`，分母为同N的 `Z_phi`。逐N `lambda_iso/sqrt(5)` 与 `ope3.toml` 的 `named:phi_phi_stress_canonical` 相符至1e-10以内，没有缺因子2，也没有重复乘2。

| N | 旧f_H | 固定分量lambda_I | 当前lambda_iso |
|---|---:|---:|---:|
| 5 | 0.080367 | 0.160734 | 0.359413 |
| 6 | 0.094535 | 0.189070 | 0.422774 |
| 7 | 0.105323 | 0.210646 | 0.471020 |
| 8 | 0.113897 | 0.227794 | 0.509362 |
| 9 | 0.120943 | 0.241885 | 0.540872 |
| 10 | 0.126893 | 0.253786 | 0.567482 |
| 11 | 0.132019 | 0.264037 | 0.590405 |

完整精度见 stress_factor_chain_N5_N11.csv（原路径 `stress_factor_chain_N5_N11.csv`）。

归一化并不限于抽查stress：重放了整数5002行、Stage B 3613行受支持系数，包含phi、S、T三种插入。使用相同N的beta、带号Z_S_raw、vacuum subtraction、tensor的rank符号、c_l与CG重建数值：

- 共8615行；
- 矩阵元组合最大绝对误差约1.14e-13；
- 最终系数误差用 `max(1,|lambda|)` 缩放后不超过4.97e-13；
- 台账与physics/KK标定最大缩放差1.77e-16；
- N5–N11全部 `Z_S_raw=-1`；
- 本次读取的5个冻结结果文件均通过其MANIFEST输出SHA校验。

这验证的是采用定义后的数值自洽，不等于证明有限N算符已经是精确CFT算符，亦不认证CG不支持的通道。

## 4. 仍需区分的sqrt(2)：当前“论文约定”列不是附录C系数

位置：unblind.py:84（原路径 `unblind.py:84`）、normalization.py:68（原路径 `normalization.py:68`）。

代码为stress采用 `lambda_iso/(sqrt(5)*2*sqrt(2))`。附录C公式对应的是 `lambda_iso/(2sqrt(5))`，因此前者又小sqrt(2)。它是历史上与印刷Table III数值比较的特殊列，不能不加说明地叫作统一的“论文附录约定”。

当前v0.3.4的主拟合（N6–N11，**只是形式拟合截距，不是已认证连续极限**）为：

| 定义 | 截距 |
|---|---:|
| unitary SO(5) lambda_iso | 0.7880520413 |
| 固定分量 canonical-I lambda_I | 0.3524275868 |
| 严格按附录C的 f_H | 0.1762137934 |
| 当前 ours_paper_convention | 0.1246019683 |
| 条件bootstrap对角block beta | 0.2877559197 |

**需要调整的是输出定义/标签及相应对照图，不是原始矩阵元。**

最新图9c绘制脚本 make_spectrum_ope.py:77（原路径 `make_spectrum_ope.py:77`） 读的是冻结的 `paper_f_phiphi_stress` 因子，表格脚注也写明了额外sqrt(2)。因此这项口径差异同样进入当前图9c的stress数据。若图意为直接复现附录C定义，该通道需乘sqrt(2)并重导出；若保留与印刷表格对照的口径，应明确命名和说明，不能用于标准Ward或bootstrap比较。

## 5. 原文印刷信息本身不完全自洽

原文[正文式(32)、Table III及其后Ward关系](https://arxiv.org/html/2306.16435v3)给出stress表值0.121、Delta_phi约0.584，并写 `C_T=(3Delta_phi/(4f))²≈6.561`。

直接代入得到 **13.1032**。把0.121乘sqrt(2)后得到6.5516。这说明印刷表值、Ward公式、报告的C_T之间存在约sqrt(2)量级的归一化/印刷不一致；单凭这些式子不能判断作者究竟哪一项有误。

因此不能因为除sqrt(2)后与印刷0.121接近，就把它当作独立确认归一化正确的证据。我前一轮用0.1246与0.121接近来描述核心通道对照，应补上这项限制。

在已明确的canonical-I定义下，Ward关系应写为 `lambda_I=3Delta_phi/(2sqrt(C_T))`，等价于 `f_H=3Delta_phi/(4sqrt(C_T))`。有限N下不同外算符给出不同有效C_T属于额外的物理诊断，不应通过任意再乘常数来强行统一。

## 6. 建议采用的字段

建议保留原始r和当前lambda_iso，另外明确输出：

- `lambda_fixed_component_canonical_I = lambda_iso/sqrt(5)`；
- `f_appendix_C = lambda_iso/(2sqrt(5))`；
- 若保留历史对照，另命名 `f_tableIII_matching_only = lambda_iso/(2sqrt(10))`；
- bootstrap字段注明实际block归一化，不能直接复用上述Table III匹配列。

本次未改写任何冻结字段，也没有补算/提交集群任务。只修正归一化换算和标签不需要重算矩阵元；已有主lambda_iso列不应再整体乘2。

复查入口：[check_normalization.py](check_normalization.py)、normalization_audit.json（原路径 `normalization_audit.json`）。
