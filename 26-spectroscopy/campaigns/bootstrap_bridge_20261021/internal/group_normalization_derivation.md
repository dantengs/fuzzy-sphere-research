# 从本次实际 crossing 文件推导 SO(5) OPE 群论归一化

本说明只读生产文件，不拟合任何换算常数，不提交任务。输入是
`D:/WorkSpace/mathematica/cftboot_cluster/SO5_DQCP/vst_mixing/AutoEqu_O5_VST_n.txt`。
其 SHA-256 为 `4dde7371471d97406d7d1c7bebccbf4fce8fd3aa7ff95075e3d2e1b2d85b93ed`。
相邻精确根式版本为 `AutoEqu_O5_VST.txt`。本地脚本已逐项核对实际数值版本等于精确版本删除第 24 行 `H(t,s,t,t)`；因此实际为 29 行，精确版本为 30 行。核对覆盖全部 13 个 generic blocks、single block 和 identity，最大系数差小于 `4.3e-137`。

## 1. 可直接使用的结论

设 `A,B,R` 分别表示两个外算符和输出表示，维数为 `d_A,d_B,d_R`。采用 v0.3 的 unitary CG 定义，则本次 crossing 的系数为

\[
\boxed{\displaystyle
\beta_{ABR}=
\left(\frac{d_R}{d_A d_B}\right)^{1/4}
\lambda_{\mathrm{iso}}(A\otimes B\longrightarrow R)
=\frac{\lambda_{3j}}{(d_A d_B d_R)^{1/4}}.}
\]

这首先是群论部分的精确换算。本文对五个 leading scalar triples 的完整换算均取 \(\ell=0\)，因而没有空间自旋归一化问题。更高 \(\ell\) 的群论因子相同，但将完整 OPE 数值与 bootstrap block 比较时，仍须单独核对空间自旋的 block/张量约定。相位未固定的曲线只能比较模长；换算因子本身取正。

| 本次 single basis | FS 可用有号对角路径 | 精确换算 | 通过另一输出表示的等价式 |
|---|---|---|---|
| \(\beta_{svv}\) | \(S\) 插入 \(V\to V\) | \(\lambda_{\rm iso}(SV\to V)\) | \(\lambda_{\rm iso}(VV\to S)/\sqrt5\) |
| \(\beta_{vvt}\) | \(T\) 插入 \(V\to V\) | \(14^{-1/4}\lambda_{\rm iso}(TV\to V)\) | \(14^{1/4}\lambda_{\rm iso}(VV\to T)/\sqrt5\) |
| \(\beta_{sss}\) | \(S\) 插入 \(S\to S\) | \(\lambda_{\rm iso}(SS\to S)\) | 同左 |
| \(\beta_{stt}\) | \(S\) 插入 \(T\to T\) | \(\lambda_{\rm iso}(ST\to T)\) | \(\lambda_{\rm iso}(TT\to S)/\sqrt{14}\) |
| \(\beta_{ttt}\) | \(T\) 插入 \(T\to T\) | \(14^{-1/4}\lambda_{\rm iso}(TT\to T)\) | 同左 |

因此不能只对所有 FS 曲线统一乘 \(d_R^{1/4}\)。还存在由两个外表示决定的 \((d_A d_B)^{-1/4}\)。

实际作业将 `V$theta$OPE={OPE$svv,1,OPE$sss,OPE$stt,OPE$ttt}`，见作业 `.m` 第 89 行。因此该作业报告的是其余四个 \(\beta\) 对 \(\beta_{vvt}\) 的比值。

六种外通道的群论因子如下，`S,V,T` 的维数分别是 `1,5,14`：

| 外通道 | SO(5) 输出表示维数 | \(\beta/\lambda_{\rm iso}\) |
|---|---|---|
| \(vv\) | \(1,10,14\) | \(d_R^{1/4}/\sqrt5\) |
| \(ss\) | \(1\) | \(1\) |
| \(tt\) | \(1,10,14,35',55,81\) | \(d_R^{1/4}/\sqrt{14}\) |
| \(vs\) | \(5\) | \(1\) |
| \(vt\) | \(5,30,35\) | \((d_R/70)^{1/4}\) |
| \(st\) | \(14\) | \(1\) |

源码中的 `50,64,175,S84,S105` 为历史标签，在 SO(5) 下对应维数 `30,35,81,35',55`，不能直接拿标签数字充当维数。

## 2. 定义与输出表示置换

令 unitary CG 满足

\[
\sum_{a,b}C_{ab}^{Rr}C_{ab}^{Rr'}=\delta_{rr'},\qquad
P_R=\sum_r C^{Rr}C^{Rr\,T},\qquad
\|P_R\|_F^2=d_R.
\]

v0.3 三点函数去掉空间部分后的张量是
\(\lambda_{\rm iso} C_{ab}^{Rr}\)。其 Frobenius 范数为
\(\lambda_{3j}=\sqrt{d_R}\lambda_{\rm iso}\)。因此同一标量 triple 改变输出表示时，满足

\[
\sqrt{d_R}\lambda_{\rm iso}(AB\to R)
=\sqrt{d_A}\lambda_{\rm iso}(RB\to A)
\]

（以相容的 invariant 相位取号）。本次 \(\beta\) 是对此 triple 对称的归一化；上面框出的公式正好使两种输出给同一个 \(\beta\)。

## 3. 恒等算符检验：固定绝对尺度

精确 crossing 文件第 294 行起的 identity，与 singlet generic block 将
`(beta_vv1,beta_ss1,beta_tt1)=(1,1,1)` 后完全相同；脚本对每一行检验了这一等式。

但 unitary CG 的 \(C_{aa'}^{1}=\delta_{aa'}/\sqrt{d_A}\)，而规范化二点函数的 identity OPE 张量为 \(\delta_{aa'}\)。所以

\[
\lambda_{\rm iso}(AA\to1)=\sqrt{d_A},\qquad
\beta_{AA1}=1.
\]

这直接排除 \(\beta_{vvS}=\lambda_{\rm iso}(VV\to S)\) 与
\(\beta_{ttS}=\lambda_{\rm iso}(TT\to S)\)：正确的因子分别是
\(1/\sqrt5\) 与 \(1/\sqrt{14}\)。

## 4. vvvv 的精确 projector 推导

以 \(x=\delta_{ij}\delta_{kl}\), \(y=\delta_{ik}\delta_{jl}\), \(z=\delta_{il}\delta_{jk}\) 表示四点不变量：

\[
P_S=x/5,\quad P_T=(y+z)/2-x/5,\quad P_A=(y-z)/2.
\]

crossing 交换 \(x\leftrightarrow z\)。将 \(P^\pm=P\pm P^{\rm crossed}\)，可直接算得

\[
P_T^+=P_A^++4P_S^+,\qquad
P_T^-=-\frac72P_S^-,\qquad P_A^-=\frac52P_S^-.
\]

精确文件第 37–40、74 行给出 crossing columns

\[
V_S=(F,0,H),\quad
V_T=(2\sqrt{2/7}F,\sqrt{5/7}F,-\tfrac12\sqrt{7/2}H),\quad
V_A=(0,F,\tfrac12\sqrt{5/2}H).
\]

设该文件相对 unitary projectors 使用 \(\mathcal T_R=c_RP_R\)。由前两行关系可求出

\[
\frac{c_T}{c_S}=\frac{2\sqrt{2/7}}4=\frac1{\sqrt{14}},\qquad
\frac{c_A}{c_S}=\frac1{\sqrt{10}}.
\]

第三行的 \(H\) 系数独立核对这两个结果。由 identity 得 \(c_S=5\)，故
\(\mathcal T_R=5P_R/\sqrt{d_R}\)。同一物理四点张量必须满足

\[
\lambda_{\rm iso}^2 P_R=\beta_{vvR}^2\mathcal T_R,
\]

所以 \(\beta_{vvR}=d_R^{1/4}\lambda_{\rm iso}/\sqrt5\)。

## 5. tttt 与 mixed vvtt 的独立检验

取精确文件 `tttt` 的四个 \(F\) 行和两个 \(H\) 行，组成
\(F_t\in\mathbb R^{4\times6}\) 和 \(H_t\in\mathbb R^{2\times6}\)，列顺序
`1,14,10,81,35',55`。直接精确求值得到

\[
F_tH_t^T=0.
\]

进一步求解所有对角 metric \(W\) 的 \(F_tWH_t^T=0\)，其方程秩为 5，唯一的 metric 比例是
\(W\propto\operatorname{diag}(1,1,1,1,1,1)\)。crossing 的正负置换本征空间在 tensor 的 Frobenius 内积下正交，因此这说明各列的 tensor 范数相同，即
\(c_R^2d_R\) 不依赖 \(R\)。identity 给 \(c_1=14\)，得到
\(\mathcal T_R=14P_R/\sqrt{d_R}\)，故
\(\beta_{ttR}=d_R^{1/4}\lambda_{\rm iso}/\sqrt{14}\)。

`vvtt -> vttv` 的 3×3 recoupling matrix（s-channel 列 `1,14,10`，t-channel 列 `5,30,35`）为

\[
C=\begin{pmatrix}
1/\sqrt{14}&\sqrt{3/7}&1/\sqrt2\\
\frac32\sqrt{3/14}&1/\sqrt7&-\frac12\sqrt{3/2}\\
-\frac5{2\sqrt{14}}&\sqrt{3/7}&-1/(2\sqrt2)
\end{pmatrix},\qquad CC^T=I.
\]

这又独立检验了 mixed \(vt\) 通道使用相同范数的 invariant basis，得到
\(\beta_{vtR}=(d_R/70)^{1/4}\lambda_{\rm iso}\)。涉及 singlet 外算符的通道由
`vvss,ttss,vsvs,tsts` 及 single block 固定，给出 \(\beta_{svV}=\lambda_{\rm iso}\)、\(\beta_{stT}=\lambda_{\rm iso}\)。

注意：上述正交性用于求群论归一化，不涉及或拟合任何 FS/Bootstrap OPE 数值。

## 6. TTT 相对 VVT 的符号

取实对称 traceless 矩阵的正交基 \(E_A\)，使
\(\operatorname{Tr}(E_AE_B)=\delta_{AB}\)。正 zonal 分量为
\(E_0=\operatorname{diag}(-1,-1,-1,-1,4)/\sqrt{20}\)。选择

\[
C_{VV\to T}=E_A,\quad
C_{TV\to V}=\sqrt{5/14}E_A,\quad
C_{TT\to T}=\frac{\operatorname{Tr}(E_AE_BE_C)}{\sqrt{27/20}}.
\]

则 zonal CG 值分别是
\(C_{TV\to V}=\sqrt{2/7}>0\) 与
\(C_{TT\to T}=1/\sqrt3>0\)，与 v0.3 `cg_table.csv` 的带号值相同。
以这些张量直接做 mixed recoupling，得到
\(C_{S,V}=1/\sqrt{14}\)、
\(C_{T,V}=\frac32\sqrt{3/14}\)，恰好等于上面实际 crossing 矩阵中的正值。这固定了 \(\beta_{ttt}\) 与 \(\beta_{vvt}\) 之间的相对正号。

## 7. single block 的置换一致性与场相位

令 \(q=(b_{svv},b_{vvt},b_{sss},b_{stt},b_{ttt})\)。脚本逐行精确验证：

\[
q^TV_{\rm single}q=
(b_{svv},b_{sss},b_{stt})V_S|_{\Delta_s}(\cdots)^T
+(b_{vvt},b_{stt},b_{ttt})V_T|_{\Delta_t}(\cdots)^T
+(b_{svv},b_{vvt})V_V|_{\Delta_v}(\cdots)^T.
\]

精确版本全部 30 行恒等，删除 row24 后也即本次实际 29 行。这证明 single block 在改变输出表示时确实复用同一个三点 \(\beta\)，无需额外自由因子。

v0.3 整数 zonal、rank0 的 `signed_diagonal_same_state` 系数不依赖本征态的正负 gauge；代码 `blindpd/ope_exact.py` 第 133、155–161 行显式对齐同态并使用认证带号 CG。它们确实可以决定五个 scalar triples 的相对符号。其他 `magnitude_phase_not_fixed` 曲线不能提供这种证据。

场相位作用是：

\[
S\to-S:\ (\beta_{svv},\beta_{sss},\beta_{stt})\to-(\beta_{svv},\beta_{sss},\beta_{stt}),
\qquad
T\to-T:\ (\beta_{vvt},\beta_{ttt})\to-(\beta_{vvt},\beta_{ttt}).
\]

在 N10 以及所用外推截距中，FS 的三个 S 插入 leading diagonal 系数为负、两个 T 插入为正。采用 \(Z_{S,\mathrm{raw}}=-1\) 对应的统一场相位 \(S\to-S\)，不要逐点取绝对值。特别是 SSS 原始系数在 N5–7 为正、N8–10 为负；统一翻转后仍保留这一有限尺寸符号变化。

## 8. 独立复现

运行同目录 `verify_group_normalization.py`，生成 `group_normalization_checks.json`。
该脚本仅在本目录写 JSON，不修改任何生产源文件。检查项目是：精确/实际数值 crossing 对照、identity 全行归一化、vv projector 关系、tt 唯一 metric、mixed matrix 正交、TTT 相对符号、single/generic 全行置换一致性。
