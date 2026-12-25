# SO(5) 球面投影 Monte Carlo 的数学约定

适用范围为 `SO5-contact-v2` 模型、`LLL-spin-v2` 约定、`quadrature-slice-bridge/1` 算法、`cpp17-chain/4` 实现、`static-f64/1` 静态数据和 `DQCP1` 文件格式。版本入口为 [frontend/config.py](../../../04-so3-ritz/20261215-ising/frontend/config.py)。改变哈密顿量、量纲或算符归一化须更新对应语义版本，重新生成问题标识与标杆。本文定义待检验的量和判据，运行证据应另附配置、代码版本、环境和实测偏差。

## 1. 态空间、单位与哈密顿量

单位球上取最低 Landau 能级（LLL），$N\ge2$ 个轨道，$s=(N-1)/2$，轨道 $j=0,\ldots,N-1$ 对应 $m=j-s$。味指标 $0,1,2,3$ 依次为 $(\uparrow,0),(\uparrow,1),(\downarrow,0),(\downarrow,1)$。Fock 序为 $4j+f$，每个自旋块维数 $d=2N$，内部序为 $2j+v$。半填充 $2N$ 个粒子，归一化试探 Slater 态 $|T\rangle$ 每轨道占据味 $0,3$。单块试探矩阵 $T_\uparrow=(e_{2j})_j$，$T_\downarrow=(e_{2j+1})_j$。内积 $x^\dagger y$ 共轭第一项，文件中矩阵为小端 C 序，末指标变化最快。

取 $\hbar=1$，接触赝势 $V_0=1$。物理能量为 $E_{\rm code}V_0$，物理虚时间为 $\tau_{\rm code}\hbar/V_0$。$0\le g\le4$ 无量纲。令 $t=i+j$，所有轨道和均限制在合法指标内，取正根

$$
 w_0(t,i)=\sqrt{\frac{\binom{N-1}i\binom{N-1}{t-i}}{\binom{2N-2}t}},\qquad
 A_{ff'}^{(k,t)}=\sum_i w_k(t,i)c_{t-i,f'}c_{i,f},\quad f<f' .
$$

偶相对角动量 $0\le k<N$ 的总角动量为 $N-1-k$。在 $k\le t\le 2N-2-k$，从 $w_0$ 起逐次乘 $[(2i-t)/N]^2$，对前序模式两遍正交化并归一，最后一个有效系数取正，区间外置零。定义

$$
 P_{kt}=A_{03}^{(k,t)}+A_{12}^{(k,t)},\qquad
 O_k=\sum_t P_{kt}^\dagger P_{kt},\qquad
 \mathcal H=2\sum_{t,f<f'} A_{ff'}^{(0,t)\dagger}A_{ff'}^{(0,t)}-gO_0 .
$$

$P_{kt}$ 不另除 $\sqrt2$。能量始终测量上式正规序的总能量，独立于所选单态通道列表。可用 [Fock 空间构造](../../../04-so3-ritz/20261215-ising/reference/dqcp_v2/ed.py) 核对各味交换符号。

## 2. 场、传播和采样分布

欧氏时间演化为 $e^{-\tau\mathcal H}$，投影长度 $\Theta=L\Delta\tau$，`dt` 为 $\Delta\tau>0$。右手坐标，方位角从 $+x$ 朝 $+y$ 增大。$z=\cos\theta$ 用 $N$ 点 Gauss–Legendre，$\phi_p=2\pi p/(2N-1)$ 等距，$p$ 为快指标。乘积求积权 $\sum_q w_q=4\pi$，角向相位取正号，离散平均为 $(2N-1)^{-1}\sum_p$。

$$
 u_{qj}=\sqrt{\binom{N-1}j}\cos^{N-1-j}(\theta_q/2)
 \sin^j(\theta_q/2)e^{i(j-s)\phi_q},\qquad
 F_q=u_qu_q^\dagger,\quad \rho_q^2=(2N-1)w_q/(4\pi).
$$

$F_q^2=F_q$，$\sum_q\rho_q^2 F_q=(2N-1)I/N$。记 $\sigma_c=(I,\sigma_x,\sigma_y,\sigma_z)$，$n_{qc}=\sum_{\alpha=\uparrow,\downarrow} c_\alpha^\dagger(F_q\otimes\sigma_c)c_\alpha$，$\lambda=(1-g/4,-g/4,-g/4,g/4)$。接触核分解给出 $\mathcal H=\sum_{qc}\rho_q^2\lambda_c{:}n_{qc}^2{:}$。因 $\sigma_c^2=I$，每个平方的单收缩均为 $n_{q0}$。半填充下 $\sum_q\rho_q^2 n_{q0}=2(2N-1)I$，故中心化后

$$
 \sum_{qc}\rho_q^2\lambda_c(n_{qc}-2\delta_{c0})^2-\mathcal H
 =\sum_q\rho_q^2[(-3+g/2)n_{q0}+(4-g)I]=-2(2N-1)I .
$$

该常数在归一化比值中抵消。固定场传播层从单位阵起，按 $(q,c)$ 正向、再完全反向依次右乘
$\exp[\rho_q x\sqrt{-\Delta\tau\lambda_c}\,F_q\otimes\sigma_c]$。正 $\lambda_c$ 用正虚根，零系数跳过，每次出现均取独立标准正态场，单片宽度 $2N(2N-1)\#\{c:\lambda_c\ne0\}$。高斯平均后每次对应半步，形成对称二阶分裂。单个构型不能代替平均后的多体演化。

时间片 $B_l$ 把列向量从截面 $l$ 送到 $l+1$，$B(b,a)=B_{b-1}\cdots B_a$。设 $m=\lfloor L/2\rfloor$，$U_0=I$。中心化电荷相位抵消后，物理权为 $w^{(0)}$。加入两个人工桥分支作重要性采样，

$$
 w^{(h)}=|\det[T_\uparrow^\dagger B(L,m)U_h B(m,0)T_\uparrow]|^2,\quad
 W=w^{(0)}+\frac{\alpha}{2}(w^{(1)}+w^{(2)}),\quad r=w^{(0)}/W .
$$

$\alpha=$ `bridge_weight`。默认桥为逐轨道 $e^{i\theta_0 A_h/\sqrt N}$，$\psi_j=2\pi(j+1/2)/N$，$A_1=\cos\psi_j\,\sigma_x+\sin\psi_j\,\sigma_y$，$A_2=(-\sin\psi_j\,\sigma_x+\cos\psi_j\,\sigma_y+\sigma_z)/\sqrt2$。`uniform_xy` 采用 $\sigma_x,\sigma_y$ 和角 $\theta_0$。桥仅改变采样分布，测量均取无桥路径。

目标为标准高斯测度乘 $W$。逐片 pCN 提议 $x'=\sqrt{1-h^2}x+h\eta$，$\eta$ 为独立标准正态，严格按 $\log u<\log W'-\log W$ 接受。可再以独立步幅更新 $z=L^{-1/2}\sum_l x_l$，给各片加 $(z'-z)/\sqrt L$。步幅只在热身时调整。PCG64 初态由 `root_seed, task_id, chain_id` 派生。逐块保留 $\sum rX,\sum r$，合并后相除，禁止先等权平均各块比值。

## 3. Green 函数和原始观测量

截面对 $0\le a\le b\le L$ 唯一并对反射 $(L-b,L-a)$ 闭合。置 $t_a=a\Delta\tau,t_b=b\Delta\tau$。连续虚时间的对照目标为

$$
 C_{ij}(a,b)=
 \frac{\langle T| e^{-(\Theta-t_b)\mathcal H_s}\mathcal O_i^\dagger
 e^{-(t_b-t_a)\mathcal H_t}\mathcal O_j e^{-t_a\mathcal H_s}|T\rangle}
 {\langle T|e^{-\Theta\mathcal H_s}|T\rangle} .
$$

$s,t$ 分别标记源和插入后的目标扇区。第一指标为晚端，第二指标为早端。有限投影时保留各截面的一点量，连通项在相同截面对上减去两个重权均值之积，再合并不同截面对。

以单块为例，$B_l Q_l=Q_{l+1}R_l$，$Q_0=T_\uparrow$，$L_b$ 为 $B(L,b)^\dagger T_\uparrow$ 的正交标架。令 $X_b=(L_b^\dagger Q_b)^{-1}L_b^\dagger$，实际使用线性求解。固定场收缩约定为

$$
 D_b=Q_bX_b,\quad H_{ij}(a,b)=\langle c_j^\dagger(b)c_i(a)\rangle_x
 =[Q_aR_a^{-1}\cdots R_{b-1}^{-1}X_b]_{ij},\quad
 G_{ij}(b,a)=\langle c_i(b)c_j^\dagger(a)\rangle_x .
$$

$J=I_N\otimes\sigma_z$，由 $B_l^\dagger J B_l=J$ 和互补试探态得
$D_\downarrow=I-JD_\uparrow^\dagger J$，$G_\uparrow=JH_\downarrow^\dagger J$，$G_\downarrow=JH_\uparrow^\dagger J$。每对按 $[D_b,D_a,G,H]$ 排列上自旋块。等时 $H=D,\ G=I-D$，$D^2=D$，$\mathrm{tr}D=N$。有限投影固定场的 $D$ 可非厄米。

轨道矩阵 $Y_{\ell M}$ 用投影后的球谐与 $Y_{00}$ 之比。$Y_{00}=I$，$Y_{10}=\sqrt3 L_z/(s+1)$，$Y_{20}=\sqrt5[3L_z^2-s(s+1)I]/[(s+1)(2s+3)]$，正 $M$ 按 $[L_+,Y_{\ell M}]/\sqrt{(\ell-M)(\ell+M+1)}$ 递升，$Y_{\ell,-M}=(-1)^M Y_{\ell M}^\dagger$。记 $Q_{\ell M}(V)=c_\uparrow^\dagger(Y_{\ell M}\otimes V)c_\downarrow$，$\Phi_{\ell M}=\sum_\alpha (\pm)_\alpha c_\alpha^\dagger(Y_{\ell M}\otimes\sigma_z)c_\alpha$，上正下负。

| 原始通道 | 早端算符及顺序 |
|---|---|
| `phi_perp, dphi, ddphi` | $Q_{\ell M}(\sigma_z)$，$\ell=0,1,2$ |
| `current_J, dJ` | $Q_{\ell M}(I)$，$\ell=1,2$ |
| `phi_para` | $\Phi_{00}$，保留两端一点量 |
| `tensor_T, dT` | $Q_{00}(\sigma_z)Q_{\ell M}(\sigma_z)$，$\ell=0,1$ |
| `singlet` | $O_k$，晚端和早端各自按配置的 $k$ 排列 |

晚端均取相应伴随。自旋多重态按 $M=-\ell,\ldots,\ell$ 排列分量，先求和再除以 $2\ell+1$，$N=2$ 略去 $\ell=2$。自旋升算符使用单一分量，张量无额外因子。中点结构因子 $S_\ell=\sum_M\langle\Phi_{\ell M}^\dagger\Phi_{\ell M}\rangle/[(2\ell+1)N^2]$，`m2` 为 $S_0$。这些量没有做连续场或 OPE 归一化。

使用 Condon–Shortley 球谐时，投影与递升算符之间含有 $(-1)^{\ell+M}$。这是轨道随 $z$ 增大的方向与角动量基次序相反产生的坐标反射。异通道比较须先统一相位，详见[矩阵级验证](validation.md)。

离线分析在每个端点对上直接计算 $\langle O_i^\dagger(b) O_j(a)\rangle-\langle O_i^\dagger(b)\rangle\langle O_j(a)\rangle$，目前只针对单态和纵向通道。使用原始加权和与同一分母，晚端厄米量已是伴随插入。每次删掉一整条链后重算所有比值和非线性组合。对 $C\ge3$ 条链，中心化删一估计乘 $\sqrt{(C-1)/C}$ 存为因子 $F$，协方差按 $\sum_c F_{ci}F_{cj}^*$ 重建。

能量与 $m^2$ 使用 $h_i=r_i(\mathrm{Re}\,X_i-\bar X)$。按 $|h_i|$ 排序，报告前若干样本的 $\sum h_i^2$ 份额及假设排除后的比值。影响份额不等同于方差贡献的独立估计，不用于丢弃样本。精简包按单链挑选，合并链后排序可能不同。

## 4. 数值保护及证据边界

以下阈值对应随附配置。$\epsilon=2^{-52}$。接受边界距离不超过 $64\epsilon L(1+|\log W'|+|\log W|)$ 时丢弃试算状态，从同一随机状态逐分支重放整扫。集体判定在重放时仍落在临界区且启用桥分支时，候选路径用单侧 QR 重新求值。最终比较使用严格小于，等号拒绝。可恢复的 QR 数值异常也可触发重放，仍失败则停止。重放仍为双精度，不能保证任意接近边界的判定与精确实数算术一致。

版本 3 对初始、恢复、热身和正式采样的物理传播层，在计算权重之前逐片检查 $\|B_l^\dagger J B_l-J\|_F/\max(1,\|B_l\|_F^2)\le10^{-11}$。该检查也覆盖未被接受的局部和集体候选。内核返回的层含非有限值或残差超限时立即中止，保留此前提交的状态。若传播内核在生成候选层时已返回错误码，采样器允许从同一随机状态重放一次，仍失败则停止。人工桥旋转仅要求幺正，不对其施加物理层约束。测量入口再次检查物理层。

- QR 三角因子和归一化重叠矩阵检查条件数上限 $10^{10}$，重叠还要求最小奇异值大于 $64d\epsilon$。QR 和物理层 $J$ 恒等式的归一化残差阈值为 $10^{-11}$。硬性检查失败不能当作普通拒绝。
- Green 重叠条件数超过 `dd_threshold`（默认 400）、各截面裸 $\log|\det|$ 极差超过 $10^{-12}$ 或投影相对残差超过 $10^{-11}$ 时，以 GCC binary128（113 位有效数）重算路径。互补路径直接使用 $(B_l^{-1})^\dagger$，再检查极差、粒子数、投影、等时关系与 $D_a H=H=HD_b,\ D_bG=GD_a=0$。对照版的 double-double 与新实现算术不同。
- 若 $\|G\|_F^4>4096\max(1,\min(|T|,|dT_{-1}|,|dT_0|,|dT_1|,|\overline{dT}|))$，张量收缩及均值改用有效位至少 64 的 `long double`，平均后再舍入。静态表、传播层输入及存档观测量实虚部均为 binary64。升精度不能恢复输入已丢失的有效位。残差和触发阈值均不提供长矩阵乘积或最终观测量的严格误差证书。

版本 4 对采样中的上三角 $R$ 同序累加 $\log|R_{ii}|$。对 $R^{-1}R=I$ 逐列求绝对值上界，$y_j=(1+\sum_{i<j}|R_{ij}|y_i)/|R_{jj}|$，可得 $\kappa_2(R)\le N\|R\|_1\max_j y_j$。实现放大正项累加结果以覆盖舍入，极端尺度直接退回 SVD。仅上界小于 $\min(10^6,\mathrm{max\_condition}/16)$ 时允许跳过该次 SVD。重叠矩阵的奇异值下限、QR 残差、物理层检查与 Green 诊断不变。两种临界判定都在测试二进制中验证阈值下邻、等值和上邻。临界重放不构成精确实数证明。

### 四类验证

1. **数学与物理验证**核对半填充、正规序、守恒量及小系统有限 $\Theta$ 精确对角化目标，单独检查投影和时间步极限。
2. **代码验证**可取 $N=2,g=1,L=2$，全零场、关闭桥，在首次更新前检查任意截面。应有 $B_l=I,\ W=r=1,\ D_\uparrow=\mathrm{diag}(1,0,1,0),\ H=D_\uparrow,\ G=I-D_\uparrow$，$\Phi_{00}=4,\ S_0=4$。仅 $03$ 对占据，故 $E=(2-g)(2N-1)=3$。这是确定性算例，不能代替高斯平均。
3. **数值误差评估**固定问题和输入，对比独立高精度求解，分开改变 $\Delta\tau,\Theta$ 和采样量，并报告对每个目标量的影响。
4. **回归测试**固定配置、种子和逻辑链，随机状态与判定逐位比对，原始分量、每端一点量、两点矩阵与块和逐项核对。小例按舍入尺度报告。病态长链的 $\max_i\left[|x_i-y_i|/\max(1,|x_i|,|y_i|)\right]\le10^{-9}$ 是经验回归门槛，不能据此声称机器精度一致。

### 六类误差预算

下表为评估方案。未附独立结果的项目一律记为待估。生产分析应逐观测量另列目标容许值、实测估计、控制参数、适用范围与证据等级。

| 误差来源 | 控制与证据 |
|---|---|
| 模型 | LLL、接触相互作用和有限 $N$ 的适用性须由物理假设与跨尺寸比较说明，当前仅能作敏感性分析。 |
| 截断 | 固定插入间隔，延长两侧投影长度，检查试探态污染。只对保留的 $k,\ell$ 作结论。 |
| 离散化 | 固定 $\Theta$ 与物理插入时间，对半减小 $\Delta\tau$，检验二阶区间。单点不能给出外推偏差。 |
| 迭代求解 | 主链用直接 QR、LU 和三角求解，无迭代停止误差。另用迭代 ED 或拟合时单列容差与残差。 |
| 浮点舍入 | 分开比较静态系数、层、重叠及收缩，记录最坏残差、升精度和重放次数。后端差异属经验估计。 |
| 统计采样 | 检查热身、链间一致性、自相关和权重集中度。用独立整链删一法重算分母、连通项及派生量，单链短测不报可靠统计误差。 |

定义 $\Sigma_{ij}=\mathbb E[(X_i-\mu_i)(X_j-\mu_j)^*]$。线性组合 $Y=\sum_i a_iX_i$ 有 $\mathrm{Var}(Y)=\sum_{ij}a_i\Sigma_{ij}a_j^*$。比值及拟合在配对重采样中完整重算。确定性界 $|\Delta X_i|\le e_i$ 导出 $|\Delta Y|\le\sum_i |a_i|e_i$。统计标准误、系统偏差和严格界分列。固定标杆无法确认新架构在未覆盖参数、大尺寸、长投影、罕见近奇异路径上的正确性，也不足以认证平衡、连续极限或临界物理结论。
