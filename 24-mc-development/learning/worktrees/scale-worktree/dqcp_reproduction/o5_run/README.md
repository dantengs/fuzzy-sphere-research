# O(5) vector model：fuzzy-sphere 首轮数值实验

## 结论与代码来源

这是对通用 $O(N)$ fuzzy-sphere Hamiltonian 的**独立 O(5) 推广**。`o5_vector_scan.jl`、参数扫描、态识别、cost、OPE 测量、校验和结果汇总均在本项目中重新编写；没有下载或复制一份现成的 O(5) 程序。外部代码依赖只有通用精确对角化库 [FuzzifiED.jl](https://github.com/FuzzifiED/FuzzifiED.jl)，本项目锁定 `FuzzifiED 1.3.0`。

物理模型来自 Guo、Zhou、Wei 与 He 的一般 $O(N)$ 构造：[arXiv:2512.02234](https://arxiv.org/abs/2512.02234)。该文数值上只跑到 $O(2),O(3),O(4)$，没有发表 O(5) 的临界参数。因此这里的 O(5) 耦合、结果及有限尺寸外推都是探索性结果，不能表述成论文复现出的已知 O(5) 数字。

## 物理目标

用六种最低 Landau level 费米子实现五分量 order parameter：五个 flavour 构成 $O(5)$ vector，另一个是 singlet；取

\[
N_f=6,\qquad N_e=N_{\rm orb},
\]

并对角化

\[
H=\int_{S^2}\!d\Omega\left[(n_{\rm tot})^2
-U_1\sum_{a=1}^{5}V_a\nabla^2V_a+h_1n_{00}\right],
\qquad V_a=\psi_a^\dagger\psi_0+\psi_0^\dagger\psi_a.
\]

若调到 Wilson–Fisher 临界点，球面能隙应满足 state–operator correspondence

\[
\Delta_{\cal O}=\alpha(E_{\cal O}-E_0),\qquad \alpha=v/R.
\]

程序用空间角动量 $L^2$ 和 $O(5)$ Casimir 识别共形塔。当前 Casimir 规范为

| $O(5)$ 表示 | 物理候选 | $C_2$ |
|---|---|---:|
| singlet $\mathbf1$ | $S,T_{\mu\nu}$ | 0 |
| vector $\mathbf5$ | $\phi$ | 2 |
| antisymmetric $\mathbf{10}$ | $J_\mu$ | 3 |
| rank-2 ST $\mathbf{14}$ | $T_2$ | 5 |
| rank-3 ST $\mathbf{30}$ | $T_3$ | 9 |
| rank-4 ST $\mathbf{55}$ | $T_4$ | 14 |

默认分块采用两个 $SO(5)$ Cartan charge、vector parity 和 $R_y(\pi)$，并只计算目标表示所需的最高权 sector。`--sector-mode=weyl` 则在零权空间按 $B_2$ Weyl 群分块，用作独立交叉检查。

## 调参判据

对每个 $(U_1,h_1)$，程序解析消去能标 $\alpha$，最小化论文 Appendix B 型谱 cost。拟合量为

\[
(T,J,\phi,S,T_2,\partial\phi-\phi,
\partial S-S,\partial T_2-T_2,\partial^2\phi-\phi),
\]

目标为

\[
(3,2,0.516985,1.7182,1.162,1,1,1,2).
\]

$\Delta_\phi$ 与 $\Delta_S$ 取自 [Hasenbusch 2022](https://arxiv.org/abs/2112.03783)；$\Delta_{T_2}=1.162(10)$ 取自 [Bonati–Calero Soler 2025](https://arxiv.org/abs/2505.03446)。程序还同时输出三种尺度：全 cost 最优尺度、固定 stress 为 3 的尺度、固定 current 为 2 的尺度。后三者不一致的程度直接诊断有限尺寸误差。

## 实际运行结果

最终用于跨尺寸比较的是共同耦合

\[
(U_1,h_1)=(0.197,-0.0985),
\]

它位于 $N_{\rm orb}=6,7$ 的低 cost 斜谷中。它不是“精确临界耦合”。本轮运行覆盖：$N_{\rm orb}=4,5,6$ 各 25 个最终网格点，$N_{\rm orb}=7$ 为 15 个局部网格点；此前的探索网格另行保留，但不用于下表。

| $N_{\rm orb}$ | $Q$ | $\Delta_\phi$ | $\Delta_S$ | $\Delta_{T_2}$ | $\Delta_J$ | $\Delta_T$ | $\Delta_{T_4}$ |
|---:|---:|---:|---:|---:|---:|---:|---:|
| 4 | 0.08345 | 0.52337 | 1.47354 | 1.23029 | 2.17082 | 2.91252 | 3.14610 |
| 5 | 0.07358 | 0.51976 | 1.50566 | 1.21559 | 2.13083 | 2.94107 | 3.09074 |
| 6 | 0.06689 | 0.51884 | 1.53343 | 1.20839 | 2.10368 | 2.95157 | 3.05537 |
| 7 | 0.06158 | 0.51915 | 1.55672 | 1.20495 | 2.08432 | 2.95667 | 3.03149 |

几个直接观察：

- $Q$ 随尺寸单调下降；current 和 stress 同时向精确值 2、3 漂移。
- $N_{\rm orb}=7$ 已把 $\Delta_\phi$ 做到参考值的约 0.4%，但 $S,T_2,T_4$ 仍有显著有限尺寸偏差。
- $N_{\rm orb}=7$ 的低谱还得到 $\Delta_{T_3}=2.0454$；文献预期约 1.94，漂移方向合理。
- $L^2,C_2$ 本征残差通常在 $10^{-12}$ 或更小，说明表示与自旋标签不是靠近似能量猜出来的。

用四个小尺寸做**仅供诊断**的一次 $1/N_{\rm orb}$ 线性拟合得到：

| 量 | $1/N_{\rm orb}\to0$ | 参考值 |
|---|---:|---:|
| $\Delta_\phi$ | 0.5124 | 0.516985 |
| $\Delta_S$ | 1.6635 | 1.7182 |
| $\Delta_{T_2}$ | 1.1693 | 1.162(10) |
| $\Delta_J$ | 1.9691 | 2 exact |
| $\Delta_T$ | 3.0196 | 3 exact |
| $\Delta_{T_4}$ | 2.8773 | 2.77(2) MC；场论约 2.80--2.82 |

由于只有四个小尺寸，这些截距不是最终 CFT 误差棒。尤其 $S$ 和 $T_4$ 对外推形式敏感；protected 的 $J,T$ 接近精确值，只能说明 $1/N_{\rm orb}$ 在当前范围是一个有用的诊断 ansatz。

## OPE 测量

`o5_ope.jl` 使用最高权密度

\[
V_+=E_{1,6}+E_{6,2}
\]

直接计算圆柱矩阵元比值

\[
\lambda_{\phi\phi S}=
\left|\frac{\langle\phi_+|V_{+,00}|S\rangle}
{\langle\phi_+|V_{+,00}|0\rangle}\right|,
\]

\[
\lambda_{\phi\phi T_2}^{\rm bootstrap}=
\frac1{\sqrt2}
\left|\frac{\langle T_{++}|V_{+,00}|\phi_+\rangle}
{\langle\phi_+|V_{+,00}|0\rangle}\right|.
\]

第二式的 $1/\sqrt2$ 把单位 projector 规范换成常见 bootstrap 的 $2P^T$ 规范。

| $N_{\rm orb}$ | $\lambda_{\phi\phi S}$ | $\lambda_{\phi\phi T_2}^{\rm bootstrap}$ |
|---:|---:|---:|
| 4 | 0.24522 | 0.79561 |
| 5 | 0.26224 | 0.81944 |
| 6 | 0.27539 | 0.83466 |
| 7 | 0.28598 | 0.84522 |
| 粗略 $1/N$ 截距 | 0.3390 | 0.9118 |

$V_+$ 与 $V_-$ 共轭方向给出的结果逐尺寸一致到 $10^{-14}$。$\lambda_{\phi\phi S}$ 的粗略截距可与 FRG 工作值约 0.354、$\epsilon$ 重求和约 0.382 比较；当前尚没有同等可靠的 $O(5)$ mixed-bootstrap OPE 岛误差。OPE 对 UV operator mixing 比低谱更敏感，这里的四尺寸截距应看成先导估计。

## 如何运行

在工作区根目录执行：

```powershell
julia --project=dqcp_reproduction -e 'using Pkg; Pkg.instantiate()'
```

单点 smoke test：

```powershell
julia --project=dqcp_reproduction dqcp_reproduction/o5_run/o5_vector_scan.jl `
  --mode=point --sector-mode=highest --nm=4 --states=14 `
  --u-values=0.197 --h-values=-0.0985 `
  --outdir=dqcp_reproduction/o5_run/my_results
```

二维网格：

```powershell
julia --project=dqcp_reproduction dqcp_reproduction/o5_run/o5_vector_scan.jl `
  --mode=scan --sector-mode=highest --nm=6 --states=14 `
  --u-values=0.187,0.192,0.197,0.202,0.207 `
  --h-values=-0.106,-0.1035,-0.101,-0.0985,-0.096 `
  --outdir=dqcp_reproduction/o5_run/my_results
```

OPE 与结果汇总：

```powershell
julia --project=dqcp_reproduction dqcp_reproduction/o5_run/o5_ope.jl 4 5 6 7
julia dqcp_reproduction/o5_run/summarize_results.jl
```

校验：

```powershell
julia --compiled-modules=no --project=dqcp_reproduction `
  dqcp_reproduction/o5_run/validate_o5.jl
```

本机曾在多个 Julia 进程并发预编译后触发 Windows 临时 pidfile 问题，所以校验命令保守地加了 `--compiled-modules=no`；这不是模型错误。

## 输出文件

- `scan_nmX.csv`：每个耦合点的 cost、三种尺度和主要标度维数。
- `spectrum_nmX.csv`：逐态能量、$\Delta$、$L^2,C_2$、残差和 sector 标签。
- `best_nmX.csv`：该网格内最低 cost 点。
- `finite_size_summary.csv`：共同耦合下的四尺寸主表。
- `extrapolation_1overN.csv`：透明可复算的一次拟合。
- `ope_fixed.csv`：OPE 比值、两种 $T_2$ 规范及共轭校验。

## 下一步

当前结果足以证明六-flavour O(5) fuzzy-sphere Hamiltonian、表示分块和小尺寸共形塔能够工作，但还不足以发表精密 CFT 数据。下一步优先级应是：扩大到 $N_{\rm orb}=8,9$；沿低-cost 斜谷做联合有限尺寸调参，而非逐尺寸追单一最小点；加入不参与 cost 的高阶共形塔；最后再做 conformal perturbation theory 所需的相关 OPE 和 relevant deformation 矩阵元。
