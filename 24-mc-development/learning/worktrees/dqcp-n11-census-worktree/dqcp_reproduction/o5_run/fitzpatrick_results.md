# O(5) fuzzy sphere：Fitzpatrick 生成元改进结果

本报告对应分支 `codex/o5-fitzpatrick-improvement`。实现依据
[Fardelli–Fitzpatrick–Katz 2025](https://arxiv.org/abs/2409.02998) 的红外共形生成元构造，
以及其 [2026 OPE 工作](https://arxiv.org/abs/2602.04958) 的
$K^\dagger K$ primary/descendant 分离思路。这里固定 Hamiltonian
$(U_1,h_1)=(0.197,-0.0985)$，统一以 $\Delta_T=3$ 标定能量；生成元改进不改变裸谱。

## 最终运行设置

```powershell
julia --compiled-modules=no --project=dqcp_reproduction `
  dqcp_reproduction/o5_run/o5_fitzpatrick_generator.jl `
  --nms=6 --nstates=48 --anchor-nstates=64 `
  --target-nstates=48 --k2-threshold=0.8 `
  --outdir=dqcp_reproduction/o5_run/results_fitzpatrick_final/n6

julia --compiled-modules=no --project=dqcp_reproduction `
  dqcp_reproduction/o5_run/o5_fitzpatrick_generator.jl `
  --nms=7 --nstates=48 --anchor-nstates=64 `
  --target-nstates=48 --k2-threshold=0.8 `
  --outdir=dqcp_reproduction/o5_run/results_fitzpatrick_final/n7
```

`anchor-nstates=64` 只用于较深的 singlet $R_y=-$ 谱，以找到
$\partial S$ 与 $\partial\partial^2S$；其余 vector、$T_2$ target 只求 48 态。
这种拆分避开了 Windows/FuzzifiED 在所有负宇称扇区同时求 64 态时出现的
`ReadOnlyMemoryError`。

## 生成元的留出检验

三个 singlet 锚定矩阵元是训练条件；$\phi$ 与 $T_2$ 没有参与拟合，因而是
holdout。$F$ 是 $\Lambda_z|\mathcal O\rangle$ 指向目标 level-1 descendant 的
方向 fidelity，$\epsilon_A$ 是其模长相对 $\sqrt{2\Delta_\mathcal O}$ 的误差。

| $N_{\rm orb}$ | vacuum leakage raw→fit | $F_\phi$ raw→fit | $\epsilon_{A,\phi}$ raw→fit | $F_{T_2}$ raw→fit | $\epsilon_{A,T_2}$ raw→fit |
|---:|---:|---:|---:|---:|---:|
| 6 | 0.141636 → 0.0001406 | 0.876600 → 0.994150 | 0.106532 → 0.050594 | 0.957247 → 0.997294 | 0.123437 → 0.016760 |
| 7 | 0.151398 → 0.0002719 | 0.863296 → 0.994142 | 0.119091 → 0.033296 | 0.949496 → 0.996962 | 0.126133 → 0.017481 |

两个尺寸的三约束矩阵均为 rank 3，条件数分别为 2.88、3.21，约束残差为
$10^{-15}$ 量级；第三个锚定态的目标维数被已算 singlet 谱从上下包住。
因此 N=6,7 的 fit 被程序标为 accepted。N=5 也可在 anchor cutoff 64 时通过，
但 $\phi$ 振幅误差从 0.08115 微增到 0.08149，所以小尺寸改善并不完全单调。

## 非平凡的 $S'$–$\partial^2S$ 分离

在 singlet 标量四态窗 $\{0,S,S',\partial^2S\}$ 中得到

| $N_{\rm orb}$ | 完整 $K^\dagger K$ 谱 | $\Delta_{S'}^{K}$ | $\lambda_{\phi\phi S'}^{K}$ | $\kappa_D/(4\Delta_S-2)$ | $F(K_zD,\partial S)$ |
|---:|---|---:|---:|---:|---:|
| 6 | $0,0,1.3\times10^{-15},3.24517$ | 3.50967 | 0.0113676 | 0.76639 | 1.00000 |
| 7 | $0,0,1.8\times10^{-15},3.63430$ | 3.54761 | 0.0130178 | 0.84163 | 1.00000 |

三个近零模和一个 $O(1)$ descendant 模形成清楚的谱隙。descendant 的
$K_z$ 像与 $\partial S$ 完全对齐；其 CFT $K^2$ 代数比值从 N=6 的 0.77
提高到 N=7 的 0.84，方向与连续极限一致。对应的
$\Delta_D-\Delta_S$ 为 2.307、2.209，也向 CFT 值 2 移动。

裸能量本征态在这一近简并双态中强烈混合。以 N=7 为例，两个 raw 态的
OPE 绝对值为 0.00162、0.02327，而 K-projected primary 给出 0.01302；因此
不能把单个 raw 态 0.00162 与 projected 值直接解释成“误差降低八倍”。正确结论是：
$K^\dagger K$ 给出了一个稳定、具有共形意义的 primary 方向；是否改善
$\lambda_{\phi\phi S'}$ 的连续极限仍需 N=8,9 和不同 cutoff 的外推。

## 为什么最低态 OPE 不变

程序得到

| $N_{\rm orb}$ | $\lambda_{\phi\phi S}$ raw/K | $\lambda_{\phi\phi T_2}$ raw/K |
|---:|---:|---:|
| 6 | 0.2753942 / 0.2753942 | 0.8346606 / 0.8346606 |
| 7 | 0.2859804 / 0.2859804 | 0.8452202 / 0.8452202 |

这不是“没有效果”的 bug：最低 $S,\phi,T_2$ 没有更低能的同表示 $\ell=1$
态，所以它们运动学上自动处于 $K^2=0$ 子空间，投影只能返回原态。这里的相等
只是规范和代码方向的回归检查；Fitzpatrick 方法的收益首先出现在高 primary
与 descendant 近简并的窗口。

## 截断失败测试

N=6、source 24、target 32 时只找到两条锚定约束，程序标记
`generator_fit_accepted=false`；若仍强行使用欠定解，vacuum leakage 从 0.142
爆增到 438，$F_\phi$ 降到 0.0013。把 singlet anchor cutoff 提到 64 后，
第三个 $\ell=1$ singlet 出现，rank/bracket 检查通过。这个反例说明
`anchor-nstates` 不是纯粹的性能参数，而是物理可信度条件。

## 当前结论边界

- 已证明：低能三锚定生成元在 N=6,7 的两个未训练表示上同时改善方向与振幅；
  $K^\dagger K$ 非平凡地分开 $S'$ 与 $\partial^2S$。
- 尚未证明：裸 spectrum 的收敛改善。这里没有改 Hamiltonian。
- 尚未证明：最低 OPE 的收敛改善。它们的投影是平凡的。
- $S'$ OPE 已从“混合的能量本征态”变成可定义的 primary 候选，但只有两个尺寸，
  尚不能给出可信连续极限或与 bootstrap 的精密比较。
