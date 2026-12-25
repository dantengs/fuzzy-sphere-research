# 问题

分别从 arXiv:2612.27410v1 的图 2(a) 和图 S1 独立取数拟合，对 SO(5) 固定点性质的判断是否相同，定量依据是什么？

# 回答

1. **概要**：主窗口判断相同：均排除实固定点、支持复固定点慢流；大尺寸显著性不同。
2. **最关键的细节**：
   - A4.txt（原路径 `A4.txt`） 示 $N_{\mathrm{orb}}\ge 25$ 时 fig2.pdf（原路径 `fig2.pdf`） 与 figs1.pdf（原路径 `figs1.pdf`） 均 `0/16` 过零，$\max\beta_{\bar g}^{\mathrm{fit}}$ 为 $-0.0514/-11.6\sigma$ 至 $-0.0250/-3.3\sigma$，三次判别式 $\Delta<0$ 达 $-2.1\sim-4.5\sigma$。
   - $N_{\mathrm{orb}}=193$ 时五组有效维数 $\Delta_A^{\mathrm{eff}}=0.609\sim 0.644<0.79$，一致排除稳定 DQCP，且 `97,193` 差分无跨尺寸持续正交点。
   - $N_{\mathrm{orb}}\ge 49$ 时图 2a 仍全负达 $-2.32\sigma$，但图 S1 的 $Q_{1,7/12}$、$Q_{1,1/2}$ 升至 $+0.73\sigma$、$-0.11\sigma$，难单独排除 $\Delta_A\simeq 0.614$ 多临界零点。
3. **可能会出问题的细节**：
   - 图 S1 含 $\gamma=1,1/2$ 比值受 Legendre 交替短距振荡干扰，`69,137` 差分局部跳至 $+2.41\sigma$，且两图在 $\theta=255\pi/512$ 处 $N_{\mathrm{orb}}=25,49$ 有两处轻微数据差异。
   - $\theta\ge 7\pi/16$ 处图 2a 按 $Q_\infty-CN_{\mathrm{orb}}^{-1/2}$ 拟合较纯幂律破缺优 $\Delta\mathrm{AIC}=-2.4\sim-5.9$，$N_{\mathrm{orb}}\ge 49$ 线性外推零点 $0.64>\bar g_{\max}$，难排除可及区外实固定点。

