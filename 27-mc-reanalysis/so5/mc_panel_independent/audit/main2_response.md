1. **概要**：不改变实与复固定点难分结论，但使含 $N=25$ 的单幂导数检验翻转为拒绝。
2. **最关键的细节**：
   - 临界区 $N\ge 25,\theta\ge\pi/4$ 均未排除：[fig2a_vs_figs1_parallel_summary.txt](../../gemini_carbon_fuzzy_mc/fig2a_vs_figs1_parallel_summary.txt) 中自举与慢流 $p=0.167/0.147$，$\Delta\mathrm{AIC}=-2.88\to -2.61$，无先验 $\Delta\mathrm{AIC}=+0.20\to -0.07$。
   - $N\ge 49$ 与留出外推排序不变：[fig2a_vs_figs1_parallel_comparison.csv](../../gemini_carbon_fuzzy_mc/fig2a_vs_figs1_parallel_comparison.csv) 中 2D FSS $p=0.070$，留出误差自举 $5.45$ 仍优于慢流 $9.05$。
   - 含 $N=25$ 单幂检验高度敏感：fig2a_vs_figs1_parallel_results.json（原路径 `fig2a_vs_figs1_parallel_results.json`） 中全角线性 FSE 自举 $\mathrm{AIC}+23.02$，联合斜率 GLS 在 $\omega=0.7725$ 由 $p=0.563$ 跌至 $0.030$。
3. **可能会出问题的细节**：
   - 图 S1 将 $(25,\theta_{\max})$ 权重放大 $10.8$ 倍，令 $(13,25)\to(25,49)$ 经验斜率非单调而击穿单幂次修正假设。
   - 原文未说明两图源该两点版本差异，任何依赖 $N\le 25$ 极端耦合点权重的单幂排除判据均不可靠。

