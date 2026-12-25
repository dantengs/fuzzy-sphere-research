1. **概要**：敏感性由 $N=25$ 均值与误差棒协同主导；$N\ge 25$ 自由 $\omega$ 联合检验通过。
2. **最关键的细节**：
   - 临界区实复判据对四因子均钝感：[ablation_2pts_factorial_table.csv](../../gemini_carbon_fuzzy_mc/ablation_2pts_factorial_table.csv) 中 $\Delta\mathrm{AIC}_{\mathrm{BS}-\mathrm{CFP}}$ 单因子变动 $\le 0.51$，总变动仅 $-2.88\to -2.61$。
   - 恶化主因是 $N=25$ 均值×权重交互：[ablation_2pts_and_free_omega_summary.txt](../../gemini_carbon_fuzzy_mc/ablation_2pts_and_free_omega_summary.txt) 中全角 $\mathrm{AIC}+23.02$ 含 $N=25$ 均值 $+5.85$、误差 $+6.86$、交互 $+11.18$，而 $N=49$ 在五对 OLS-GLS 中反降 $\chi^2$ $-0.78$。
   - 自由 $\omega$ 联合零点斜率 GLS 分尺度分化：ablation_2pts_and_free_omega_gls.json（原路径 `ablation_2pts_and_free_omega_gls.json`） 中含 $(13,25)$ 五对加权 WLS 在两图均拒绝 $p=0.010/0.003$，剔除 $N=13$ 后四对两图均通过 $\hat\omega=1.21/1.05,p=0.625/0.437$。
3. **可能会出问题的细节**：
   - 五对无权 OLS-GLS 单独改均值 $p=0.133$ 或单独改误差 $p=0.273$ 均未拒绝，仅 $N=25$ 两者同改才越界至 $p=0.042$。
   - $N=13$ 存在显著次领头曲率，单幂联合检验须以 $N\ge 25$ 或双指数修正为准，此时 $\hat\omega\approx 1.05\text{--}1.21$ 与自举单态隙 $\omega\ge 1$ 自洽。

