1. **概要**：两点差异对实与复固定点判断无定性影响；两套数据均难分实固定点与慢流。
2. **最关键的细节**：
   - 撤回五对 OLS-GLS 越界拒绝：verify_numerics.log（原路径 `verify_numerics.log`） 两万次抽样下图 S1 的 $p=0.0728$、`3_N25_both` 为 $0.0651$，原 $0.046$ 系 $800$ 次抽样涨落。
   - 收敛后全检验零定性翻转：[verify_numerics.csv](../../gemini_carbon_fuzzy_mc/verify_numerics.csv) 中 `two_exact` 与图 S1 六位全同；五对 WLS 两图均拒绝 $p=0.0133/0.0061$，四对 $N\ge 25$ 两图均通过 $p=0.635/0.449,\hat\omega=1.22/1.05$。
   - 临界区轨迹与坍缩结论恒定：两图均不排除自举候选 $p=0.248/0.167$，与慢流简并 $\Delta\mathrm{AIC}=-2.88\to -2.61$、无先验 $+0.20\to -0.07$。
3. **可能会出问题的细节**：
   - $(25,\theta_{\max})$ 均值与误差协同仍使五对 OLS-GLS 的 $p$ 从 $0.467$ 压至边缘值 $0.073$，而 $N=13$ 次领头曲率使五对 WLS 恒失效。
   - [verify_numerics.py](../../gemini_carbon_fuzzy_mc/verify_numerics.py) 证实 $800$ 次自助协方差在 $p\approx 0.06$ 边界有约 $\pm 0.03$ 散度，边界判据须用 $\ge 2\times 10^4$ 次抽样。

