# Fig.9c 能动张量通道按附录 C 重导（T09，2026-11-12）

- **用户决定（11-12）：** 复现附录 C，乘回 √2 重新导出。
- **问题：** `paper2306_all_figures_20261023` 里冻结的换算因子 `paper_f_phiphi_stress` = 1/(√5·2√2) = 1/(2√10)，比附录 C 的定义 f = λ_iso/(2√5) 多除了一个 √2。这个值来自 blind v0.3.4 的 `convention_factors.csv`，v0.5.1 的 `comparison/unblind.py` 第 10、19 行用的也是它。
- **做法：**
  - 把 `spectrum_ope/` 和 `paper_style.py` 复制到本目录，10-23 的原交付件不动。
  - 冻结的数据快照 `spectrum_ope/data/` 不改；只在 `make_spectrum_ope.py` 读入换算因子之后，断言原值确实是 1/(2√10)，再改成 1/(2√5)。Table III 的脚注同步改成 1/(2√5)（Appendix C）。
  - 依次运行 `python make_spectrum_ope.py` 和 `python make_fig09c_common_axis.py`。
  - 改前的输出留在 `spectrum_ope/outputs_20261023_before/` 作对照。
- **核对**（spectrum_ope/STRESSFIX_CHECK.txt（原路径 `spectrum_ope/STRESSFIX_CHECK.txt`））：
  - `Fig09c_source.csv` 共 28 行。stress 通道的 f 都恰好乘了 √2（误差 <1e-12），λ_iso 不变，T、J、S 三个通道完全不变。
  - N5–11 的 stress f 依次为 0.0804、0.0945、0.1053、0.1139、0.1209、0.1269、0.1320。
  - Table III 的 csv 只有 stress 行的 factor 和 f_N5–N11 改变。
  - 其余 PDF 去掉时间戳后逐字节相同。Fig04 的 SVG 去掉时间戳和 matplotlib 随机生成的元素 id 后也相同。
  - Fig.9c 已目视检查，4 个通道都在 0–1.3 的坐标范围内。
- **没有改的：** v0.5.1 的 `comparison/unblind.py`（第 10、19 行）仍是 1/(2√10)。它在冻结代码清单里，留到下一版对照脚本再改。数据仍是 blind v0.3.4（N5–11），没有换成 blind_v9。
