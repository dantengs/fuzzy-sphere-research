# fs_curves_in_boot_v0.3.1.csv（2026-10-22）
- 由 blind v0.3.1 的 ope_curves.csv 生成，转换脚本 convert_fs_to_boot.py 本身没有改动。
- 与旧文件 fs_curves_in_boot.csv 相比，只有 5 行 S 插入对角曲线的 `lambda_boot` 改变了符号，现在是正确约定下的值：Ô_S = O_S/Z_S_raw，S 的相位由 ⟨φ|n0|S⟩>0 锚定。
- `lambda_boot_phase_aligned` 列与旧文件完全相同，因为旧文件当时已经手工做过 S→−S 对齐。
- 在 v0.3.1 中不再需要这一步翻转：λ_vvS = +0.2419 本身就是正的。

# fs_curves_in_boot_v0.3.2.csv（2026-10-22）
- 由盲分析 v0.3.2 的曲线生成。half 扇区曲线只使用精确收缩的点，以及截断但严格相对误差界 ≤1% 的点（审计项 A1）。
- 与 v0.3.1 版相比：只有 half 曲线变化，其中一部分曲线因剩余点数不足，截距变为 NaN。

# fs_curves_in_boot_v0.3.3.csv（2026-10-23）
由盲分析 v0.3.3 生成。half 扇区全部改为原始窗口精确收缩，不再有截断。目标态 Z_Δ>5 的通道需另加跨扇区系统误差，见盲分析的 docs/CHANGES_v0.3.3.md。
