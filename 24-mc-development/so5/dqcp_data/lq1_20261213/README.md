# LQ1 本机数据与结果索引

2026-12-13。先读相邻独立仓库 dqcp_standalone/docs/lqcd_results.md、lqcd.md、lqcd_protocol.md 和 lqcd_lock.md。仓库分支 codex/feature-lqcd-t-spectrum，采样和拟合执行代码 e3ed4fe。T 为 SO(5) 内部对称无迹张量，空间角动量零。旧数据是探索性复算，新增 7.68 仅与 15.36 作有限投影对照。两个尺寸均未通过改善标准，不发布物理能隙。

- figures_checked/overview.pdf 与 PNG 为交付图，CSV 给出绘图数值。figures 为保留的初版，曾将贴边结果四舍五入成 0.000 ± 0.000，不作引用。preview.png 是修正版 PDF 的栅格预览。
- old/ 源自相邻 so5_pp1_20261213 的 128/256 整链分组。both/ 是含短侧的联合报告，最初的长侧汇总和训练量逐项一致。report.json 中 null 表示无法报告，数值 0 也要结合拟合警告。all_models.csv 是 486 行全候选表，old_models.csv 是最初的 324 行。训练行及附加收缩敏感性行无删组误差，不应按 0 处理。audit_both.log 与 audit_old.log 为分块独立复算计数。
- 计划文件、seal.json、命令日志和两个 bin 表来自新深度。results/ 为导出的分块权重、原始复分子和诊断。depth.tar 为全部新链、探针、封存及其导出结果，共 547696640 字节。execution.tar 是执行代码快照。恢复和复算见独立仓库 docs/lqcd.md，restore.log 记录解包复算后的逐字节检查。需要旧数据时保留同级 PP1 目录。真正的源数据均在本机。
- gof/gof.json、profiles/profile.json、rank_bound.json 为事后条件残差、剖面与单态权重上界，未进入决策。synthetic/ 为独立合成数据及逐样本完整输出，不是真实观测。最终回归日志为 final-linux.log 与 final-win.log。SHA256SUMS 可在本目录用 sha256sum -c SHA256SUMS 核对。
