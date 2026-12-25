# 研究报告包

人类入口：研究总览（原路径 `index.html`）；完整阅读版（原路径 `ALL_REPORTS.html`）。AI入口：详尽总交接（原路径 `AI_HANDOFF.md`）。

每个 `models/<id>/` 中有 `report.html` 与 `AI_HANDOFF.md`，分别面向人类和后续 AI。

| id | 研究分支 |
|---|---|
| so5_dqcp | 四味 SO(5) DQCP：ED、KK、OPE、桥接、外推、t4 与后续测量 |
| o5_vector | 六味 O(5) vector：固定点、调参、KK/OPE 与版本 |
| ising | Ising：SO3lver、N18/N22 与工程对照 |
| dqcp_dmrg | 同一 DQCP 模型的 block2 DMRG 方法 |
| engineering | 共用 CPU、GPU、跨节点、RBM、学习资产与资源预算 |

`audit/`保留审计底稿；`content/`保存人类报告源文字；`tools/`保存可重建脚本；`inventory/`保存机器索引、证据哈希与验收。原始研究文件未被移动或删除。

重建顺序：`tools/build_inventory.py` → `tools/assemble_handoffs.py` → `tools/build_reports.py` → `tools/verify_reports.py`。它们只生成研究文档，不触发物理计算。

本报告自身导航可离线使用；源数据链接指向原项目 E 盘路径，复制报告包不会同时复制约5.3万个原始文件。索引不是逐文件科学审查证明，读取失败与剔除目录见inventory_summary.json。图表及大型检查点沿用已有验收证据，本轮没有全量重算。
