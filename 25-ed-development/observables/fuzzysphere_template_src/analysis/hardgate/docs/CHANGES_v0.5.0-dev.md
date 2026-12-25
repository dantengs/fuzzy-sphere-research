# v0.5.0-dev：实现 descendant_span_v1（2026-10-25）

本版本以 v0.4.1 为基础（复制时核对 manifest，0 处不一致；冻结规则文件的 sha 也一致），实现了冻结规则 `descendant_span_v1`。干跑结果见 `DRYRUN_descendant_span_v1.md`。

## 代码
| 文件 | 内容 |
|---|---|
| `blindpd/descspan.py`（新增） | S1 的 SVD 截断 σ² ≥ 1−g；S1′ 贪心接受；S2 主角冲突拆分（不做 Gram–Schmidt）；S2 判定顺序；S3(b) 证据；规则文件读取与 sha 校验（`load_rule`） |
| `blindpd/spectrum.py` | `analyse_size` 只在 `cfg["descendant_span"]` 存在时调用 `descendant_span_v1` 和 `ds_raw_row`，否则逐字节等同 v0.4.1。新增内容：R0 overcomplete 判定（与 harden_v1 T1 的定义相同），截去方向的来源记录，冲突记录，模式的 conflict_pair 标记，原始能级的新列（cls_v035、w_descendant_v035、w_descendant_S1、w_primary_clean、w_conflict、sector_overcomplete、ds_applied、sector_n_conflicts、conflict_id） |
| `blindpd/run.py` | 新类别加入 CLS_ORDER；启用规则时写出 `descendant_span_conflicts.csv` 和 `descendant_span_dropped.csv`，包括 stageB 扇区 |
| `blindpd/resolve_s3.py`（新增） | S3 的 (a)(b)(c) 判定、副本与模式的身份、S4 传播（物理能级、物理 ID、轨迹、OPE 发布资格）；只处理整数扇区 |
| `tools/ds_dryrun_report.py`（新增） | 干跑的逐案报告和验收检查 |
| `tests/test_descspan.py`（新增） | 冻结规则要求的 4 项单元测试，以及 S2 判定顺序和 S3/S4 合并规则的测试 |
| `config/gate090_ds_{B,A,S1prime}.json`、`config/harden_v1_on_ds_*.json` | 干跑用的配置。与 gate090 相比只多了 `descendant_span`（含规则路径、sha 和选项）、`run_id`、`status` |

## 实现中的选择（规则没有写明的地方，均已如实记录）
1. **NUM_ZERO = 1e-10**：S3(b) 要求 d "只落在 guarded 源上"，判据为 1 − (guarded 权重) ≤ 1e-10。这是浮点泄漏的数值零容差，不是物理参数。
2. **扇区间顺序**：S2 按扇区键排序依次执行；从 D 中移除 dᵢ 只通过数值泄漏（约 1e-16）影响别的扇区。
3. **(b) 的适用对象**：只用于带冲突方向的能级和模式。`_overlap` 类没有冲突方向时，(b) 不给证据。（干跑中 `_overlap` 类没有出现。）
4. **(a) 的含义**：对能级，看同一 phys_level_key 的其他副本；对模式，看同一 phys_id 的其他副本中是否有不带 conflict_pair 的。选项 A 中，未应用规则的扇区按 v0.3.5 的类别计入 (a)。
5. **(c) 的含义**：能级用 harden T3 的能级窗口状态，模式用 T3 的模式窗口状态。`outside_shrunk_domain` 和 `not_tested` 不算反对。
6. **stageB 不做 S3**：stageB 没有 T3，冲突保持待定。

## 运行
```
<冻结 venv>\python.exe -X utf8 -B tests\test_descspan.py
<冻结 venv>\python.exe -X utf8 -B -m blindpd.run config\gate090_ds_B.json <新目录 run>
<冻结 venv>\python.exe -X utf8 -B -m blindpd.harden config\harden_v1_on_ds_B.json <新目录 harden>   # baseline.run 指向上一步的输出
<冻结 venv>\python.exe -X utf8 -B -m blindpd.resolve_s3 <run> <harden> <新目录 resolve>
```
`harden_v1_on_ds_*.json` 中的基线路径写死为 `results/run_ds_*`。如果换了输出目录，需要另建 config。

## 状态
- 这是开发版本，干跑结果不是正式结果。
- 是否把选项 B 的结果用作正式分类，以及正式运行由哪个会话负责，由用户决定。
- 第 4 节第 1 条所述 P_resolved 只靠 (b) 的问题，冻结的 v1 规则内无法消除。如果要改，必须另立 v2 并重新冻结，不能依据本次干跑的结果去调整规则。
