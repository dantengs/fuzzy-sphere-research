# DQCP N≤12 数据与代码审查专项台账

> 由 `ledger.toml` 自动生成，请勿手改本文件。更新：2026-11-01；队列核对：2026-11-01 21:04（一次性查询，审查期间只有 5824 在算，本审查未提交 Slurm 作业）。
> 本审查只读原数据，副本和新输出都在 fuzzy sphere计算事务/DQCP_audit_Nle12_20261101。盲分析边界：未读 2306.16435 的 P/D 标签，未运行 unblind。

## 当前在算与排队

| 作业 | 名称 | 节点 | 状态 | 说明 |
|---|---|---|---|---|

## 待办

- [ ] **AT1** [可选] 下次复用前修 Tcc A2–A4（半整数 OPE 边缓存身份、stageB 重启、流水线上游失效）
  - 生产数据未触发，但换 g 或复用缓存时会出错。需立 v0.2.8。
- [ ] **AT2** [可以开始] 方法文档 §12 把 “各阶段 producer 都是 v0.2.7” 改成 N11、N12 的 basis 为 v0.1.16
  - METHODS_production_Tcc_v027_20261027.md；结论不变，论文写法要准确。
- [ ] **AT3** [被阻塞] 5824 与后续 KK/OPE 完成后，把 N12 半整数接入，另建 blind_v9 重跑（被 5824 阻塞）
  - 代码不改；配置沿用 blind_audit_v1。

## A1 数据盘点、分类与副本

把本地 N≤12 数据按 N 分类，复制一份并统一格式，原文件不动。

<details><summary><b>全量清单、分类、去重副本、统一表</b> · 2026-11-01 · 完成 · 本地分析 · 2 项</summary>

扫描 8 个本地根目录 21.5 万文件并算 SHA。DQCP 相关数据去重后 13791 个文件 9.34 GB 复制到 data/N{NN}/raw 和 data/multi_N；N5–12 生成 unified/ 统一表。原文件未改未删。

- 副本到原路径的映射：catalog/file_manifest.csv。格式说明：data/SCHEMA.md。
- 路径含 unblind、paper、tableVI 的 1525 个文件未读未复制，清单在 catalog/blinded_paths_not_read.txt。
- 本地检查点 .jls（N_lt9、N10 窗口、ope_route 的 N10/N11 half 等）也已复制；_tcc_bridge/work 的 3.8 万个测试夹具没有复制。

文档：`E:/CodeXFiles/fuzzy sphere计算事务/DQCP_audit_Nle12_20261101/data/SCHEMA.md`

输出：`local: DQCP_audit_Nle12_20261101/data`；`local: DQCP_audit_Nle12_20261101/catalog`

| 作业 | 名称 | 节点/资源 | 时间 | 状态 | 说明 | 数据去向 |
|---|---|---|---|---|---|---|
| local-manifest | 本地 SHA 清单（21.5 万文件） |  |  | ✅ 完成 | 116 s。catalog/local_sha256.tsv。 | → classify_local.py → build_store.py |
| build-store | 按 N 建副本 + 统一表 |  |  | ✅ 完成 | 13791 文件，大小逐个核对，0 不符。 | data/N{NN}/{raw,authoritative,blind_inputs,unified} |

</details>

## A2 本地与集群一致性

确认本地数据与集群结果一致；集群独有的文本数据补到本地。

<details><summary><b>本地 ↔ 集群 SHA 核对与补齐</b> · 2026-11-01 · 完成 · 本地分析 · 0 项</summary>

集群 10.5 万文件清单（小于 200 MB 的算 SHA，244 个大文件 1.84 TB 只记大小）。权威文本 307 个全部一致；盲分析输入 N5–11 全部在集群找到同 SHA；N12 主链 KK/OPE 用只读导出器重导 48 个文件逐字节相同。集群独有文本 5364 个路径（0.22 GB）已全部下载或内容已有。

- 没有发现本地与集群内容矛盾的权威文件。本地同名旧文件都是早期快照（如 N12 影子 run、3888 时点的 summary），已在数据副本中按版本分开。
- 1.84 TB 检查点留在集群/NAS，只记录清单：catalog/cluster_big_files.tsv。
- 集群 Tcc 代码 code_v027 与本机 Tcc_v021 工作树 79 个文件逐字节相同。
- scripts/cluster_manifest.sh 首版用 xargs -P 并行写同一文件有交错风险，已改串行并重算；分析用的是串行结果。

输出：`cluster: /nfs/work/researcher/review/audit_Nle12_20261101（只放清单和打包，未改被扫描目录）`；`local: catalog/authoritative_copy_check.csv`；`local: catalog/blind_inputs_vs_cluster.csv`；`local: catalog/n12_reexport_check.json`；`local: catalog/cluster_only_by_root.csv`

</details>

## A3 以 Tcc 为标杆的版本比对

同 (N,g) 比较各版本的谱、KK、OPE，指出不一致。

<details><summary><b>与 Tcc 标杆比对（谱、KK、OPE）</b> · 2026-11-01 · 完成 · 本地分析 · 1 项</summary>

旧代码用过的非 g* 耦合，用 Tcc v0.2.7 在本机同 g 重算后再比，这是之前没有做过的同 g 比较。结论见 compare/INCONSISTENCIES.md。

- 能量：同 g 比较 932 张表，最大差 6.9e-9，没有一张超过 1e-6。79 张旧表的 g 没有重算，不计入。
- 标签：只有 higher_external_ope 的 8 张 T×V 表把 C2=6 标成 30。
- KK：能配上的表在阈值 0.25 没有模式翻转。
- OPE：同 g 的 φφS、φφT14、φφJ、φφstress 差 ≤7.6e-14（约定换算后）；N5 的 1.1e-8 来自 g 只存 5 位。

文档：`E:/CodeXFiles/fuzzy sphere计算事务/DQCP_audit_Nle12_20261101/compare/INCONSISTENCIES.md`

输出：`local: compare/spectrum_final_vs_tcc.csv`；`local: compare/kk_sources_vs_tcc.csv`；`local: compare/ope_vs_tcc_same_g.csv`；`local: compare/local_tcc_legacy_g`

| 作业 | 名称 | 节点/资源 | 时间 | 状态 | 说明 | 数据去向 |
|---|---|---|---|---|---|---|
| local-legacy-g | Tcc v0.2.7 本机同 g 重算（N5–9，13 个耦合） | 本机 Ryzen 9950X / 24 线程 |  | ✅ 完成 | 代码用 scripts/tcc_v027_copy（与集群逐文件相同）。N5–7 全部与 N8 g=0.8904 跑全流程（到 ope）；N8 g=0.9、0.9437 和 N9 g=0.915 为省时间只跑 L≤2 的谱，所以 N9 g=0.915 的 OPE 没有比较。首次运行因工作树 .git 指向失效路径而全部失败，改用副本后重跑。 | → final_spectrum_compare.py、kk_compare.py、ope_compare.py |

</details>

## A4 代码分支严格审查

判断哪套代码有物理错误或代码错误，用独立程序核对标杆。

<details><summary><b>代码分支审查与独立基准</b> · 2026-11-01 · 完成 · 本地分析 · 0 项</summary>

新写不依赖 FuzzifiED/Tcc 的独立程序，核对 H、C2、φφ OPE、KK 生成元与 K²、物理宇称。逐家族判定见 code_audit/CODE_AUDIT.md。

- 标杆可信：N5、N6 独立复现能量、C2 标签、宇称（498/498、1044/1044）、φφS、φφT14、生成元系数比（差 ≤2.2e-14），N5 的 K² 迹相同。独立核对只到 N6。
- 物理错误：Zhou v0.0.1/2 偶数 N C2 相位；higher_external_ope 的 T×V 表示对应（新发现）；merge_analyze.py 两处符号；blindpd v0.1–v0.3.0。
- 代码错误：kimi-ds/gemini/alpha/beta 的求解器和验收层；Tcc 的 A2–A4（未触发，未修）。
- 不严谨：k-projection 强制保留模式、无前沿守护；跑动 g 精度不足。

文档：`E:/CodeXFiles/fuzzy sphere计算事务/DQCP_audit_Nle12_20261101/code_audit/CODE_AUDIT.md`

输出：`local: scripts/independent_ed.py、independent_c2.py、independent_ope.py、independent_kk.py、independent_parity.py`；`local: code_audit/evidence/higher_ope_non_tt_cluster_copy.jl`

</details>

## A5 全 N 正式盲分析

用去重后的输入跑 v0.5.0，与现有判断对照。

<details><summary><b>v0.5.0 全 N 正式盲分析（blind_audit_v1）</b> · 2026-11-01 · 完成 · 本地分析 · 2 项</summary>

代码 v0.5.0 未改；配置等于 blind_v8，只换输入路径与 run_id。冻结 venv（Python 3.10.12 / numpy 2.2.6 / pandas 2.3.3）。这是第一次 N5–12 全部用 3889 主链和 v0.5.0 的正式运行（T03、T04）。判断与现有结果一致，差异全部可归因。

- 2712 个物理能级：primary 450、primary_resolved 5、descendant 1386、mixed 536、其余见 blind/class_counts_gate090.csv。
- N5–11：与 verify_formal_blind_v7 的 2448 个能级完全相同，OPE 曲线 λ 差 0。N12：与 N12_latest（10-28）264/264 相同；相对影子 run 变 23 个，全部由 3889 补全引起。
- 相对 v0.3.5 gate090 变 66 个：44 个来自 descendant_span 规则，22 个来自 N12 主链。直接 P↔D 只有 N12 C2=2 L2 两个（D→primary_resolved，只靠 S3(b)，单独标注）。
- 0.90 与 0.85：210 个能级变化，直接 P↔D 为 0。
- 复跑 50 个输出，只有 MANIFEST、SUMMARY、harden_config 不同（时间戳和路径）。
- 性质：冻结后的方法修订，不是严格独立的盲分析。11-02 核对会话记录：运行前已从项目文档读到部分论文数值、解盲汇总和 4 个原表空白项；未运行 unblind；配置和代码未受影响。代码审查和 Tcc 比对都不是盲的。详见 REPORT.md §8。N12 无 stageB half（5824 在算）。

文档：`E:/CodeXFiles/fuzzy sphere计算事务/DQCP_audit_Nle12_20261101/REPORT.md`

输出：`local: blind/results/gate090`；`local: blind/results/gate085`；`local: blind/results/gate090_repro`；`local: blind/level_changes_attributed.csv`

| 作业 | 名称 | 节点/资源 | 时间 | 状态 | 说明 | 数据去向 |
|---|---|---|---|---|---|---|
| blind_audit_v1 | blindpd.formal gate 0.90 | 本机，冻结 venv |  | ✅ 完成 | 46 s。K² 回归 N5–12 ≤5e-15，单元测试通过。可发布 OPE 行 3663。 | → compare_blind.py、level_change_table.py |
| blind_audit_v1_gate085 | blindpd.formal gate 0.85（敏感性） | 本机，冻结 venv |  | ✅ 完成 |  |  |

</details>
