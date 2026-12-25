# T20 纯盲分析结果（N5–12，2026-11-12，已冻结）

**结论：** 按计划书 v2 第 4 节步骤 0–6 完成。R0（主结果）和 R1（对照）都已输出，代码、配置、输入、输出的 SHA 全部记在 FREEZE.json（原路径 `FREEZE.json`）。冻结后没有改过规则和分析代码（FREEZE 的 `outputs` 段核对：`code_unchanged_since_stage0 = true`，`config_unchanged_since_stage0 = true`）。本会话没有读 blind_v9 或其他旧结果，也没有做任何解盲或与论文的对照。

## 1. 每一步做了什么

| 步骤 | 内容 | 结果 |
|---|---|---|
| 0 | 从 v0.5.1 复制出 [blind_pd_pipeline_v0.6.0_pureblind](../../../../../../26-spectroscopy/pure/blind_pd_pipeline_v0.6.0_pureblind/README.md)（`comparison/`、`docs/`、`tools/` 没有复制，也没有打开）。去掉 `per_N_rows.csv`：CG 由新模块 `so5cg.py` 用 SO(5) ⊃ SO(4) 群论重算；c_l 用公式；Z 读各 N 的 `ope3.toml`；整数回归行读各 N 自己的 fullQ `xy_blocks_raw.csv`；删除半整数“生产值”路线和 `ope.py`。比对 v0.1（见 [step0/V01_COMPARISON.md](step0/V01_COMPARISON.md)）。合成数据单元测试全过（step0/unit_tests.log（原路径 `step0/unit_tests.log`））：`test_so5cg` 77 项检查，包括已知 CG 值、完备性、用多项式乘法算符独立验证 Wigner–Eckart；另有 `test_units`、`test_fixes_v041`、`test_harden`、`test_descspan` 4 个文件。写 FREEZE `stage0` | 通过 |
| 0′ | 冻结前用真实输入做了一次管道干跑，只看退出码（R0、R1 都是 0），输出没有读就删了。两次失败都来自干跑环境：cd 作用域、跨盘 relpath | 记录在此，代码未因此修改 |
| — | 第 6 节 HDD（就是 NAS 的 ZFS 池 hdd_raidz2）是否解压：问了你，你选 **A 不解压** | — |
| 1 | 登录节点只读重导：KK（N5–12）、fullQ OPE 边（N5–12）、stageB（半整数 N5–11、(1,1) 扩窗 N5–7）。只写进 /dev/shm 临时目录，用 tar 流传回，结束即删（已核实删除）。其余生产文件逐个对 SSD 上的 SHA | **第一次中止**：我脚本里 N10 的 parity/ope3 目录名写错（实际是 `N10_L4`），还没有做任何比对。经你同意只改了这两处路径，修订记在 FREEZE `stage0_amendment_1`，然后重跑：**80 项全部一致** |
| 2 | 用 N6–10 的 KK 算 κ，写入 step2/kappa.json（原路径 `step2/kappa.json`） 和 FREEZE `step2` | κ = 0.04216965 |
| 3–5 | R0：`blindpd.run`。R1：`blindpd.formal`（run + harden + resolve）。整数 N5→N12、半整数 N5→N12、(1,1) 扩窗 N5–7，用同一个 κ。跨 N 合并副本、轨迹、1/N 拟合、OPE 曲线 | 全部门槛通过（见第 3 节） |
| 6 | 全部输出（75 个文件）算 SHA，写入 FREEZE `outputs`；汇总在 [outputs/SUMMARY.md](../../../../../../26-spectroscopy/pure/outputs/SUMMARY.md) | 已冻结 |

R1 第一次没有启动：我的 shell 写法让 PY 变量进了后台作业，第二个子 shell 里它是空的（退出码 127）。当时 `outputs/R1` 还不存在，所以直接重新启动。日志保留在 `outputs/logs/R1_launch_failed_exit127.log`。

## 2. 一致性表（步骤 1，step1/consistency.csv（原路径 `step1/consistency.csv`））

| 项 | N | 比较方式 | 结果 |
|---|---|---|---|
| KK 导出 | 5, 6, 11, 12 | 重导与本机逐字节比较 | 相同 |
| KK 导出 | 7, 8, 9, 10 | 边全部逐字节相同；meta.json 用预登记的例外比较 | 相同。差别只在 1、20、30、30 个块的 `eig_ckpt_sha`：这些 eig.ckpt 已归档到 NAS，SSD 上重导时为 null。本机记录的 SHA 全部能在 NAS 备份清单里找到，合计 81 个，与计划书溯源表一致 |
| fullQ OPE 边 | 5–12 | 逐字节 | 相同 |
| stageB 半整数 | 5, 6 | 完整导出器，逐字节 | 相同 |
| stageB 半整数 | 7–11 | 不读窗口的导出器：bin 逐字节相同，meta 除 `windows` 外完全相等 | 相同；窗口字段用本机导出（选项 A） |
| stageB (1,1) 扩窗 | 5, 6 / 7 | 完整 / 不读窗口 | 相同 |
| parity.csv、ope3.toml、coverage_run.toml | 5–12 | SHA 对 SSD 原文件 | 相同 |
| fullQ 回归行、stageB 半整数生产行、(1,1) 生产行、imagenorm | 5–12 | SHA 对 SSD | 相同 |
| 原始窗口边（rawtarget） | 5–12 | 每个文件的 SHA 对 SSD 作业输出 | 相同 |
| N12 半整数 blind_v9 导出（作业 7289） | 12 | 每个文件的 SHA 对 SSD 输出；没有重导，因为需要读 205 GB 的 L2 窗口 | 相同 |
| v9 半整数库 SHA256SUMS | 5–12 | 352 个文件 | 相同 |

`ope3.toml` 只保留 phi_normalization、Z_T、Z_S_raw、beta、vacuum_expectation_Os 五个字段，`coverage_run.toml` 只保留 g（inputs/INPUT_MANIFEST.csv（原路径 `inputs/INPUT_MANIFEST.csv`） 记录原文件和精简后文件的 SHA）。没有读 `ope3_named.csv`。

## 3. κ 和门槛

- κ = **0.042169650342858224**：log₁₀κ 直方图的最少计数区间左端是 −1.5，计数 7，池里有 2851 个模式。R0、R1 运行时重算的值与步骤 2 相同。
- 整数 OPE 回归：18641/18641 行匹配，最大相对差 2.8e-11。stageB 的 11 组 KK 回归、OPE 回归都 100% 匹配，宇称与整数副本的不一致数为 0。
- 插入算符轨迹：φ = `5|L0|P-1|b1`，T = `14|L0|P+1|b1`，S = `1|L0|P+1|b2`。
- 冻结后对 CG 做了诊断（outputs/diagnostics/cg_cross_sector.json（原路径 `outputs/diagnostics/cg_cross_sector.json`），没有改动任何规则或输出）：同一对 (X, Z) 在不同 SO(4) 扇区得到的 |λ|，与该对中位数之比，在每个（插入，扇区）组合里中位数都是 1.000，10%–90% 分位都在 1 ± 0.008 以内。群论 CG 在 s0_s0、s1_s1、s2_s2、s0_s2、half、(1,1) 扩窗各扇区相互一致。

## 4. 各 N 分类计数（物理能级，Δ ≤ 6.25）

**R0 整数扇区**（nonprimary 合并数 = partial + no_family）

| N | primary | descendant | mixed | nonprimary partial | nonprimary no_family | 合并 nonprimary | unclassifiable |
|---|---:|---:|---:|---:|---:|---:|---:|
| 5 | 54 | 186 | 33 | 13 | 5 | 18 | 1 |
| 6 | 54 | 201 | 65 | 31 | 31 | 62 | 0 |
| 7 | 55 | 187 | 74 | 20 | 55 | 75 | 0 |
| 8 | 56 | 175 | 85 | 20 | 33 | 53 | 0 |
| 9 | 57 | 166 | 85 | 21 | 20 | 41 | 0 |
| 10 | 64 | 173 | 66 | 18 | 15 | 33 | 0 |
| 11 | 64 | 176 | 62 | 14 | 13 | 27 | 0 |
| 12 | 55 | 160 | 40 | 6 | 3 | 9 | 0 |

**R0 半整数扇区（stageB half）**

| N | primary | descendant | mixed | np partial | np no_family | unclassifiable |
|---|---:|---:|---:|---:|---:|---:|
| 5 | 39 | 141 | 49 | 14 | 5 | 3 |
| 6 | 38 | 163 | 79 | 26 | 20 | 4 |
| 7 | 40 | 161 | 71 | 21 | 42 | 4 |
| 8 | 40 | 152 | 76 | 21 | 27 | 3 |
| 9 | 41 | 148 | 72 | 18 | 17 | 3 |
| 10 | 48 | 151 | 61 | 18 | 9 | 3 |
| 11 | 45 | 132 | 43 | 6 | 1 | 3 |
| 12 | 23 | 36 | 9 | 6 | 15 | 2 |

R0 (1,1) 扩窗：N5 primary 30、descendant 82；N6 28、99；N7 28、92。完整表见 SUMMARY.md。

**R1 最终类别（S3/S4 之后，整数扇区）**

| N | primary | primary_resolved | ambiguous conflict | descendant | mixed | np partial | np no_family | unclass. |
|---|---:|---:|---:|---:|---:|---:|---:|---:|
| 5 | 48 | 0 | 6 | 166 | 50 | 13 | 6 | 3 |
| 6 | 53 | 1 | 1 | 191 | 72 | 30 | 34 | 0 |
| 7 | 55 | 0 | 0 | 187 | 74 | 20 | 55 | 0 |
| 8 | 56 | 0 | 2 | 173 | 85 | 20 | 33 | 0 |
| 9 | 57 | 0 | 0 | 166 | 85 | 21 | 20 | 0 |
| 10 | 64 | 0 | 1 | 172 | 66 | 18 | 15 | 0 |
| 11 | 64 | 0 | 0 | 176 | 62 | 14 | 13 | 0 |
| 12 | 53 | 4 | 0 | 155 | 42 | 7 | 3 | 0 |

R1 的 run 步分类与 R0 不同的有：整数 N5、N6、N8、N10、N12，半整数 N5、N6、N7，(1,1) 扩窗 N5、N6。其余 N 相同。见 SUMMARY.md。

## 5. 轨迹和 OPE 曲线

| | R0 | R1 |
|---|---|---|
| 初级算符（Δ ≤ 6.25），N5…N12 | 86, 97, 93, 96, 94, 94, 94, 76 | 相同 |
| 轨迹 | 162 条，其中 74 条覆盖全部 8 个 N（按 nN 计：1:20，2:8，3:7，4:9，5:4，6:15，7:25，8:74） | 相同；S4 判定 clean 143、conflict 15、contains_primary_resolved 4 |
| OPE 曲线 | 709 条（整数精确 412，半整数精确 297） | 709 条 |

## 6. 比较时需要知道的、与 v0.5.1 的已知差别（看数据之前写定）

1. **CG 遇到 C2 不能唯一确定表示时不给值。** C2 = 15 可以是 (4,1) 或 (3,3)，C2 = 20 可以是 (5,0) 或 (4,3)。这时状态记为 `CG_irrep_ambiguous`，该行不发布。共 45 个表项，目标 C2 都是 15 或 20。实际上 SO(4) 扇区本身往往能区分（例如 s0_s0 里 C2 = 20 只能是 (5,0)），但规则冻结时没有用这一点，所以这是一处保守的差别。
2. **带号张量插入的约定：** Q_G 取 +t0 方向。如果生产用的是相反方向，全部带号 T 插入系数（例如 φφT、TTT 的带号值）会整体反号，绝对值不变。
3. **c_l 在三种插入里都用 sqrt((2l+1)!!/l!)。** 如果生产行表对某种插入用了不同的因子，会表现为整条曲线差一个常数因子。
4. 不再有 `ope_rows_half_production.csv`。v0.5.1 的半整数曲线本来也来自 stageB，所以曲线本身不受影响。
5. N12 半整数现在进了分析（KK 源 L0–1、原始窗口 L0–2，来自 7219/7289）；N12 整数用主链 3888→3889。

## 7. SHA

| 文件 | SHA-256 |
|---|---|
| FREEZE.json（最终） | `e11b01994c2589252e421e404c0d9b2c8b1792aee174ad016855dcb28dac4262` |
| outputs/R0/run/MANIFEST.json | `08d1def93cad59ac…`（全文见 FREEZE.json） |
| outputs/R1/run/MANIFEST.json | `bf7e57189d1d8294…` |
| outputs/R1/harden/MANIFEST.json | `4334f31d90defea2…` |
| outputs/R1/resolve/MANIFEST.json | `6482f11f088bb58d…` |
| outputs/SUMMARY.json | `a8afbbe7b3231817…` |
| step1/consistency.csv | `f52dc62a7929949ca0aed19972ce729b4a10ae989b7b4762e524151f8fce7ad4` |
| step2/kappa.json | `e16585759eb59e0838f8d55f40c1f64a7c45ebfcb444ed45c54324501e99f238` |
| inputs/INPUT_MANIFEST.csv | `d8c3145890231d1af019031885dbfb8c2af8e019fdedfca861e8bd7b8cca05fb` |
| step0/V01_COMPARISON.md | `6e2b0e8d4f10e4bfcca965edcd253d803aeaf3471a5fc25a6df5baed1a65d788` |
| step0/unit_tests.log | `8923993d4e246abc2758890582ff8cd45e20fd8f3b47dc348fb8608184ebd54b` |

## 8. 本会话读取了什么（证明没有接触论文内容）

扫描本会话记录得到 session_trace/session_scan.json（原路径 `session_trace/session_scan.json`）（133 次工具调用）。工具结果里与论文相关的关键词命中，全部来自以下几类：计划书正文（讲流程，没有论文数值）、v0.5.1 代码里的防护注释（如“No published table is read”、`X_paper_PD` 列名）、目录名（如 `Nle10_paper_comparison_20261019`、集群 `${CLUSTER_WORK}` 下的目录名，只列了名字）、一条 git 提交信息，以及我自己统计 docs 关键词数量的输出。**没有出现任何论文的谱或 OPE 数值。**

**读过内容的：**
- 计划书 `PURE_BLIND_PLAN.md`、`provenance/RESULT_PROVENANCE.md`、`scripts/prov_local.py`；溯源 CSV 中的 `stage_manifest.csv`（前 30 行）、`export_ckpt_vs_source.csv`、`stageB_ckpt_vs_source.csv`、`cross_file_consistency.csv`、`half_routes.csv`；`hdd_source_sha/N08`（前 3 行，用来看格式）。
- v0.5.1 代码（复制后的纯盲副本）：`blindpd/*.py`、`cluster/*.jl`、`config/*.json`、`tests/*.py`、README、FROZEN 记录。
- `blind_pd_pipeline/config/blind_v1.json`，`CODE_MANIFEST_v0.1.0/0.2.0`（只有哈希），`thresholds.py` 与 v0.1 的 diff（只差一行 docstring），`stageB_imagenorm_20261022/README.md` 前 5 行。
- 审计目录 `DQCP_audit_Nle12_20261101`：`blind/config/blind_audit_v1.json`（只看了路径字段，自由文本字段的内容没有输出），`data/INDEX.md` 前 60 行（各 N 的 g、α、态数和数据目录名，不含分类和 OPE 值）。
- 输入的结构信息：KK meta 的块与 C2 分布（N5、N12），ope_meta 的字段，各 `xy_blocks_raw.csv` 的表头，ope3.toml 中白名单键的出现次数（值没有输出），parity.csv 表头，stageB_meta 的导出器、来源目录和窗口键。
- 集群（只读）：目录列表、`blind_pd_20261021/code` 导出器和 logs、`export_n12.sh`、blind_v9 作业脚本的头部、文件 SHA。

**没有打开的：** `comparison/`（含 `unblind.py`）、`analysis/*.md`、两套 v0.5.1/v0.3.5 的 `docs/*.md`（只统计了关键词个数，没有读内容）、台账及 `provenance/ledger_jobs_*.csv`、`cluster_history*.txt`、`DQCP_vstmixing`、任何 `raw/`、旧 `results/`/`runs/`（只对其中 `.py` 文件算过哈希，用来找 v0.1 代码，没有打开）、`ope3_named.csv`、`per_N_rows.csv`、blind_v9 结果、其他会话记录。

**需要如实说明的一点：** 这个会话启动时，系统自动注入了用户的记忆索引（MEMORY.md 的一行摘要列表，不是我主动打开的）。其中有几条旧结果的摘要数字：N12 φφJ 初步 λ_iso = 1.0781239；T4 的 OPE 初值 1.85、1.70、1.17；N12 盲 KK v3 的“中央 60 维 = 47 robust + 13 分散”、“T≈3”。这些是项目自己以前的计算结果，不是论文数值，也不是本次的分类或曲线；本会话的规则在看到任何数据之前就已冻结，没有用到它们。记忆文件本身没有打开。

## 9. 仍然不能保证的（沿用计划书第 7 节）

- 规则设计者不是盲的：v0.1 之后的判定代码改动发生在首次解盲之后，而 v0.1 的 spectrum/run 代码已经不存在，无法退回（见 V01_COMPARISON.md）。对外应写“流程盲”。
- 定标 g 的来源有两处没有查实（N10 起点、N11 的 `paper_stress` 模式），本次没有读带论文列的文件去查。
- N7–N11 半整数窗口字段没有独立重导（选项 A）；这些字段的 SHA 已对上 NAS 清单，并在分析中被 SSD 重导的 KK 边、原始窗口边和整数副本宇称独立核对。
- 本次代码改动（so5cg、数据来源）由本会话写，还没有经过第二方审查。

**到这里停止。与 blind_v9 的比较由用户另行安排。**
