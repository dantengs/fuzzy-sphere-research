# 你本人要做的事（按顺序）

## 0. 准备（不涉及任何角色会话）
1. 按 `SETUP.md` 建 BlindVerify 发行版，为每个角色建目录和 settings.json。
2. 通读 `PROTOCOL.md`，确认后算 sha256，作为登记表 `registry.tsv` 的第一行。
3. 写 **模型定义摘录** `model_definition_excerpt.md`，要求如下：
   - **只逐字摘录文献中给出定义的段落：** 模型（费米子、味道数、最低朗道能级、填充）、相互作用项与可调耦合、对称性及其作用、量子数、粒子–空穴或宇称的定义、有限 N 共形生成元近似和三点系数的定义方法、耦合常数的确定判据（按生产时实际使用的定义写）。
   - **不摘：** 任何表格、图和图注、数值、结果段落、讨论段落，以及“我们发现”之类的句子。
   - 每段注明出自哪一节，方便核对是否逐字。
   - 不要加你自己的解释或提示。
4. 准备给 S0 的 `code_raw/`。每份代码树都要去掉 `.git`，子目录名就用版本名：

| 子目录名 | 来源 | 说明 |
|---|---|---|
| `Tcc_v0.2.7` | 集群 `Tcc_v0.0.1_20261011/code_v027/v027/Tcc_v0.0.1` | 生产主程序 |
| `Tcc_v0.2.8` | 本机工作树标签 `Tcc_v0.2.8`（commit 3e2eba2），用 `git archive` 导出 | 修复版 |
| `Tcc_v0.2.3_ope3`、`Tcc_v0.2.4_parity`、`Tcc_v0.2.6` | 集群 `code_v023`、`code_v024`、`code_v026` | 部分 N 的 ope3、宇称和交叉块用过 |
| `Tcc_v0.1.16` | 集群 `code_v0116` | 部分 N 的段基底生成者 |
| `Zhou_v0.0.3_freeze`、`Zhou_v0.0.5` | 本机对应工作树（`git archive`） | 段基底和耦合常数的上游 |
| `XY_v1` | 本机 `analysis/xy_missing_submit_20261017/code/`，再加集群上的 `xy_half_resume.jl` 和 rawtarget 两版脚本 | 半整数扇区补算和 fullQ |
| `N12_kk_helpers` | 集群 `review/kkhelper_20261021/` 下的三个 helper | N12 补边 |
| `XY_Lean_v2.0.0` | 集群 `Tcc_XY_Lean_20261028/code` | N12 半整数低 L（作业仍在运行） |
| `exporters` | 生成盲分析输入的导出脚本（只要脚本，不要输出） | 外围 |

   **不要放进去：** 盲分析代码 `blindpd`、任何报告、交接文档、台账、结果目录。
5. 把 `cluster_layout.md`、`cluster_access.md`（本目录有草稿）补全路径。它们和所有提示词一起交给 S0 扫描。

## 1. S0
- `inputs/`：`code_raw/`、`model_definition_excerpt.md`、`prompts_to_scan/`（本目录 `prompts/` 下 S1–S8 各文件、`cluster_layout.md`、`cluster_access.md`、`FAQ.md`）。
- 粘贴 `prompts/S0_sanitize_and_scan.md`。
- 按 `LEAK_SCAN.md` 修改被标出的文件，必要时再扫一轮。全部通过后，登记所有交付物的哈希。之后不再使用 S0 会话。

## 2. S1（S0 完成后）
- `inputs/`：`model_definition_excerpt.md`、`data_schema.md`。
- 粘贴 `prompts/S1_spec.md`。冻结后登记。

## 3. S2、S3、S4、S5（S1 冻结后，可并行）
- **S2**：`code_sanitized/` + `SPEC.md`。答案包 `answer_key.tar` 移到 Windows 侧保管，不放进任何角色目录。
- **S3**：`code_sanitized/` + `BEHAVIOR_NOTE.md` + `SPEC.md` + `CRITERIA.md` + S2 的 `variants/`。S3 冻结后，你用答案包核对检出率（只数命中），登记结果。
- **S4**：`SPEC.md`、`CRITERIA.md`、`data_schema.md`。它先交 `DESIGN.md`，你只就资源和时间答复。
- **S5**：`DATA_RULES.md`、`CRITERIA.md`、`cluster_layout.md`。
  - 它写好元数据脚本后，你先检查脚本只读白名单内的文件，再到集群上运行，把输出交回它的 `inputs/`。

## 4. 解压与 S6（等备份 BK-1102 结束之后）
1. 确认 NAS 上 `ssd_cleanup_20261102/BACKUP_COMPLETE` 已出现，查看 SSD 剩余空间。
2. 在暂存目录部署脱敏后的 v0.2.8（由 S6 完成）。
3. **S6**：`inputs/` 放入 `code_sanitized_v028/`（S0 产出中对应的子树）、`CRITERIA.md`、S4 的 `checker/`、S5 的三份清单和 `EXTRACT_ORDER.md`、`cluster_access.md`。
4. 按 `EXTRACT_ORDER.md` 一次解压一个 N（运行 S5 的 `extract_N<NN>.sh`）→ 通知 S6 → S6 报告 → 运行 `cleanup_N<NN>.sh` → 下一个 N。任何一个 N 不通过就停下。

## 5. 盲判定与解盲
- 按 `prompts/S7_blind_run.md` 运行盲判定程序，冻结结果。
- 按 `prompts/S8_unblind.md` 做解盲对照。

## 全程注意
- 只回答流程问题；物理问题写进 `FAQ.md`，先经 S0 扫描再转交。如果 S0 已经结束，就新开一个只做扫描的会话，粘贴 S0 提示词里的任务 3。
- 每次放入或取出文件都在登记表里记一行。
