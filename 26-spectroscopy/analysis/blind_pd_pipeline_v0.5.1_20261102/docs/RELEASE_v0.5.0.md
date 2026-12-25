# blind_pd_pipeline v0.5.0：正式冻结版本（2026-10-25）

**决定**（用户，2026-10-25）：正式分类改用 v0.4.1 加 descendant_span_v1 选项 B 的结果；gate090（v0.3.5）只作为对照报告。规则沿用已冻结的 v1，不另立 v2。只靠 S3(b) 判回 primary 的能级保留单独的 `primary_resolved` 标签，在表格和附录中单独标出，不与干净的 primary 合并。

**性质**：这是冻结后的方法修订，不是严格独立的盲分析。原因是部分论文标签此前已被看到（见交接文档第 1 节）。

## 1. 内容
| 部分 | 说明 |
|---|---|
| `blindpd/` | v0.5.0-dev 的代码，加上新增的正式入口 `blindpd/formal.py`。除版本号外，与 v0.5.0-dev 相同 |
| `config/blind_v7.json` | 正式 config：gate090 的全部字段，加上 `descendant_span`（选项 B，规则 sha `d544f9b9…`，指向本目录内的规则副本） |
| `config/descendant_span_v1.json` | 冻结规则的副本，sha 与 v0.4.1 分支 `FROZEN_RULES.sha256` 中登记的一致 |
| `config/harden_v1.json` | 强化层规则（未改动）。正式入口会自动填入基线路径 |
| `tests/` | `test_units`、`test_harden`、`test_fixes_v041`、`test_descspan`、`test_regression_kk` |
| `tools/ds_dryrun_report.py` | 干跑报告工具（不属于正式流程） |
| `docs/` | 规则、提案、v0.4.1 和 v0.5.0-dev 的改动说明、干跑报告，以及本文 |
| `CODE_MANIFEST_v0.5.0.sha256`、`FROZEN_CODE_v0.5.0.json` | 代码清单与冻结记录 |

## 2. 正式运行
```
cd <本目录>
<冻结 venv>\python.exe -X utf8 -B tests\test_descspan.py           # 以及其他测试
<冻结 venv>\python.exe -X utf8 -B tests\test_regression_kk.py <config>
<冻结 venv>\python.exe -X utf8 -B -m blindpd.formal <config> <新的空输出目录>
```
- 冻结 venv 的路径是 `E:\CodeXFiles\fuzzy sphere计算事务\N12_blind_dual_gate_20261025\.venv\Scripts\python.exe`（Python 3.10.12 / numpy 2.2.6 / pandas 2.3.3）。必须加 `-X utf8`，cwd 必须是本目录。
- 输出分三部分：`run/`、`harden/`、`resolve/`，另有 `harden_config.json`。最终分类在 `resolve/S4_levels_final.csv`；投影 primary 的身份在 `resolve/S3_modes_resolved.csv`；轨迹在 `resolve/S4_tracks_identity.csv`；OPE 发布资格看 `resolve/S4_ope_rows_identity.csv` 中的 `publishable_ds` 列。
- `formal` 只接受选项 B 的 config。
- 正式输出请写到本目录以外的新目录，本目录只放代码。
- N12 换成 3889 的正式数据后，需要另建 config（例如 blind_v8），其余字段沿用 blind_v7；**代码不改**。

## 2b. 冻结前的验证（冻结环境）
- 测试全部通过：`test_units`、`test_harden`、`test_fixes_v041`、`test_descspan`，以及 `test_regression_kk`（blind_v7 config）。
- 用 `blindpd.formal` 在 blind_v7 上运行，输出在 `results/verify_formal_blind_v7/`，这是验证运行，不是正式运行。与 v0.5.0-dev 的干跑 B 逐字节比对：
  - `run/` 23 个文件，只有 `MANIFEST.json` 不同；
  - `harden/` 19 个文件，只有 `MANIFEST.json` 和 `SUMMARY.json` 不同，后者只差 `harden_version` 和 `baseline_run` 两个字段；
  - `resolve/` 7 个文件，只有 `MANIFEST.json` 不同。

## 3. 已知限制（沿用，未在本版处理）
- 只靠 S3(b) 判回的 `primary_resolved` 共 3 个能级，原因见干跑报告第 4 节。
- 4 个 N5 能级仍待定。
- stageB 扇区不做 S3，有 10 个能级保持待定。
- 敏感性扫描只统计 P↔D 直接翻转，冲突类会掩盖翻转。
- 复查报告第四节列出的参数接口风险仍在：`L_max`、`null_singular_value`、`bin_width_log10` 没有接入 config；harden 没有在运行结束时复核基线 config 的 sha 和输入。
- 冻结环境是 Windows 构建，不能声称与历史 Linux 运行逐字节等价。

## 4. 冻结后的规矩
- 本目录的代码和 config 设为只读。任何修改都必须另立新版本目录，并写明理由，同时在旧 config 上做回归。
- 正式运行和发布只由一个会话负责，由用户指定。
