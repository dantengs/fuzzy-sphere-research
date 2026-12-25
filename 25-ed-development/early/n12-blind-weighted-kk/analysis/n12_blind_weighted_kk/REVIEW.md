# 第三方复核入口

本目录位于分支 `codex/n12-blind-weighted-kk`。分析使用已导出的 N=12 整数主链 KK 矩阵，在本机完成。

| 入口 | 用途 | 对应结果 |
|---|---|---|
| `run.py` | 按冻结规则比较硬切、能差加权和上侧去尾加权 | `results/states.csv`、`modes.csv`、`sectors.csv`、`receipt.json` |
| `diagnose_transitions.py` | 固定原始应力张量能级为 3，检查三个敏感 primary 的逐跃迁贡献和剔除结果 | `results/stress_anchored_transitions.json` |
| `review_mixed_descendants.py` | 复现 14 个旧混合态的 D 家族复核，比较完整加权、仅向上加权和原硬切升算符 | `results/mixed_descendant_review.csv` 及同名校验记录 |
| `review_mixed_descendants.py --all-covered` | 用相同规则比较全部 110 个有共同覆盖的态，保留原分类及各加权变体的 P/D 结果 | `results/covered_pd_review.csv` 及同名校验记录 |

盲分析的输入与代码见 `freeze_v2.json`。首份冻结及等能带预检代码保存在 `audit/preflight/`。两版差异见 `protocol.md`。重建 14 个混合态家族是冻结后的对照，使用旧标签选取对象，并先回放核验其原 P/D 权重。

## 本机复跑

在本目录运行以下 PowerShell 命令。已验证环境为 NumPy 2.2.6、pandas 2.3.3。下列输出写入新建的临时目录。

```powershell
$base = 'X:/research/fuzzy sphere计算事务'
$old = Join-Path $base 'N12_latest_blind_20261028'
$py = Join-Path $base 'N12_blind_dual_gate_20261025/.venv/Scripts/python.exe'
$inputs = Join-Path $old 'inputs'
$review = Join-Path ([IO.Path]::GetTempPath()) ('n12-review-' + [guid]::NewGuid())
New-Item -ItemType Directory -Path $review | Out-Null
$env:OPENBLAS_NUM_THREADS = '1'
& $py -X utf8 -B run.py run $inputs --lock freeze_v2.json --output "$review/weighted"
& $py -X utf8 -B diagnose_transitions.py $inputs "$review/transitions.json"
& $py -X utf8 -B review_mixed_descendants.py $old "$review/mixed_descendant_review.csv"
& $py -X utf8 -B review_mixed_descendants.py $old "$review/covered_pd_review.csv" --all-covered
```

第三方若在另一台机器复跑，保留原始冻结文件，先按其中的相对路径核对输入 SHA-256，再在**复核副本**上把冻结文件的 `source` 字段改为实际的输入绝对路径。迁移后的冻结文件哈希会随路径变化。比对数值表和输入哈希时使用原始冻结记录。盲复核入口只需 `inputs/kk/N12` 和 `inputs/physics/N12/parity.csv`。混合态家族复核还会读原分析的冻结代码、规则、阈值和旧逐态分类。

## 原 N=12 盲分析目录

位置为 `X:/research/fuzzy sphere计算事务/N12_latest_blind_20261028`。本目录的代码沿用该目录的矩阵导出和基底约定。

- `analyse.py` 是原盲分析入口，`source_snapshot/blindpd/` 保存运行时的核心实现。
- `config/gate090.json`、`threshold_from_raw.json` 和 `source_snapshot/config/` 记录原判据。
- `results/gate090/levels_reviewed.csv` 是原最终分类，`results/gate090/resolve/S3_raw_copies_resolved.csv` 是对应的逐态权重。
- `PREANALYSIS_PLAN.json`、`ANALYSIS_FREEZE.json`、`VERIFICATION.json` 和 `DELIVERY_MANIFEST.json` 记录冻结、验收及文件清单。
