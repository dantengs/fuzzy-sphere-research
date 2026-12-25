# v0.3.5 开发运行（2026-10-25）——不是正式结果

环境：本机 Python 3.14.6 / numpy 2.4.6 / pandas 3.1.0（冻结环境是 3.10.12 / 2.2.6 / 2.3.3）。说明见 `docs/CHANGES_v0.3.5.md`。

| 目录 | 代码 | 配置 | 用途 |
|---|---|---|---|
| `v034code_v5cfg` | v0.3.4（weight_gate snapshot，已按 CODE_MANIFEST_v0.3.4 核对） | blind_v5 | 同环境基线 |
| `v035code_v5cfg` | v0.3.5 | blind_v5 | 回归：与基线比较 |
| `v035code_v6cfg` | v0.3.5 | blind_v6（N5–12） | N12 初步盲分析 |
| `INVALID_v034label_ran_live_v035_code` | 实际为 v0.3.5（`python -m` 从 cwd 导入了 live 代码） | blind_v5 | 作废，仅留作记录 |

运行脚本保存在会话 scratchpad（`dev_runs.ps1`）；v0.3.4 基线是用 cwd = 代码目录重跑的。本目录中没有解盲输出。
