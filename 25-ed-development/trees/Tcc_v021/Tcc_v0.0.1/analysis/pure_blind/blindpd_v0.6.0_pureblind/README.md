# blind_pd_pipeline v0.6.0（纯盲版，2026-11-12）

以 v0.5.1（`blind_pd_pipeline_v0.5.1_20261102`）为底本复制修改；`comparison/`、`docs/`、`tools/` 未复制（未打开）。

与 v0.5.1 的差别（只改数据来源，不改判据）：

| 项 | v0.5.1 | v0.6.0 |
|---|---|---|
| CG | 生产行表 `per_N_rows.csv` | `blindpd/so5cg.py`：SO(5) ⊃ SO(4) 群论数值重算（多项式模型构造表示，张量积 Casimir 分解） |
| 自旋因子 c_l | 生产行表 | 公式 c_l = sqrt((2l+1)!!/l!)（与 `normalization.convention_factors` 同） |
| Z（φ、T、S） | 生产行表，N11/N12 读 ope3.toml | 各 N 的 `ope3.toml`（只留白名单字段） |
| 整数扇区回归行 | 生产行表（N11、N12 读 fullQ `xy_blocks_raw.csv`） | 每个 N 都读自己的 fullQ `xy_blocks_raw.csv`（`ope_fullq_rows`） |
| 半整数“生产值”路线（`ope_rows_half_production.csv`） | 有（曲线实际用 stageB） | 删除；半整数只走 stageB 精确重缩并 |
| `blindpd/ope.py` | 行表读取与能量匹配 | 删除 |
| `normalization.py` 指向解盲路径的注释 | 有 | 删除 |

张量插入符号约定（看数据之前写定）：生产的 Q_G 取 +t0 = (5 e5e5 − 1)/√20 方向；反过来只会让全部带号张量插入系数整体变号。

入口（cwd 为本目录）：
- R0（主结果）：`python -X utf8 -B -m blindpd.run ../config/R0.json ../outputs/R0/run`
- R1（对照，解盲后修订的规则）：`python -X utf8 -B -m blindpd.formal ../config/R1.json ../outputs/R1`

测试（只用合成数据）：`tests/test_so5cg.py`、`test_units.py`、`test_fixes_v041.py`、`test_harden.py`、`test_descspan.py`。`test_regression_kk.py` 读真实数据，冻结前不运行。
