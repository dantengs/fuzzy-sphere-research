# v0.5.1：开源前整理（2026-11-02）

依据：`E:\CCFiles\fuzzy sphere\DQCP\rules_audit_blindpd_v050_20261102.md` 第 3 节。**判定规则、阈值、配置都没有改**，只改了下面 5 处写法。v0.5.0 目录保持只读、不动。

## 改动

| # | 位置 | 改动 | 理由 |
|---|---|---|---|
| 1 | `blindpd/run.py` 诊断锚点 | φ、T 原来取“Δ 最接近 0.6、1.45 的 primary”，改为该扇区 Δ 最低的 primary。J、stress 仍在定标条件 Δ = 2、3 处取 | 代码里不出现任何预期的 Δ 值 |
| 2 | `blindpd/run.py` 插入算符的选取 | 去掉对宇称的预设（原来是 φ 取 P = −1，S、T 取 P = +1），改为只按量子数取该通道最低的态；所选态的宇称作为测量结果记录在 gates 的 `insertion_tracks` 里 | 不预设宇称 |
| 3 | `blindpd/unblind.py` → `comparison/unblind.py` | 与论文对照的脚本移出分析包，运行方式改为 `python -m comparison.unblind …` | 分析包里不含任何论文数值 |
| 4 | `blindpd/normalization.py` | 去掉 4 个 `paper_f_*` 换算因子，移到 `comparison/unblind.py` 的 `PAPER_CONVENTION_FACTORS` | 同上 |
| 5 | 措辞 | docstring 里的 “pre-registered”“blind to any published table” 改为如实描述；`run/MANIFEST.json` 的字段 `blind: true` 改为 `reads_published_tables: false`；版本号改为 0.5.1 | 不作“盲”“预注册”的声明 |

## 回归（冻结环境 Python 3.10.12 / numpy 2.2.6 / pandas 2.3.3，`-X utf8 -B`）

- **单元测试：** `test_units`、`test_harden`、`test_fixes_v041`、`test_descspan` 全部通过。`test_regression_kk`（`blind_audit_v1` 配置）通过：K² 相对差 ≤ 4.9e-15，守护 ID 零错配。
- **正式流程：** `blindpd.formal` 用**原配置** `blind_audit_v1.json` 重跑，输出到 `DQCP_audit_Nle12_20261101/blind/results/gate090_v051`，与正式结果 `gate090`（v0.5.0）逐文件比对：50 个文件中 **44 个逐字节相同**，其中包括全部分类、轨迹、OPE 行与曲线，以及 `gates.json`。
- **不同的 6 个文件，都是预期中的：**
  - `run/MANIFEST.json`：版本号、代码哈希、时间、输出哈希，以及 `blind` 字段改名；
  - `run/convention_factors.csv`：少了 4 行 `paper_f_*`；
  - `harden/MANIFEST.json`、`harden/SUMMARY.json`：版本号、路径、哈希；
  - `harden_config.json`：路径和清单文件名；
  - `resolve/MANIFEST.json`：路径和哈希。
- **第 1、2 两处改动的效果：** `gates.json` 逐字节相同，说明按最低态选出的 φ、T、S，以及新的诊断锚点，与原来按近似值和预设宇称选出的完全一致。
