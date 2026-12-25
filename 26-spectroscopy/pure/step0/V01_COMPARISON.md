# 步骤 0：v0.1 判定逻辑与现行代码的比对（2026-11-12）

v0.1.0 的代码清单在 `blind_pd_pipeline/CODE_MANIFEST_v0.1.0.sha256`。按其中的 SHA 在整个 E: 盘按文件哈希检索，并查了 `fuzzy sphere计算优化` 的 git 历史（该目录从未纳入 git）。旧 `results/` 只比对了文件哈希，没有打开任何文件。

| 文件 | v0.1.0 SHA | v0.6.0 | 比对结果 |
|---|---|---|---|
| `blindpd/kk.py`（KK、κ 的定义、主子空间） | 216f5034… | 216f5034… | **逐字节相同** |
| `blindpd/so5.py`（表示命名） | dfb71b48… | dfb71b48… | **逐字节相同** |
| `blindpd/thresholds.py`（κ 谷值规则） | 45dc2159… | f27c8c02… | 只有第 1 行 docstring 不同；**κ 规则相同** |
| `config/blind_v1.json` 的配置值 | ca81869e…（10-21 15:51） | `config/R0.json` | Δ≤6.25、L≤4、κ 规则（N6–10 池、范围、0.25 宽）、门槛 0.90、家族 7 级/余量 0.5、零奇异值 0.3、跟踪 0.3/0.05、副本容差 0.02 **全部相同**；N 扩到 5–12，拟合窗口按原规则机械延伸 |
| `blindpd/spectrum.py`（原始能级分类） | ca754fc1… | f193ecc7… | **v0.1 文件已不存在**，无法逐行比对 |
| `blindpd/run.py`、`io.py`、`ope.py`、`fits.py`、`tracking.py` | 见清单 | 已改 | **v0.1 文件已不存在** |

## 能退回的已退回（R0）

- 不用 descendant_span_v1（v0.5.0-dev），不跑 harden_v1（v0.4.0），不跑 S3/S4 resolve：`config/R0.json` 不含 `descendant_span`，入口是 `blindpd.run`。代码注释写明不给 `descendant_span` 时分类与 v0.4.1 完全相同。
- 不用 0.85 门槛。
- v0.2 拆分的两类 nonprimary 在汇总中同时给出合并计数（`integer_levels_nonprimary_merged`）。

## 不能退回的，如实标注

v0.1 的 `spectrum.py`、`run.py`、`tracking.py`、`fits.py`、`io.py` 已经不存在，所以 v0.1→v0.4.1 之间判定代码的改动无法逐项核对，也无法退回。从现行代码的版本注释能看到的 v0.1 之后的改动：

- v0.2：nonprimary 拆成 `partial_family_coverage` / `no_family_coverage`（计划书提到；R0 汇总另给合并数）。
- v0.3.x：stageB 扇区（半整数、(1,1) 扩窗）；输入哈希校验（A5）；代表副本取整行（A6）；稳定排序（v0.3.5）；目标窗作为 KK 源（v0.3.5，N12 用）；截断界（A1、v0.3.3）。
- v0.4.1：跟踪歧义判定改为完整的替代指派（review R6）；截断界的修正（R3、R4）。

这些是在首次解盲之后加入的。R0 因此是“配置值与 v0.1 相同、κ 与 KK 代码与 v0.1 相同、去掉了 v0.4.0 之后新增的判据层”，而不是“v0.1 代码重跑”。
