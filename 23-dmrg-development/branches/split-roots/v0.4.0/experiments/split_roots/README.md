# 真空与 S 两态试验

本目录归属 `feature/split-roots`。基线为独立仓库主线 `5cebf653389240666e36616aeaaa58fc7f540c24`。原分支末提交 `223697b1d365aee14da68c832fd97d5610e08b81` 的导入副本为 `21060b05ecf58fd194a2d88985425a021341b7ae`，目录树 `09a77b749119f8d8797c4d40bb16ccb7deaa3089`。这些编号只供追溯。复核和组装都直接读本次提交中的文件，不用旧仓库、迁移引用、集群工作目录或波函数。

## 结论与使用范围

真空和标量 S 在同一量子数扇区。按能量从低到高同时优化二者称为双根。下列三项分别有独立对照，时间节省不能相乘。

| 实验 | 实现 | N=10 历史对照和取舍 |
|---|---|---|
| 保留双根，复用环境 | [八个模块](pair/overlay)复用推进侧物理方块、方向、来态子空间、系数与算符路径。沿用原求解器和 [Views](pair/env_reuse/views.py) 批处理 | 44567 冷启动往返 86.323 → 53.707 秒，两扫峰值 2046.7 → 1905.2 MiB。44571 将缓存从 32 提至 96 MiB 时 53.935 → 51.881 秒，峰值增加 36.4 MiB。可优先在新点验证。仅计两扫 |
| 先真空再 S | [Exclusion](split/spin_dmrg/exclusion.py) 将真空依次投影到各切口。先完成真空整链求解，S 依赖其反向终态 | 44646 整程 436.983 → 489.991 秒。峰值有所下降。能量与斜率最大偏差分别约 2.0×10⁻⁵、2.1×10⁻⁴。精度不匹配，淘汰为默认加速方案 |
| 每个切口求两次单根 | [两次局部求解](split/spin_dmrg/exclusion.py) 顺序使用同一环境，第二次去真空，再共用截断 | 44658 整程 447.004 → 422.212 秒。能量、斜率、角动量平方均吻合，两作业在同一节点[交叠 816 秒](../../results_cluster/split_roots/resources.csv)，双根固定先跑。N=6、8 反而更慢，不能将一次差异归因于算法 |

[单根物理判据与核时](../../docs/真空与S单根对照.md)包含未通过的 N=6 六扫和 44697 末态重叠检查。[双环境共用](../../docs/双环境共用.md)、[方向与预扩充](../../docs/局部方向与预扩充复用.md)、[双根新点](../../docs/双根定标环境优化.md)分别说明增量。生产主程序、联合约化、J 和 T 均未替换。此分支没有新增物理测算或精确对角化。

## 从独立仓库根目录复核

Python 3.9 以上，只用标准库。此命令不运行任何求解器或作业脚本。

~~~bash
python -I -S -B v0.4.0/experiments/split_roots/verify.py
~~~

- [收据目录](receipts.sha256)列出 18 份主清单和两份补充清单，合计 1281 份记录。包括失败的 44274 与取消的 44342。收据的路径与字节保持原样。原生库、态张量及原始 tar 包只保留摘要。
- [阶段记录](history/stages.tsv)列出 17 组原始输入及相应源码匹配的迁移版本。若多个提交包含相同源码，记录最早匹配者。范围为原始清单中的 spin_dmrg、tools/env_reuse、tools/env_profile 和 tools/split_roots，合计 399 条。并非整机软件清单。共用文件从本仓库取，历史差异保留为只读文本及 30 个早期源文件版本（原附件 variants.tar.gz）。核对压缩包时只读取内容，不解包或执行。
- [双根对照](../../results_cluster/env_reuse/README.md)和[单根对照](../../results_cluster/split_roots/README.md)共七张 CSV 从原始记录重建，按 LF 换行逐字节比对。[环境分项](../../results_cluster/env_profile/README.md)原先没有 CSV，另用本次离线重建的 22 行表做回归检查。旧 ED 误差列只读取已有数值。波函数重叠来自作业 44697，离线只核对摘要与读数。

## 单独组装

[package.py](package.py) 只向本目录下的全新 `.local/<名称>` 写入。目标已存在就拒绝。以下命令不启动计算。

~~~bash
python -I -S -B v0.4.0/experiments/split_roots/package.py pair pair-check
python -I -S -B v0.4.0/experiments/split_roots/package.py s1 independent
python -I -S -B v0.4.0/experiments/split_roots/package.py s2 per-cut
~~~

1. **pair** 严格按 bundle.sha256（原附件 bundle.sha256） 重建 12 个文件和这份清单。清单 SHA-256 为 `e47f6834726968355852053fbcecc3494485d43e5b07c572b0f72f945738b5ac`。只供新双根进程显式加载。原程序提供模型、检查点、Davidson、尺寸许可和动态库。参照[历史接入条件](../../results_cluster/env_profile/README.md)，不得把本目录或 split 子树加到生产模块查找路径。原版 fusion 若沿用 fsdmrg.ed 的局部费米符号辅助函数，须区分导入辅助函数和运行精确对角化。离线复核不导入两者。
2. **s1 与 s2** 先按原始输入逐项检查，再拼装隔离目录。s1 复现早期独立求解代码，s2 增加每切口顺序求解。默认只导出源文件，缺少的两个库单列在 `missing-native.sha256`。若在相同 Linux 环境另行组装，可为命令附加 `--native <已核验缓存目录>`，其内容必须匹配 [N=6 缓存清单](../../../../../main/qa/n6/cache.sha256) 的四项源文件与两个库。旧作业脚本、附带站点路径的准备脚本及绑定历史作业号的重叠检查只保留文本，不写入运行目录。导出的 inputs.sha256 仅针对实际写入的计算依赖和来源标识，原清单仍在 s1（原附件 inputs.sha256）、s2（原附件 inputs.sha256）、s3（原附件 inputs.sha256）。
3. **数值边界**。试验 [trial.py](split/tools/split_roots/trial.py) 仅提供 N=4、6、8、10，s2 的 DQCP_COMPONENT 取 separate、local 或 both。需沿用已分配的物理核、pin.py、单线程 BLAS、block2 以及历史日程。单根模型使用布尔 single，与 J、T 采用边界标签的接口不兼容。任何新路线仍需先 N=6，再 N=8、10 逐级验证和同精度计时。本次离线复核不能替代主线合并前后两次 N=6 实算。
