# 其他 Zhou/DQCP 工作分支

这些分支主要按任务/算符/来源命名，不是新增的正式编号版本。下表记录本地选取的tip；用途根据分支工作范围归类，不能仅据名称推断全部任务完成。正式主线与实验版本见总索引。

| 分支 | 用途/范围 | 本地tip | tip提交说明 |
|---|---|---|---|
| `codex/zhou-g-scan` | 固定N的耦合扫描、缓存点及跨计划复用 | `a4f75dd` | Reuse verified SO5 g points across scan plans |
| `codex/zhou-l3` | L3谱/目标窗计算；用于保护L2下降通道 | `4eda7aa` | Close C2 14 KK L2 target window with one block |
| `codex/zhou-kk-pilot-audit` | KK试算的独立证据/数组复核 | `fc30d03` | Audit N10 KK pilot against September Fock projection |
| `codex/n11-complete-kk-ope` | 完整保存源窗的N11 KK、身份和高阶φφ工作流 | `3d594c8` | Preserve exact deployment bytes and complete reproducibility sources |
| `codex/n11-phase-memory` | 分阶段驻留/内存策略研究 | `ec4b55a` | Mark original N11 tiled timing as source-confounded |
| `codex/n11-phi-ope` | N11 φ插入的OPE工作 | `c469f4b` | Record N11 SO5 paper OPE channels and checked half sectors |
| `codex/n11-singlet-insertion` | N11 singlet插入，与Γ插入区别处理 | `b4e3556` | Document same-phase N10 N11 singlet comparison |
| `codex/n10-ope-all-channels` | N10指定插入/通道的OPE连接 | `b137ee3` | Complete N10 half-integer SO5 phi phi J channel |
| `codex/n10-singlet-insertion` | N10 singlet插入 | `082eb3d` | Record observed N10 singlet tensor cross comparison |
| `codex/n12-resource-preflight` | N12资源与空间预检，不能当作完整求谱 | `97ffe09` | Record N12 segment and compatibility receipts |
| `codex/n12-original-capacity-audit` | 原实现大空间资源容量审查 | `77ab8c2` | Document original N12 EPYC capacity guard failure |
| `codex/zhou-n10-epyc` | N10 EPYC源谱执行配置 | `c827638` | Keep N10 EPYC Slurm stdout and solver diagnostics |
| `codex/zhou-n10-resume` | N10检查点续算 | `fa60d45` | Record SO5 runner stage timings and RSS during checkpointed runs |
| `codex/zhou-n11-epyc` | N11 EPYC源谱执行配置 | `a77e0f8` | Archive N11 failed preflight and successful Slurm text logs |
| `codex/zhou-n11-start` | N11初始执行配置与来源 | `d976902` | Recover N11 overlap check within one affine basis |
| `codex/zhou-n11-full-density-atlas` | N11 Γ密度插入矩阵目录，非所有OPE插入 | `78e000d` | Preserve and audit both N11 atlas output formats |
| `codex/zhou-n10-tensor-ope` | N10内部张量插入 | `734e429` | Add validated Zhou N10 tensor OPE pilot and phase receipts |
| `codex/so5-spectrum-extrapolation-20260925` | 跨N谱的可比态与有限尺寸分析 | `aca1e06` | Audit SO5 DQCP spectrum extrapolation through N11 |
| `codex/ope-extrapolation-20260925` | 跨N OPE的归一化与外推分析 | `6ce7cf6` | Audit SO5 DQCP OPE finite-size extrapolations |
| `codex/zhou-v003-report` | 冻结源谱的报告与证据整理 | `2778579` | Compare N10 and N11 DQCP spectral and OPE extrapolations |

一个分支可能包含旧基线目录、多个profile与后续证据提交。数据归属应使用实际run/producer清单；不能用分支tip代替已经运行的提交。尤其g扫描、Γ密度、singlet和tensor插入分别有不同的算符与归一化来源。

本次介绍没有给这些任务分支臆造新的版本号。要建立独立release，需先选定代码、依赖、输入与验收范围，再单独固定标签。

[总索引](README.md) · [物理与验收](PHYSICS_AND_VALIDATION.md)
