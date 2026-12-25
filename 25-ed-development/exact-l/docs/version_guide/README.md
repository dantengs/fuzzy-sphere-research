# Tcc 与 Zhou/DQCP 版本介绍总索引

共整理 **32 份独立介绍**，覆盖 Tcc 初始阶段及全部16个 v0.1.x 标签、Zhou v0.0.1–v0.0.5、三份 zw 归档和相邻优化/后端分支。编写日期：2026-10-12。范围按本次请求确认；不含 O5、alpha、beta、独立 Ising 等其他系列。

每篇说明版本用途、算法与接口改动、验证/性能证据、适用范围、已知限制和源码身份。版本介绍根据Git快照与已有数值回执撰写；本次没有重跑所有历史版本，也没有移动标签或修改物理源码。

当前 Tcc 开发分支名仍是 `Tcc_v0.0.1`，实际已推进到 **`Tcc_v0.1.15`**，标签提交 `6e2f75ef925f948d89c66496611316958bf7da47`。Zhou严格源谱冻结标签为 **`Zhou_v0.0.3-freeze`**，提交 `541543104f00677adcaebbd1adfd61806df92130`。`zw_v0.0.x` 是历史归档命名，不能与 Zhou 主线编号混为同一演进序列。

## 阅读入口

- [共同物理、覆盖和验收约定](PHYSICS_AND_VALIDATION.md)。
- [选择版本与当前接口示例](QUICKSTART.md)。
- [实测性能、收益与限制](PERFORMANCE_EVIDENCE.md)。
- [其他 DQCP 工作分支的用途与快照](RELATED_BRANCHES.md)。

## 主线关系

zw归档记录早期sparse/ARPACK复现。Zhou主线从上游SO3lver基准和初始DQCP接入，经过ownership/worker修正，到v0.0.3纠正Casimir并冻结源谱，再到v0.0.4/5调优与作用优化。Tcc在接受的Zhou v0.0.5物理内核及N11调度工作基础上，发展统一段算符库和v0.1.x流程。KK/OPE后端、PH和若干实验有独立身份，不是编号升高就自动合并。

## Tcc 全部编号版本

| 版本/分支 | 介绍 | 快照/身份 |
|---|---|---|
| [Tcc_v0.0.1](tcc/Tcc_v0.0.1.md) | 统一段算符库的初始阶段 | `51dd3e6` |
| [Tcc_v0.1.0](tcc/Tcc_v0.1.0.md) | 版本常量与回归基线 | `d1216dd` |
| [Tcc_v0.1.1](tcc/Tcc_v0.1.1.md) | Lanczos 阶段的 BLAS 线程策略 | `2406906` |
| [Tcc_v0.1.2](tcc/Tcc_v0.1.2.md) | 批量残差后处理与后台落盘 | `bd43cac` |
| [Tcc_v0.1.3](tcc/Tcc_v0.1.3.md) | 归一化段算符共享与 KK 项缓存 | `061e259` |
| [Tcc_v0.1.4](tcc/Tcc_v0.1.4.md) | 生产中的交换宇称与分块窗口选择 | `b15153a` |
| [Tcc_v0.1.5](tcc/Tcc_v0.1.5.md) | 驻留模式与多块并发 | `bffed05` |
| [Tcc_v0.1.6](tcc/Tcc_v0.1.6.md) | Tcc 目标谱窗口与独立复核 | `d63b136` |
| [Tcc_v0.1.7](tcc/Tcc_v0.1.7.md) | 统一 TOML 入口与阶段清单 | `189392c` |
| [Tcc_v0.1.8](tcc/Tcc_v0.1.8.md) | 跨平台规范哈希 | `4f14a30` |
| [Tcc_v0.1.9](tcc/Tcc_v0.1.9.md) | 耦合调优阶段 | `6588352` |
| [Tcc_v0.1.10](tcc/Tcc_v0.1.10.md) | 完整 OPE 阶段与 KK 诊断 | `0486812` |
| [Tcc_v0.1.11](tcc/Tcc_v0.1.11.md) | minimal 驻留修正与 N11 综合测试 | `3d26d39` |
| [Tcc_v0.1.12](tcc/Tcc_v0.1.12.md) | 高阶单态塔与目标窗口修复 | `91998e3` |
| [Tcc_v0.1.13](tcc/Tcc_v0.1.13.md) | 逐步检查点与物理汇总 | `84d6f82` |
| [Tcc_v0.1.14](tcc/Tcc_v0.1.14.md) | Deflation 扩窗与增量 KK/OPE | `a904e34` |
| [Tcc_v0.1.15](tcc/Tcc_v0.1.15.md) | 近简并 C2 抛光与当前固定快照 | `6e2f75e` |

## Zhou 主线

| 版本/分支 | 介绍 | 快照/身份 |
|---|---|---|
| [Zhou_v0.0.1](zhou/Zhou_v0.0.1.md) | 上游 SO3lver 基线与初始 DQCP 接入 | `5c4ee8f` |
| [Zhou_v0.0.2](zhou/Zhou_v0.0.2.md) | 复合算符 ownership 与构建 worker 上限 | `bb7670b` |
| [Zhou_v0.0.3](zhou/Zhou_v0.0.3.md) | 纠正 Casimir 的冻结 SO(5) 谱基线 | `5415431` |
| [Zhou_v0.0.4](zhou/Zhou_v0.0.4.md) | 有限 N 调优与 CompOperator 分配优化 | `d5ca16c` |
| [Zhou_v0.0.5](zhou/Zhou_v0.0.5.md) | 并行扇区调优与扩展 KK/OPE 工作流 | `645864c` |

## zw 历史归档

| 版本/分支 | 介绍 | 快照/身份 |
|---|---|---|
| [zw_v0.0.1](history/zw_v0.0.1.md) | 最早可由部署哈希闭合的 N10 求谱及 weight11 态缓存版本 | 历史部署 SHA；Git unknown |
| [zw_v0.0.2](history/zw_v0.0.2.md) | N10 零权重态缓存扩展版本 | 历史部署 SHA；Git unknown |
| [zw_v0.0.3](history/zw_v0.0.3.md) | N10 缓存 KK 投影与 OPE 成功修复版本 | 历史部署 SHA；Git unknown |

## 相邻实验/优化分支

| 版本/分支 | 介绍 | 快照/身份 |
|---|---|---|
| [Tcc_ph](experimental/Tcc_ph.md) | 段内粒子–空穴的实验分支 | `4ad2e3a` |
| [ZhouSegMem_v0.0.1](experimental/ZhouSegMem_v0.0.1.md) | 段本征分解 eigen! 的隔离内存实验 | `fedbb9d` |
| [ZhouStageCap_v0.0.1](experimental/ZhouStageCap_v0.0.1.md) | 复合装配阶段的 worker 控制实验 | `429b74b` |
| [ZhouSegCache](experimental/ZhouSegCache.md) | 有界段算符行缓存 | `ed2a814` |
| [ZhouTermsMapReduce](experimental/ZhouTermsMapReduce.md) | 确定性 SimplifyTerms 批次实验 | `d8e14bf` |

## 独立后端与验收分支

| 版本/分支 | 介绍 | 快照/身份 |
|---|---|---|
| [Zhou_KKBackend](extensions/Zhou_KKBackend.md) | 独立 KK 投影后端 | `49ff5e1` |
| [Zhou_N11_CPUOpt](extensions/Zhou_N11_CPUOpt.md) | N11 线程、缓存与检查点续算验收分支 | `8bc8af3` |

## 版本选择与当前边界

复现原始保存谱使用匹配的冻结基底和source；复现3270严格N11分析使用其独立profile与producer；开发统一流程可选v0.1.15并配合完整外部验收。PH、分列matvec、fast Simplify等实验不自动作为生产默认。

v0.1.15已固定不代表所有优化完成。当前对话已经确认3376的五项低N回归/扩展测试通过，并启动N11的720→739态追加；完整高N结果以最终source/target/矩阵对照门禁为准。本索引不是实时作业状态页。

## 来源与维护

各介绍中的Git引用、完整SHA、提交日期、关键源码路径及Tcc相邻版本改动清单保存在 catalog.json（原路径 `catalog.json`）。历史源码可通过 `git show <SHA>:<path>` 阅读；各历史归档仍以原VERSION.json/SHA256SUMS为准。

后续补版本介绍时新增页面及总索引，明确新标签/分支/部署关系。新增测量要写出N、g、块、状态窗口、机器、线程、计时与内存分母，并保留失败与未知项。不要覆盖旧版代码或把新证据追溯写成旧版当时已通过。
