# Zhou_v0.0.1：上游 SO3lver 基线与初始 DQCP 接入

固定上游 FuzzifiED 2.0.1 来源、建立 SO3lver 复现及初始 SO(5) 运行，是 Zhou 主线的起点。目录 README 主要描述 Ising 基准，不能把整个分支自动视为 DQCP 后端。

## 版本身份

- 标识：`Zhou_v0.0.1`。
- 选取引用：`refs/heads/Zhou_v0.0.1`。
- 完整提交：`5c4ee8f960795a3fc3a9a0607d4fd000f4b4d36e`。
- 快照提交时间：`2026-09-23T19:57:07+08:00`。
- 提交说明：Submit original Zhou SO5 DQCP N10 paper-coupling job。

日期是所选 Git 快照的提交时间，不自动等于首版上线时间。分支可继续移动；复现时使用完整提交或已核对的标签。

## 主要改动与工作方式

- 上游提交877d1403f97a7044645af48df5caa8cd0e211a8a及归档SHA可追溯。
- 先验证SO3lver段空间/复合空间、模型装配与本征求解，再接入原始SO5 DQCP示例。

## 验证与实际收益

- 历史Ising N22带PH Xeon作业完成；更早384GB节点PH投影OOM，重试范围有明确区别。
- 初始N10 DQCP作业2833留下原始谱，但旧偶N Casimir标签问题需v0.0.3修正。

本次撰写文档核对 Git 源码、提交差异和已有证据，没有重新运行这个历史版本。历史回归、真实生产验收和实验测量的范围分别按以上说明理解。

## 使用与适用范围

适合复现该阶段的实现和定位后续改动。运行前固定 Julia/依赖、N、g、基底、块与窗口，使用独立输出。不能直接把历史 Slurm 脚本投向旧生产目录。

## 已知限制

- 不能复用未修正的偶N Casimir标签作为SO(5)身份依据。
- 上游示例、Ising成功作业与完整DQCP KK/OPE是不同覆盖范围。

## 来源

- `5c4ee8f960795a3fc3a9a0607d4fd000f4b4d36e:Zhou_v0.0.1/README.md`
- `5c4ee8f960795a3fc3a9a0607d4fd000f4b4d36e:Zhou_v0.0.1/scripts/run_ising.jl`

可用 `git show <完整提交>:<路径>` 读取相应版本的源文件；不能把当前同名目录当作历史标签的源码。

[共同物理与验收约定](../PHYSICS_AND_VALIDATION.md) · [版本总索引](../README.md)
