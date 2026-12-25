# Tcc_v0.1.2：批量残差后处理与后台落盘

减少逐列检查本征态的固定开销，并使检查点写入能够与后续工作衔接。

## 版本身份

- 标识：`Tcc_v0.1.2`。
- 选取引用：`refs/tags/Tcc_v0.1.2`。
- 完整提交：`bd43cac93c75c9c11b3a4c43dac3c2d9871f5720`。
- 快照提交时间：`2026-10-11T16:47:28+08:00`。
- 提交说明：Tcc v0.1.2: batched H/C2 residuals and C2 labels, background checkpoint writes。
- 上一个介绍版本：[Tcc_v0.1.1](Tcc_v0.1.1.md)。

日期是所选 Git 快照的提交时间，不自动等于首版上线时间。分支可继续移动；复现时使用完整提交或已核对的标签。

## 主要改动与工作方式

- 用 `post_h`、`post_c` 及块作用计算 H 残差、Casimir 标签和 Casimir 残差。
- 按 `post_bytes` 限制批处理列数；增加后台检查点写入及相应等待。

## 验证与实际收益

- 历史 N4/N5/N6 回归比较谱、Casimir 和边矩阵。
- 批量后处理保留检查对象，不能把“已写检查点”当作 residual 已过门。

本次撰写文档核对 Git 源码、提交差异和已有证据，没有重新运行这个历史版本。历史回归、真实生产验收和实验测量的范围分别按以上说明理解。

## 使用与适用范围

该阶段主要加载 src/Tcc.jl 并调用 run_spectrum(cfg) 等 API；还没有统一 TOML 入口。已有回归脚本可用于固定依赖环境下的小 N 比较。

## 已知限制

- 临时数组大小随块维数和批量列数增长，`post_bytes` 不是全进程 RSS 上限。
- 后台写入路径必须完整等待并保持单写入者；各版 eig/result 的发布关系应检查。

## 来源

- `bd43cac93c75c9c11b3a4c43dac3c2d9871f5720:Tcc_v0.0.1/src/runner.jl`
- `bd43cac93c75c9c11b3a4c43dac3c2d9871f5720:Tcc_v0.0.1/src/matvec.jl`
- `bd43cac93c75c9c11b3a4c43dac3c2d9871f5720:Tcc_v0.0.1/src/version.jl`

可用 `git show <完整提交>:<路径>` 读取相应版本的源文件；不能把当前同名目录当作历史标签的源码。

[共同物理与验收约定](../PHYSICS_AND_VALIDATION.md) · [版本总索引](../README.md)
