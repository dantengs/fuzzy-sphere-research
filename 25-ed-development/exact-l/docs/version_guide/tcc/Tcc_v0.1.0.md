# Tcc_v0.1.0：版本常量与回归基线

将早期统一段算符实现整理为可编号、可回归的起点。适合复现后续 v0.1.x 的共同基线。

## 版本身份

- 标识：`Tcc_v0.1.0`。
- 选取引用：`refs/tags/Tcc_v0.1.0`。
- 完整提交：`d1216ddf5c90056c57d851629d609bd57a5dc3eb`。
- 快照提交时间：`2026-10-11T16:43:07+08:00`。
- 提交说明：Tcc v0.1.0: version constant and N=4,5,6 local regression harness。
- 上一个介绍版本：[Tcc_v0.0.1](Tcc_v0.0.1.md)。

日期是所选 Git 快照的提交时间，不自动等于首版上线时间。分支可继续移动；复现时使用完整提交或已核对的标签。

## 主要改动与工作方式

- 引入 `TCC_VERSION`，使运行结果能够记录实现版本。
- 增加 `test/regress.jl`，覆盖小 N 段算符、H/C2、求谱与边计算，并可比较 golden 结果。

## 验证与实际收益

- 后续版本的历史 `RESULTS.md` 记录 N4/N5/N6 各标签回归，以及与 v0.1.0 golden 的谱、Casimir 和边矩阵比较。
- N11 边计算的历史 Job3329 有参考实现对照；这不是全 N11 KK/OPE 的验收。

本次撰写文档核对 Git 源码、提交差异和已有证据，没有重新运行这个历史版本。历史回归、真实生产验收和实验测量的范围分别按以上说明理解。

## 使用与适用范围

该阶段主要加载 src/Tcc.jl 并调用 run_spectrum(cfg) 等 API；还没有统一 TOML 入口。已有回归脚本可用于固定依赖环境下的小 N 比较。

## 已知限制

- 不能由小 N 回归推断任意 N 或所有物理通道通过。
- 该版本尚无统一 TOML 全流程入口；早期 runner 的硬验收和缓存身份检查需额外核查。

## 来源

- `d1216ddf5c90056c57d851629d609bd57a5dc3eb:Tcc_v0.0.1/src/version.jl`
- `d1216ddf5c90056c57d851629d609bd57a5dc3eb:Tcc_v0.0.1/test/regress.jl`
- `d1216ddf5c90056c57d851629d609bd57a5dc3eb:Tcc_v0.0.1/src/runner.jl`

可用 `git show <完整提交>:<路径>` 读取相应版本的源文件；不能把当前同名目录当作历史标签的源码。

[共同物理与验收约定](../PHYSICS_AND_VALIDATION.md) · [版本总索引](../README.md)
