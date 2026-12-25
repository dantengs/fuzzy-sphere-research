# Tcc_v0.1.5：驻留模式与多块并发

在保留相同物理算符的前提下，选择段空间的常驻范围和谱块并发度。

## 版本身份

- 标识：`Tcc_v0.1.5`。
- 选取引用：`refs/tags/Tcc_v0.1.5`。
- 完整提交：`bffed055bc39538b7afa9352a6aa634bde958d2a`。
- 快照提交时间：`2026-10-11T17:15:05+08:00`。
- 提交说明：Tcc v0.1.5: residency switch (all | pair | minimal) and multi-block concurrency。
- 上一个介绍版本：[Tcc_v0.1.4](Tcc_v0.1.4.md)。

日期是所选 Git 快照的提交时间，不自动等于首版上线时间。分支可继续移动；复现时使用完整提交或已核对的标签。

## 主要改动与工作方式

- 加入 `residency = all/pair/minimal`；默认 N≤11 为 all、N≥12 为 pair。
- 拆分 bases 与各段文件；pair/minimal 只常驻所需段，all 允许 `concurrency > 1`。
- 支持复用已完成 eig 检查点并进行剩余后处理。

## 验证与实际收益

- 历史 N12 (1,1)L2 驻留测试覆盖构建、装配与算符作用；它不是完整 N12 求谱。
- 后来的 Job3333 J2：192 线程下三块串行 49:33.89、并行 46:47.58，谱差约 8.2e-14。此记录来自 v0.1.11 的继承实现。

本次撰写文档核对 Git 源码、提交差异和已有证据，没有重新运行这个历史版本。历史回归、真实生产验收和实验测量的范围分别按以上说明理解。

## 使用与适用范围

该阶段主要加载 src/Tcc.jl 并调用 run_spectrum(cfg) 等 API；还没有统一 TOML 入口。已有回归脚本可用于固定依赖环境下的小 N 比较。

## 已知限制

- 并发会增加多个 Krylov 窗口的驻留内存；不能只依据可用核数提高 concurrency。
- 早期 minimal 在 C2 阶段重建共享算符；v0.1.11 修正这一问题。

## 来源

- `bffed055bc39538b7afa9352a6aa634bde958d2a:Tcc_v0.0.1/src/runner.jl`
- `bffed055bc39538b7afa9352a6aa634bde958d2a:Tcc_v0.0.1/test/regress.jl`

可用 `git show <完整提交>:<路径>` 读取相应版本的源文件；不能把当前同名目录当作历史标签的源码。

[共同物理与验收约定](../PHYSICS_AND_VALIDATION.md) · [版本总索引](../README.md)
