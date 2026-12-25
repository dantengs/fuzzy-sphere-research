# ZhouStageCap_v0.0.1：复合装配阶段的 worker 控制实验

研究构建阶段过多worker的开销，独立固定装配worker上限及边界处理。

## 版本身份

- 标识：`ZhouStageCap_v0.0.1`。
- 选取引用：`refs/heads/ZhouStageCap_v0.0.1`。
- 完整提交：`429b74b2e9516c0ddc64d3678664b0aa13d62732`。
- 快照提交时间：`2026-09-23T19:39:52+08:00`。
- 提交说明：Clamp nonprebuilt SO3lver assembly zero-worker request。

日期是所选 Git 快照的提交时间，不自动等于首版上线时间。分支可继续移动；复现时使用完整提交或已核对的标签。

## 主要改动与工作方式

- 限定SO3lver复合装配worker，而不把同一线程数强制套到所有求解阶段。
- 修正非预构建路径中的零worker请求，保留N8 L2诊断来源。

## 验证与实际收益

- 提交bbf2ef5记录N6物理验证，429b74b修正边界。
- N8 L2有同基底、同空间的作用与谱对照，不把不同离散sector的Exact-L结果当oracle。

本次撰写文档核对 Git 源码、提交差异和已有证据，没有重新运行这个历史版本。历史回归、真实生产验收和实验测量的范围分别按以上说明理解。

## 使用与适用范围

适合复现该阶段的实现和定位后续改动。运行前固定 Julia/依赖、N、g、基底、块与窗口，使用独立输出。不能直接把历史 Slurm 脚本投向旧生产目录。

## 已知限制

- 装配线程上限与Krylov action线程不同；应逐阶段测量。
- N8的小段驻留或ownership观察不能直接推断N12内存与吞吐。

## 来源

- `429b74b2e9516c0ddc64d3678664b0aa13d62732:Zhou_v0.0.1/SO5_N8_L2_STUDY.md`

可用 `git show <完整提交>:<路径>` 读取相应版本的源文件；不能把当前同名目录当作历史标签的源码。

[共同物理与验收约定](../PHYSICS_AND_VALIDATION.md) · [版本总索引](../README.md)
