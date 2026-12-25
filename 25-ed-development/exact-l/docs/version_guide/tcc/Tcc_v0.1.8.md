# Tcc_v0.1.8：跨平台规范哈希

消除 Windows/Linux 文本换行和相对路径表示对源码摘要的非物理影响。

## 版本身份

- 标识：`Tcc_v0.1.8`。
- 选取引用：`refs/tags/Tcc_v0.1.8`。
- 完整提交：`4f14a3098aa453373b782f4c4509be1c0d73d50a`。
- 快照提交时间：`2026-10-11T17:37:01+08:00`。
- 提交说明：Tcc v0.1.8: canonical cross-platform hashing。
- 上一个介绍版本：[Tcc_v0.1.7](Tcc_v0.1.7.md)。

日期是所选 Git 快照的提交时间，不自动等于首版上线时间。分支可继续移动；复现时使用完整提交或已核对的标签。

## 主要改动与工作方式

- 文本文件 CRLF 规范为 LF；路径转 POSIX 表示并按字节排序。
- 增加 Python 孪生 `tools/canonical_hash.py`、Git 提交查询及换行约定。

## 验证与实际收益

- 历史 RESULTS 记录 Windows Julia、Linux Julia、Linux Python 同树摘要一致，以及 LF/CRLF 夹具一致。
- N11 Job3332 的 8 条边对照最大差约 8.9e-16。

本次撰写文档核对 Git 源码、提交差异和已有证据，没有重新运行这个历史版本。历史回归、真实生产验收和实验测量的范围分别按以上说明理解。

## 使用与适用范围

支持统一入口：`julia --project=<已固定环境> --threads=<已验证线程数> Tcc_v0.0.1/bin/tcc.jl run.toml`。阶段、配置能力以本标签源码为准；[当前版本示例](../QUICKSTART.md)不能原样套用于所有旧版。

## 已知限制

- 规范源码哈希与二进制检查点的原始 SHA 是不同契约，不能混用。
- 哈希一致证明内容身份，不能代替算符作用、残差或物理身份验证。

## 来源

- `4f14a3098aa453373b782f4c4509be1c0d73d50a:Tcc_v0.0.1/src/digest.jl`
- `4f14a3098aa453373b782f4c4509be1c0d73d50a:Tcc_v0.0.1/tools/canonical_hash.py`
- `4f14a3098aa453373b782f4c4509be1c0d73d50a:Tcc_v0.0.1/src/pipeline.jl`

可用 `git show <完整提交>:<路径>` 读取相应版本的源文件；不能把当前同名目录当作历史标签的源码。

[共同物理与验收约定](../PHYSICS_AND_VALIDATION.md) · [版本总索引](../README.md)
