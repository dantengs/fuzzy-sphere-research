# Tcc_v0.1.14：Deflation 扩窗与增量 KK/OPE

把扩大保存窗口变成追加新态和新矩阵块，减少重复求谱及重复边计算。

## 版本身份

- 标识：`Tcc_v0.1.14`。
- 选取引用：`refs/tags/Tcc_v0.1.14`。
- 完整提交：`a904e34f262eb868a5d4838a1544e9d6e47bac69`。
- 快照提交时间：`2026-10-11T22:54:53+08:00`。
- 提交说明：Tcc v0.1.14: deflated window extension, incremental KK/OPE edges。
- 上一个介绍版本：[Tcc_v0.1.13](Tcc_v0.1.13.md)。

日期是所选 Git 快照的提交时间，不自动等于首版上线时间。分支可继续移动；复现时使用完整提交或已核对的标签。

## 主要改动与工作方式

- spectrum.extend=true 时，按每块/每宇称新增状态数做 deflation；旧 source 检查点改名保留。
- 目标窗继承已有子空间逐步扩展；独立种子仍作完整最低窗口复核。
- KK/OPE 计算新源×全部靶、旧源×新靶，复用旧源×旧靶；旧源作用到新靶仍需算符作用。

## 验证与实际收益

- 历史 N5/N6 8→16 态与全新 16 态：谱差≤9.2e-14，KK 341/466 行匹配，增量边差≤2.9e-16。
- N6 历史热流程扩展 38.9s、全新 43.9s；N5 为 11.6s/9.7s。小 N 不能证明真实 N11 整体加速。
- N5–N9 覆盖复算采用该路线；N9 后续用 v0.1.15 的核心及单独修订的覆盖驱动续算。

本次撰写文档核对 Git 源码、提交差异和已有证据，没有重新运行这个历史版本。历史回归、真实生产验收和实验测量的范围分别按以上说明理解。

## 使用与适用范围

支持统一入口：`julia --project=<已固定环境> --threads=<已验证线程数> Tcc_v0.0.1/bin/tcc.jl run.toml`。阶段、配置能力以本标签源码为准；[当前版本示例](../QUICKSTART.md)不能原样套用于所有旧版。

## 已知限制

- column_fingerprints 是两个浮点加权和，不是逐列密码学 SHA；严格逐位保留需另做字节校验。
- 目标 C2 旋转可能改变旧列规范；不能把 source 保留结论推广为所有 target 逐位保留。
- 扩大窗口后，旧 attempt/check 的 passed 标记必须重新绑定新要求；已有 v0.1.15 审查发现通用路径仍有不足。

## 来源

- `a904e34f262eb868a5d4838a1544e9d6e47bac69:Tcc_v0.0.1/src/runner.jl`
- `a904e34f262eb868a5d4838a1544e9d6e47bac69:Tcc_v0.0.1/src/targets.jl`
- `a904e34f262eb868a5d4838a1544e9d6e47bac69:Tcc_v0.0.1/src/edges.jl`
- `a904e34f262eb868a5d4838a1544e9d6e47bac69:Tcc_v0.0.1/src/kkstage.jl`
- `a904e34f262eb868a5d4838a1544e9d6e47bac69:Tcc_v0.0.1/src/ope.jl`
- `a904e34f262eb868a5d4838a1544e9d6e47bac69:Tcc_v0.0.1/test/t11_extend.jl`

可用 `git show <完整提交>:<路径>` 读取相应版本的源文件；不能把当前同名目录当作历史标签的源码。

[共同物理与验收约定](../PHYSICS_AND_VALIDATION.md) · [版本总索引](../README.md)
