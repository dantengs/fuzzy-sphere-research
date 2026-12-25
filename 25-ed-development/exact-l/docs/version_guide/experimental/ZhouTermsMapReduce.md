# ZhouTermsMapReduce：确定性 SimplifyTerms 批次实验

针对符号项正常序与合并的高线程锁竞争设计固定批次map/reduce。

## 版本身份

- 标识：`ZhouTermsMapReduce`。
- 选取引用：`refs/heads/codex/zhou-terms-mapreduce`。
- 完整提交：`d8e14bf6c68d5782181dd36bbb9723740fd0878a`。
- 快照提交时间：`2026-09-23T22:56:22+08:00`。
- 提交说明：Clarify production scope of terms benchmark。

日期是所选 Git 快照的提交时间，不自动等于首版上线时间。分支可继续移动；复现时使用完整提交或已核对的标签。

## 主要改动与工作方式

- 固定4096项批次，最多8worker，按批次序合并与词序输出；cutoff在完整聚合后施加。
- 小于16384项走串行路径；补丁和原归档隔离。

## 验证与实际收益

- 本地空/小/阈值边界/大合成及N10结构输入检查系数映射、确定性和cutoff。
- Xeon96 construction-only结果与早期完整作业不同范围；不将构造项节省外推为全谱速度。

本次撰写文档核对 Git 源码、提交差异和已有证据，没有重新运行这个历史版本。历史回归、真实生产验收和实验测量的范围分别按以上说明理解。

## 使用与适用范围

适合复现该阶段的实现和定位后续改动。运行前固定 Julia/依赖、N、g、基底、块与窗口，使用独立输出。不能直接把历史 Slurm 脚本投向旧生产目录。

## 已知限制

- 实验常数不是通用最优值；不同项展开与浮点累加需重新验收。
- 原N10密度/配对/C2各次候选项规模较小，多数走串行；不能说所有符号构造均使用8worker。

## 来源

- `d8e14bf6c68d5782181dd36bbb9723740fd0878a:Zhou_v0.0.1/patches/README.md`
- `d8e14bf6c68d5782181dd36bbb9723740fd0878a:Zhou_v0.0.1/tests/test_simplify_terms_mapreduce.jl`

可用 `git show <完整提交>:<路径>` 读取相应版本的源文件；不能把当前同名目录当作历史标签的源码。

[共同物理与验收约定](../PHYSICS_AND_VALIDATION.md) · [版本总索引](../README.md)
