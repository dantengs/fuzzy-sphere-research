# ZhouSegCache：有界段算符行缓存

在六个段组合之间复用相同空间/物理part的段算符行，早于Tcc的完整内容共享库。

## 版本身份

- 标识：`ZhouSegCache`。
- 选取引用：`refs/heads/codex/zhou-seg-cache`。
- 完整提交：`ed2a8146395900722a79d06313581e6c34dbafcd`。
- 快照提交时间：`2026-09-23T22:27:11+08:00`。
- 提交说明：Cache SO5 segment operator rows across symmetry pairs。

日期是所选 Git 快照的提交时间，不自动等于首版上线时间。分支可继续移动；复现时使用完整提交或已核对的标签。

## 主要改动与工作方式

- 缓存键要求同一space、coupling decomposition、part和线程设置；命中时检查算符内容。
- 默认256MiB跨组合预算，超大行不缓存，LRU及末次使用回收。

## 验证与实际收益

- 历史小N完整矩阵/谱验证；v0.0.3继承的N10运行记录有20行构建、4跨组合命中。
- 没有同一N10工作负载的完整uncached计时，不能据命中数声称整作业加速。

本次撰写文档核对 Git 源码、提交差异和已有证据，没有重新运行这个历史版本。历史回归、真实生产验收和实验测量的范围分别按以上说明理解。

## 使用与适用范围

适合复现该阶段的实现和定位后续改动。运行前固定 Julia/依赖、N、g、基底、块与窗口，使用独立输出。不能直接把历史 Slurm 脚本投向旧生产目录。

## 已知限制

- 保留行的字节预算不是进程RSS或构建临时峰值。
- 不同decomposition与两physical part不直接合并；Tcc归一化内容共享是后来的另一实现。

## 来源

- `ed2a8146395900722a79d06313581e6c34dbafcd:Zhou_v0.0.1/SEGMENT_OPERATOR_CACHE.md`
- `ed2a8146395900722a79d06313581e6c34dbafcd:Zhou_v0.0.1/scripts/segment_operator_row_cache.jl`

可用 `git show <完整提交>:<路径>` 读取相应版本的源文件；不能把当前同名目录当作历史标签的源码。

[共同物理与验收约定](../PHYSICS_AND_VALIDATION.md) · [版本总索引](../README.md)
