# ZhouSegMem_v0.0.1：段本征分解 eigen! 的隔离内存实验

用就地密集本征分解尝试减少段构建的一份矩阵复制，保持完整本征谱。

## 版本身份

- 标识：`ZhouSegMem_v0.0.1`。
- 选取引用：`refs/heads/ZhouSegMem_v0.0.1`。
- 完整提交：`fedbb9d2cc4740fee59ef33dcc66d709add1e2f4`。
- 快照提交时间：`2026-09-23T19:00:43+08:00`。
- 提交说明：Correct M1 residual bound in SegMem report。

日期是所选 Git 快照的提交时间，不自动等于首版上线时间。分支可继续移动；复现时使用完整提交或已核对的标签。

## 主要改动与工作方式

- 仅在BuildSegSpaces指定路径把eigen(Hermitian(Matrix(...)))改为eigen!。
- 不以nst_max截断本征态；原始上游归档不修改。

## 验证与实际收益

- N10/N11指定单个对角量子数sector，完整谱差≤2.27e-13/4.55e-13，并比较各(L,C2)子空间和M=1像。
- 分配减少约一个dense square；实测进程HWM仅差约7.7/13.3MiB，未证明显著整进程峰值下降。

本次撰写文档核对 Git 源码、提交差异和已有证据，没有重新运行这个历史版本。历史回归、真实生产验收和实验测量的范围分别按以上说明理解。

## 使用与适用范围

适合复现该阶段的实现和定位后续改动。运行前固定 Julia/依赖、N、g、基底、块与窗口，使用独立输出。不能直接把历史 Slurm 脚本投向旧生产目录。

## 已知限制

- 单个sector的分配节省不是全段/全N12 OOM问题的解决。
- 试验基底任意规范可能变化，不能把独立构建的新基底用于旧本征态。

## 来源

- `fedbb9d2cc4740fee59ef33dcc66d709add1e2f4:Zhou_v0.0.1/SO5_SEGMENT_EIGEN_INPLACE.md`

可用 `git show <完整提交>:<路径>` 读取相应版本的源文件；不能把当前同名目录当作历史标签的源码。

[共同物理与验收约定](../PHYSICS_AND_VALIDATION.md) · [版本总索引](../README.md)
