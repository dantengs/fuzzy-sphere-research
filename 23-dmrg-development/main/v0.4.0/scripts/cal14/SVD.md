# 双根截断的 SVD 失败恢复

[svd_retry.py](svd_retry.py) 用于 Spin(5) 双根在预扩充残差方向上发生的奇异值分解失败。原 [扩充截断模块](../../speed/extension/overlay/truncate.py) 保持冻结。只对新进程已定位的 truncate.svd 生效，其他求解器、Lanczos 或 Davidson、父态、截断权重与保留顺序均不替换。默认计划不启用此项。

## 触发条件与验收

- 分块实矩阵 A 采用 SciPy 的经济型奇异值分解 $A=U\Sigma V^T$。先用原有分治驱动 gesdd。为失败后还能使用同一个 A，明确禁止覆盖输入。
- 只有求解器报告 LinAlgError 才用 gesvd 的 QR 迭代重试一次。非有限输入、形状错误、第二次不收敛或核验失败直接报错。记录矩阵形状与原数组内容的 SHA-256，不保存波函数副本。
- 重试结果必须具有降序、非负、有限的奇异值。相对 Frobenius 重建误差与 U、V 两个正交缺陷的最大值不得超过 $128\epsilon\max(m,n)$。$m,n$ 为矩阵行列数，$\epsilon$ 为双精度机器精度。相同奇异值子空间可换基，最终仍须复核能量和量子标签。
- [小型测试](test_svd_retry.py)覆盖正常路径、强制失败后成功、极端奇异值、不可恢复和非有限输入。命令为 `python -B v0.4.0/scripts/cal14/test_svd_retry.py`。

## 部署与现场证据

1. 在原流程的固定输入目录之外，新建同级 `svdretry/` 放入本分支的 advance.py、pinned.sbatch、svd_retry.py、test_svd_retry.py，记录来源提交和文件摘要至独立 svdretry.sha256。保持旧 pinned、probe、speed/extension、各自的清单和原作业目录不动。
2. 仅在新计划生成时将 svdretry 置于 pinned 之前。用 [next_point](advance.py) 指定单一 pair 通道、原先的合法父态、cache_mib=96、svd_retry=True。原 [pinned.sbatch](pinned.sbatch) 模板的这一份新副本会检查计划、父态、原求解器、独立恢复程序和旧插件的文件摘要。先运行名称以 svd6 开头的 N=6 同父态对照，校验物理量和每个检查点的张量内容，摘要清单记为 svdretry6.sha256。只有这些复核通过才运行大尺寸。
3. 原作业 44782 在第一次往返的第一扫尚未完成时退出，不用它作父态。采用 44721 的第六扫完整检查点。44791 与 44613 的 N=6 复现逐代张量内容哈希完全相同，能量、响应与角动量平方复现。44792 在相同耦合、相同名义键维 6000 的第 7 个切口重现故障，矩阵尺寸 632×926，重试后最大误差为 $1.121\times10^{-13}$，门槛为 $2.632\times10^{-11}$。
4. SVD 重试成功只表明此次线性代数运算恢复，不能替代 DMRG 末态收敛检查。
