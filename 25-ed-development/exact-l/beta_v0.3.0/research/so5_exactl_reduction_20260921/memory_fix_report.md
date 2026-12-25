# 本轮内存内核修复交付

2026-09-21；本子任务修改 `basis.jl`、新增 `memory_kernels.jl`、`test_memory_kernels.jl`。未修改另一个任务拥有的 `run_irreps_n8.jl`，未操作集群，未启动小N物理算例。

## 改动

- `MemoryKernels.residual_norm(y,x,c)`：以缩放平方和计算 `norm(y-c*x)`，不建立残差数组，支持实数/复数。
- `hermitian_defect(A)`：逐元素计算 `norm(A-A')`，不建立方阵差。
- `orthogonality_defect(W)`：只建立一块 `W'W`，原位减单位矩阵对角，保存全部非对角检查。
- `symmetrize_with_correction!(H)`：按共轭成对原位平均，返回改变量的Frobenius范数；不改变调用者的先检查后对称化流程。
- `basis.reduce_component`：改用 `mul!(view(h,:,cols),W',Z)` 和 `mul!(Z,W,view(h,:,cols),-1,1)`，消除每批两个矩阵临时；物理泄漏计算和阈值未删除。
- 旧 `build_reduced` 缓存一次正交误差，使用严格上界 `sqrt(1+||W'W-I||F)`，移除重复 `opnorm(W)` 的SVD；反厄米检查及对称化接入共享内核。
- 保留旧 `save_reduced`；新增 `save_payload_once(path;W,Hd,Hp,metadata)`，拒绝覆盖已有数值缓存；新增 `update_report` 和 `atomic_write_toml`，只更新报告。采用同目录临时文件和原生rename，失败不退回copy/delete；契约为每输出目录一个writer，原子可见性不等同于断电fsync保证。

## 实际测试

Julia 1.11.7，`--compiled-modules=no --threads=4`，BLAS1。`test_memory_kernels.jl` 完成118/118：实/复数、空数组/高矩阵/宽矩阵/非连续视图、极端尺度与NaN/Inf、对称化改变量、稳态分配，以及文件契约。未构造任何物理sector。

测量输入：残差长度1536，反厄米/对称化48×48，正交检查W为96×24。以下是本次 `@allocated` 原始记录，单位B；数组对象及运行时开销使记录不必等于理论payload。

| 操作 | 实数旧→新 | 复数旧→新 |
|---|---:|---:|
| residual | 24798 → 0 | 49342 → 0 |
| Hermitian defect | 18519 → 0 | 36983 → 0 |
| symmetrize | 55589 → 0 | 110917 → 0 |
| orthogonality | 9470 → 4695 | 18654 → 9319 |

首次直接在动态类型循环测量时，新标量返回值出现16B装箱，数值检查100项已通过而“恰好0B”断言失败。将测量移到正常类型特化的函数屏障后获得上述结果；没有更改数值算法来掩盖装箱。动态调用仍可能有这16B标量开销，修复目标是消除随D、d、r增长的大数组临时。

文件测试实际确认：数值payload读回相同、二次保存被拒绝、两次报告更新成功、报告更新不修改数值文件字节、写入函数模拟失败后旧报告仍完整、没有遗留临时文件。

原始结构化记录见 `memory_kernel_validation.toml`。根任务另独立检查实际已完成N8的W与不满batch边界；该独立检查不冒称本子任务运行。本轮不据小矩阵分配结果推断N8端到端加速或峰值RSS降幅。
