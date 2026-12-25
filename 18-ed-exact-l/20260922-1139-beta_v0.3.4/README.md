# beta_v0.3.4：仅保留低能 CFT / OPE 数值主链

**状态：删减版数值主链；N10 的无完整 W 目标算符接入尚未完成，不是可提交的 N10 生产版本。**

beta_v0.3.3 原目录保持不变；删减前完整快照与逐文件 SHA256 位于
`../review/beta034_cleanup/BASELINE_SNAPSHOT.json` 和同目录归档。
原有群论成果、N11/N12 报告与物理结果保留在原版本和快照中，不再复制为生产入口。

## 保留的计算

1. 读取同一 SO(5) 目标坐标下、指定耦合点的 H（稀疏矩阵或支持 mul! 的结构化算符）。
2. ARPACK 计算 scalar / stress 实际锚点，确定 alpha=3/(E_T-E_0)。这些结果直接复用。
3. 四扇区求实际所需低能窗；已有态覆盖能窗则不重求，仅不足时增加求态数。
   保留两个能窗外保护态；保留目标算符上的求解残差与正交性检查。
4. 仅对低能态施加跃迁算符，形成小的 K†K、投影低能态并计算原始与投影 OPE 比值。
5. 输出低能态、CFT 能级、K² 和有限 N 的微观 OPE 比值。

ARPACK、StateSet、算符作用、严格能量降低与 K² 投影函数来自 0.3.3。
仍用 Arpack.jl 调用 Fortran ARPACK；没有声称使用 FuzzifiED 的 OpMat/OpenMP 内核。
不要求完整 Hd/Hp，耦合点的 H 由已有物理算符提供；没有新的矩阵装配程序。
低能态列矩阵和低能 K² 小矩阵是物理计算输出，区别于完整目标空间的 W/H。

## 从新版本移除

- 完整 W 的随机投影建基、全列正交化、完整基检查与修复链。
- 逐列装配完整稠密 Hd/Hp、稠密合并、完整矩阵对称性/泄漏对照。
- 回到原 exact-L 空间的算符对照、H/C2 检查、低能态反复转换。
- 准备阶段预求 8 态。
- prefetch / predicted、独立重复求解、额外扩展能窗实验。
- 额外耦合点 RBM/训练/holdout/追踪，以及额外生成元拟合实验。
- 自动提交、条件协调器、监控和性能比较任务。

不再调用旧 experiments/research 入口；不是把上述流程的开关改为 false。

## 尚缺的物理接口

现有 N10 群论结果提供投影、表示维数和因子，但当前可消费的四扇区 H 与 OPE
连接依赖完整 W。删掉该路线不等于获得了直接目标坐标中的稀疏 H 和跃迁算符。
**本版本没有伪造这些输入，没有自动回退 exact-L，也没有偷偷恢复 W 或大矩阵。**
N10 接入缺口是四个目标 H、scalar→descendant 生成元和 scalar→vector 插入算符，
它们必须使用一致的目标坐标。如何完成这一物理接口需另行审核，不在本次删减中引入新建基算法。

群论证明给出子空间的数学性质；求解器自身的收敛残差仍用于判断数值求解是否完成。
本版本不重新证明群论子空间，也不执行原空间的独立验算。
取消扩展能窗和独立复算后，不宣称已经验证截断收敛或全部重数完整性。

## 输入与运行

`run.jl INPUT OUTPUT N COUPLING` 只消费已有输入；缺失时立即报错，不自动构造。
需 Julia 1.11 和 Arpack 0.5.4。四个 `scalar/stress/descendant/vector.jls` 各保存：

```julia
(H=target_operator,
 metadata=(N=N, sector="scalar", coupling=g, L=0, C2=0.0, rank=dimension,
           coordinate_id="stable-coordinate-id", coordinate_scope="SO5_irrep",
           provenance="physical source identity"))
```

`transitions.jls` 保存：

```julia
(N=N, coupling=g, scalar_id="...", descendant_id="...", vector_id="...",
 lambda=physical_generator_at_g, insertion=vector_insertion)
```

两个跃迁算符均为 target×source；lambda 沿用原 density+g*pair 的生成元约定。
这些输入文件目前不随版本提供，不能把旧 dense reduced.jls 重命名后代入。

`test/runtests.jl` 是本地合成稀疏矩阵回归测试，检查 ARPACK、缓存复用、K²/OPE
和输入拒绝条件；不是 N8/N10 物理或性能验收。
