# alpha_v0.0.1 与当前 N11 工作代码的只读对比

## 核对范围

基线：`X:/research/fuzzy sphere计算优化/alpha_v0.0.1`，HEAD 与标签解引用均为 `c2c0c8cc03129e1f00e83d6240d18a4d8fcee59c`，当前分支 `codex/alpha-v0.0.1`，工作区干净。

当前实际部署源：`X:/research/fuzzy sphere计算优化/review/n11_real_memory_20260920/source`，用于 Slurm 2616。它是裁剪部署，不是主工作树所有功能的集合。本次不修改基线、不改变运行任务。

## 结论

应以 alpha 的物理计算链为主线，按函数移植必要内存修正及成熟求解器适配。当前新谱入口可作为一次资源测算入口，但不应替代既有谱/矩阵元/OPE链。此前把已存在的调度框架当成待新建功能，是路线偏差。

## 主要差异

1. **自动分发并非缺失。** alpha `cluster/submit_raw.py:19` 已定义公共基底、四个独立谱、两个依赖矩阵元及汇总的任务图；`:195` 构造 Slurm 命令。新 `submit_cft_spectra.py` 允许按 L/q/characters 自选条目，但重新做了计划/提交/收集，未接回原矩阵元依赖。

2. **物理目标被扩大。** alpha `experiments/raw_coordinates.jl:49` 为标量分支选择 C=+、X1=X2=X=+；L1 后裔相应 C=-。2616 的 `cluster/n11_memory.json` 不含 characters，计算整个 q00 L0 空间。这是更宽的合法空间，不能说因此谱错误，但不能当原 scalar 任务的同工作量性能对照，也不能把最低12态都当成原单态目标。

3. **OPE 所需坐标保存不完整。** alpha `raw_coordinates.jl:10` 固定局域最高权基底，`:59` 保存 channels/groups/U，`:76` 恢复实际坐标；`raw_pipeline.jl:109` 在这些坐标中计算跨扇区矩阵元。新入口 `dqcp_cft_spectrum.jl:301` 保存实数 Ritz 向量、旋转及可选 U，却没有固定 Tower 最高权基底与实际 channels/groups。尤其本次 U=nothing，不能仅凭 N/L/q 和向量长度保证跨进程重建的相位/重数坐标相同。能谱不因这一点失效，但此前“保存即可直接接 OPE”的说法不成立，需要恢复原保存契约。

4. **原版已经有实数 H 和工作区复用。** alpha `models/SO5DQCP/src/action.jl:56` 起预分配实数 X/Y 与 owner/shape scratch；`blocks.jl:109` 已有按 key 共享矩阵。不能将这些整体称为本轮创新。本轮复数 H 两向量缓存主要解决新增复数后处理路径的分配。

5. **新旧数值任务设置也不同。** alpha raw 默认 tol=1e-8、atol=1e-7；2616 使用1e-10/1e-9，并更换KrylovKit和求态/搜索空间设置。不同空间、精度和求解器的单次内存/耗时不能给出公平提速或降幅结论。

6. **当前部署带有与任务无关的扩展。** Core 的 solvers.jl 相对alpha净增约1138行（1152增/14删），包含其它投影/penalty等路线；这些不等于2616实际执行内容，不能全部归因于本次开发，也不应作为此次内存优化的必要依赖。PRIMME文件仍在包内但本次未加载。

## 值得保留的具体内存修正

- 反向转置按矩阵身份去重：当前 action.jl:14。
- 并行构建跨chunk统一canonical key，清理临时表：当前 blocks.jl:344；alpha已有串行block缓存，收益应限于新增并行构造与临时生命周期。
- Casimir只读计划与执行工作区分离，逐对执行器跨当前簇复用：当前 observables.jl:899。
- Casimir标记/完整残差按完整能量簇处理，避免所有态V/HV/C2V同时驻留：当前 dqcp_cft_spectrum.jl:84。
- `materialize_terms=false`避免无用Hden/Hpair执行器：当前 action.jl:261；适用于原affine路径，但2616直接构造H，因此不是此次新增节省量。
- KrylovKit适配可保留为可选后端，不把换库本身等同于省内存或提速。

以上是代码层面的具体方向，不是已测得的总内存降幅。2616尚未完成全部计算阶段。

## 应停止的方向

停止另建第二套完整生产框架；停止把全部历史q11/Atlas验收作为生产前置；停止将内存预算计数当作实际节省；停止无具体瓶颈支撑的求解器扩展。alpha也不是无需修正的完美实现：其全量V/HV/CV、affine重复工作区和多个候选算符常驻是应局部优化的对象。

本报告不执行回滚或取消。下一次代码实施应在保留alpha标签的前提下，以其物理流程为基础施加小范围补丁，并保持同一物理目标比较。
