# O(5) 非 MPI 稀疏内核下一阶段计划

日期：2026-09-08

## 1. 分支与范围

- 基线分支：`codex/o5-n67-numerical-optimization`
- 已验证基线提交：`ddc7ea61226eb64b5bacf1536cefff6947728f98`
- 当前分支：`codex/o5-row-owner-spmv-optimization`
- 模型：ordinary O(5) six-flavour，`Ne=Norb`
- ABI：FuzzifiED 1.3.0 real CSC `__diag_re_MOD_vec_prod_re`
- MPI/InfiniBand：本阶段明确排除；IB 就绪后另立设计、验证和资源门

原始、`balanced-private`、`atomic-split`、`grouped-atomic` 和
`balanced-flat` 路径必须保留。任何新增内核都只能 opt-in，不原地替换站点 JLL。

## 2. 阶段门

1. 证明 row-owner/CSR/panelized 候选在当前不可释放 CSC ABI 下的内存上界；
2. 若完整 CSR 会增加峰值或 row-owner 需要未成立的排序假设，记录 no-go，不能为了符合
   路线名称强行实现；
3. 选择不缓存矩阵指针、可回退的下一候选，完成 synthetic、静态、编译和 ABI 门；
4. 独立审查 Hermitian 语义、对角项、浮点累加序、索引溢出和 scratch 上界；
5. 集群只做资源预检，收到后续提交授权前不执行 `sbatch/srun`；
6. 失败产物保留到诊断完成，修正重跑前删除；成功后删除不再使用的数值缓存。

## 3. 只读集群资源预检

预检时间：2026-09-08 12:02:06--12:03:13 CST。没有提交、取消或修改任何作业。

| 后续非 MPI 测试 | 资源模型 | 判定 |
|---|---:|---|
| N=8 direct | 48 物理核，约 2 GiB | sufficient |
| N=9 direct/clean 单路 | 48 物理核，约 12--24 GiB | sufficient |
| N=9 六路同节点 clean sweep | 288 物理核，约 96 GiB | **insufficient** |

集群最大节点为 256 物理核；六路同节点门缺的是物理核，不是内存。可拆为两波三路或改成
跨节点，但两者都会改变同节点干扰条件，必须作为新实验设计，不能冒充原六路门。

预检时普通分区共有 `1918/3136` 个 Slurm CPU 空闲，`/nfs` 可用约 2.6 TiB；用户配额
命令无输出，账户级 quota 仍是 indeterminate。单路资源“充足”只是节点形状判断，不是
未来排队时间保证。

## 4. 当前分析检查点

FuzzifiED operator 生成代码用 `last_el` 去重，但按 configuration/term 遍历顺序写入
`rowid`，没有每列排序契约。零复制 row-owner pull 因此不能依赖 binary search；若每个
owner 全量扫描 CSC，工作量会接近 `T*nnz`。

N=9/00m 已测 `n=4,289,407`、`nnz=344,268,370`、`T=48`。`grouped-atomic(g=8)`
scratch 约为

\[
8(6n+n)=240,206,792\ \text{bytes}.
\]

而保留原 CSC 的同时构建 `uint32 column + Float64 value + Int64 rowptr` CSR 副本至少约

\[
12\,nnz+8(n+1)=4,165,535,704\ \text{bytes}.
\]

相对现有 grouped scratch，净增至少 `3,925,328,912` bytes（约 3.66 GiB），还没有计入
构建临时量和 allocator overhead。因此完整 CSR 副本在当前 ABI 下不能作为“降低峰值
内存”的默认实现。

若 48 个 row owner 各自扫描未排序 CSC，则每次 matvec 需要
`48*344,268,370=16,524,881,760` 次 entry inspection，即从 `Theta(nnz)` 退化为
`Theta(T*nnz)`。建立 `O(nnz)` routing index 又不再是零复制。完整 CSR、panelized
rescan 和实用 zero-copy row-owner 因而均为 **no-go**，只保留为理论参考，不进入 PoC。

## 5. 独立设计门与 PoC 决策

独立审查给出的结论是：full CSR/zero-copy row-owner **no-go**，`grouped-reuse`
**conditional pass**。PoC 保留原 `grouped-atomic` 完全不变，增加 opt-in
`FUZZIFIED_VEC_KERNEL=grouped-reuse`：

- 只复用一个 module-static、64-byte aligned 的 dense workspace，不缓存矩阵地址、CSC
  路由或派生稀疏结构，避免矩阵生命周期和 pointer-ABA 问题；
- RAII `atomic_flag` guard 覆盖扩容、first-touch/zero、乘法和 reduction；并发或重入
  拿不到 guard 时，
  直接回退到原 `grouped-atomic`，且不接触静态 workspace；
- fixed close affinity 下由 group-local workers first-touch 自己的 forward vector；
- 对 real symmetric ABI，将每个存储的对角项恰好一次地放入 column-owned backward
  vector，避开无意义的 forward atomic；重复对角项仍逐项计数；
- `FUZZIFIED_VEC_VALIDATE_CSC=1` 的精度门会完整检查 CSC pointer 单调性和 row bounds，
  release 热路径只保留维数、端点和溢出保护。

N=9、`T=48`、`g=8` 的 workspace 精确 payload 仍为 `240,206,792` bytes。因此此 PoC
不宣称降低单次峰值；目标是减少重复 allocation/page-fault churn，并观察 warm-call
wall time/CPU utilization。workspace 常驻到 DSO unload；复制加载同一 DSO 或并发回退
会产生额外 workspace/scratch，性能和 HWM 必须通过 clean process 实测后才能晋级。

后续门顺序为：本地 synthetic/ABI/静态测试 -> 单路 N=8/N=9 高精度 reference 对比 ->
三路 baseline/grouped-atomic/grouped-reuse clean process HWM 与 CPU telemetry。根据当前
资源预检，三路 48-core 同节点测试需 144 物理核，可在 256-core 节点容纳；本阶段只准备
runner，不提交作业。MPI/IB 门继续延期。

## 6. 本地实现门结果

本分支已完成 `grouped-reuse`、benchmark 入口、单路 accuracy runner、三路 clean-process
runner 和测试契约。2026-09-08 收到提交授权后，已完成 N=8/N=9 direct accuracy 和
三路 clean-process 集群门；完整结果见
`O5_ROW_OWNER_SPMV_OPTIMIZATION_RESULTS_20260908.md`。本地 Git commit 仍未提交。

本机 WSL GCC `-O3 -fopenmp -Wall -Wextra -Werror` 编译及动态链接 synthetic 套件通过；
1/2/3/4/8/16 线程覆盖了 rectangular/symmetric、空列、超长列、未排序 rowid、重复项、
重复对角项、零 nnz/尾部空列和 `threads>nnz`。reference 使用 x86-64 extended
`long double` 累加；普通稀疏 cases 的最坏相对 L2 误差为
`1.4449194834190189e-16`，并发回退的大矩阵 case 为
`1.4899298239912683e-15`。并发测试观测到 `fallback_delta=1`；在
`OMP_THREAD_LIMIT=2`（requested team 大于 actual team）下全套仍通过。

CSC pointer 非单调、row 越界和 rectangular-symmetric 三种畸形输入都在 forked child
中被 `SIGABRT` fail-closed 拒绝。`dlclose` 后 `RTLD_NOLOAD` 确认 DSO 已实际卸载；重载后
fallback counter 重置并再次计算通过。

同一套件在 ASan+UBSan、`halt_on_error=1` 下通过，无 sanitizer 报告。Python 定向静态
契约 `18/18` 通过；修正本机沙箱临时目录权限后，完整 `o5_run` 回归 `108/108` 通过
（6 项按环境条件 skipped）。两个新 runner 的 `bash -n` 通过。成功测试产生的
`.local-test` 和 `.full-test-tmp` 编译/临时目录
以及已不再使用的 `.fuzzified-fortran-inspect` 临时上游源码克隆均已删除；没有删除开发
笔记、其他 worktree 的物理结果、checkpoint 或仍需诊断的失败产物。

这些结果证明的是 kernel/ABI synthetic 精度门，不等价于完整 O(5) N=8/N=9 物理计算。
在后续单路 N=8/N=9 reference、residual、简并子空间和 cache identity 门完成之前，不能
声称新路径与原始高精度物理谱完全一致，也不能声称 wall time、CPU utilization 或峰值
RSS 已改善。

首轮实现后独立审查曾给出 NO-GO，指出 mutex 同线程重入、fallback 绕过校验、Julia
validation 只打印不失败、溢出与实验拓扑保护不足。修正版已改用可重入失败的
`atomic_flag` RAII guard，把尺寸/CSC 校验放到 fallback 之前，为 Julia 增加 finite 与
`relative_l2<=1e-12`、`symmetry_defect<=1e-11` 的硬失败门，补齐相关溢出保护，并要求
clean triplet 单节点、每核一线程且清除 validation 环境，随后进入第二轮独立复核。

修正后的第二轮独立只读复核结论为 **PASS**：上一轮三个 P1 均已修复，没有剩余会阻断
“本地 PoC 门通过”的 P0/P1。此 PASS 不外推到尚未执行的 N=8/N=9 物理精度、HWM、
CPU utilization 或跨节点 MPI/IB 门。

## 7. 集群门后更新

最终成功作业为 direct validation 1101/1100 和 clean triplet 1111/1121。N=8/N=9
direct relative L2 为 `2.129e-16`/`2.300e-16`；clean grouped-reuse median matvec
为 `4.838 ms`/`59.781 ms`，相对 baseline 加速 `1.448x`/`2.714x`，48 核利用率
达到 `83.25%`/`87.44%`。N=9 HWM 仅下降约 `0.994%`，N=8 HWM 指标不支持下降，
所以本轮达成 CPU/速度目标，但没有达成可普遍外推的峰值内存目标。MPI/IB 未测试。

在该检查点，direct matvec 已达到机器精度，但 `grouped-reuse` 的完整 eigensolve
residual、完整简并子空间和 cache identity 仍待下一道非 MPI 数值门；该门现已在第 8
节完成。失败编排输出在诊断后、修正重跑前
精确删除；成功回归临时目录在通过后删除，成功证据与不可变部署保留。

## 8. 完整数值门、NUMA 门与后续决策

后续门已完成。baseline/grouped-reuse 对 N=6/N=7 各 fresh oversolve 128 态；按首个
共同完整能级簇边界接受 96/98 态。最大能谱差 `3.331e-16`/`4.441e-16`，最大
principal-angle sine `2.581e-8`/`4.470e-8`，所有逐态 H/L2/C2 residual 通过
`1e-6`。确定性 auditor 与独立复核均 PASS，但报告保持 `physical_accepted=false`。

N=9 的四格 NUMA 实验显示 one-close 为 `60.292 ms`，one-spread、two-close、
two-spread 分别慢 `36.395%`、`73.720%`、`81.986%`；two-spread 虽有最高 STREAM
`643.009 GB/s`，内核却最慢。因此发布配置固定 one-socket close，不能把增加 socket/
带宽作为本内核优化。

独立 B2 只批准先做 opt-in hot-row profile。v1 画像没有绑定生产内核的实际 OpenMP
team，且 writer/组内冲突模型存在偏差，因此旧 `28.927%` 不用于最终决策。修正后的
`whole-column-group-aware-v2` 在作业 1215 的真实 N=9/00m、48 核、group=8 上确认
`team_match=true`，且 `diagonal_entries + atomic_updates = nel`。在
`240,206,792` bytes 上限内，score coverage 为 `26.143%`、update coverage 为
`17.261%`，仍低于 60% 门，因此 hot-row
privatization 为 no-go，不进入实现。代码只保留默认关闭、`arithmetic_changed=false`
的 profiler；最终 DSO 的作业 1217 N=9 direct relative L2 为 `2.279e-16`，symmetry
defect 为 `2.879e-18`。本阶段最终没有
新增生产算术路径，MPI/IB 继续延期。
