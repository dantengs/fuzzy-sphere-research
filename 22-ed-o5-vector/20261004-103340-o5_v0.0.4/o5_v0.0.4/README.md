# o5_v0.0.4：历史调优共同耦合的真实 n=10 延拓

本版接续 `o5_v0.0.3`（`83decbf`）。物理 Hamiltonian 沿用 v0.0.2，不改耦合、填充或半径约定。目标为 `Ne=Norb=n`、`L=Q1=Q2=0`、`Nv even` 的完整块，尚未按全部 SO(5) 不可约表示 R 预分块。

## 耦合身份

固定 `U1=0.197, h1=-0.0985`，`H=H_density−U1 H_gradient+h1 H_field`，`R²=n`。

重新核查了历史全部40个原始网格点：该点是 N=6 的25点网格和 N=7 的15点网格各自 `cost_full` 的两轴内部最低点。目标函数使用外部 phi/S/T2 参考值，所以准确描述为 **N=6/7 历史 target-informed 网格调优共同点的固定耦合延拓**。它不表示 N=10 重新调优、连续参数最优或独立临界CFT验收。

`coupling_audit.md/json` 保存原始行、邻域、目标函数、模型规范比对和来源哈希。`couplings.toml` 绑定审计SHA；监督器和Julia入口都检查参数身份。旧四味DQCP数据已排除，不能用于普通六味O5对照。

## 新实现及正确性边界

- `basis_pruned.jl`：构基前删除不满足总粒子数奇偶的C段；随后按 `2l <= 2L+(n−k)(n−1)` 删除不可能进入目标块的局域多重态列。保留局域Fock行，不插入错误的算符中间态投影。
- `composite_cached.jl`：精确三角选择规则排除零9j；缓存其余9j，保持原来的BigFloat运算精度，最后才写入Float64角动量矩阵。改进连接表组装，使用原 CompOperator 数据结构。
- `threaded_action.jl`：把互不重叠的目标通道分派给工作线程，只复制小型tensor工作区，不复制完整输出向量。保持BLAS=1；单实例不可并发重入。

小规模剪枝测试覆盖N4/N6、非零Cartan电荷、奇反演和L=1；全谱最大差2.00e-15。原装配/缓存装配在小块上数值精确相等；最终N8集成测试进一步逐UInt64比较全部角动量矩阵。1/2/8线程action保持相同输出。

开发中发现 `float(d9j)` 返回BigFloat，而非Float64。过早缩为Float64会造成1ulp差别；已修正。早期`cached_tests.toml`的`bitwise_equal`字段实际对应Julia `==`检查，字面逐位证明以最终N8回执的 `angular_matrices_bitwise_equal` 为准。早期大缓存N8运行保存在 `diagnostics/before_triangle_filter/`，其代码快照与最终代码不同，不能混作最终基准。

收尾测试 `cached_tests_final.toml` 对小块也采用逐UInt64比较并检查有限性；`results/saved_states_validation.toml` 验证已保存的两组N10状态文件能实际反序列化，维数、参数和正交性正确。

## 执行

```powershell
& ./o5_v0.0.4/run_julia.ps1 ./o5_v0.0.4/pruning_tests.jl
& ./o5_v0.0.4/run_julia.ps1 ./o5_v0.0.4/test_cached.jl
& ./o5_v0.0.4/run_julia.ps1 ./o5_v0.0.4/test_threaded.jl
python ./o5_v0.0.4/supervise.py 8 spectrum --seconds 900 --memory-gib 16
python ./o5_v0.0.4/supervise.py 10 spectrum --seconds 7200 --memory-gib 24
```

使用已有v0.0.2锁定运行环境、Julia 1.11.7、8个Julia线程、BLAS单线程。局域native阶段请求8线程；matvec在1/2/4/8个worker中作短程实测后选择。只用于本轮工作负载，不把三次均值当作普适性能结论。

谱模式计算最低12态，采用两组独立初值与block/Krylov参数：`16/128`和`24/192`。每组检查原地串行prepared H残差和正交性；第一组另对原CompOperator检查基态残差。两组比较最低12态及未截断简并簇的子空间；这不是完整谱完备性证明。

`results/*.toml` 保存阶段回执，`.supervisor.json` 保存每秒资源采样及明确停止原因。监督为采样软限制，不能保证瞬时内存绝不越过阈值。采用24 GiB进程预算，并保留8 GiB整机可用RAM下限。

成功N10的每组本征态与实际使用的局域基底保存在 `results/n10_*_states.jls`，伴随SHA256。Julia序列化文件需同版本/同库类型环境读取。这些大文件保留在本地计算目录、由清单记录，不提交Git；报告不把未完成或受限退出当作求谱成功。
