# o5_v0.0.3：扩大规模测算

本版基于 `o5_v0.0.2` 提交 `314ed22`，只增加规模测试入口和结果，不修改其哈密顿量、基底、prepared action 或库补丁。

固定物理条件：内部群 O(5)，`Ne=Norb=n`，`L=Q1=Q2=0`，`Nv` 偶数，`U1=.197, h1=-.0985`。**这仍不是纯 SO(5) singlet 块。** n 是轨道数，非内部群阶数。

`count_scale.py` 以整数 character 动态规划独立计数，不枚举全局 Fock 基底：

| n | 全局固定 M=0 维数 | 精确 L=0 维数 |
|---:|---:|---:|
| 6 | 8,772 | 284 |
| 8 | 822,516 | 10,442 |
| 9 | 8,579,544 | 75,622 |
| 10 | 94,887,906 | 619,436 |

执行示例（Windows、现有 Julia/缓存环境）：

```powershell
python ./o5_v0.0.3/count_scale.py
python ./o5_v0.0.3/supervise.py 8 spectrum --seconds 600 --memory-gib 8
python ./o5_v0.0.3/supervise.py 10 operator --seconds 600 --memory-gib 8
```

模式：`basis` 完成局域多重态及总 L 耦合；`operator` 再完成算符组装、prepared action 和作用核验；`spectrum` 再计算最低 12 态，用两种 block size、Krylov 维数和随机种子交叉检查。每一组解均直接对冻结内核核验原 H 残差；完整能量簇的低能子空间还比较主夹角。双运行一致性是收敛/重数的额外证据，**不是全谱完备性的独立数学证明**。

`scale_run.jl` 在每个阶段开始/结束写原子 TOML 检查点及 SHA256；成功阶段计时含其首次 JIT 成本，排除程序导入，不能与上一版热运行中位数直接比较。`solver_seconds` 仅计 eigsolve；`stages.solve_*` 还包含残差核验。当前谱模式的总时间包括两次求解和核验。

`supervise.py` 每秒测量子进程工作集、峰值工作集、private bytes、峰值 pagefile 和整机可用 RAM；达到任一上限时只终止自己启动的 Julia 子进程。这是采样保护，不是操作系统强制的分配硬上限；峰值计数能发现回落之前的短暂超限。默认时间 600 秒、进程内存 8 GiB、整机可用 RAM 下限 8 GiB。硬终止时 Julia 不能执行 finally，因此 **`.supervisor.json` 的停止状态优先于遗留 TOML 的 `running`**。未完成阶段的时间/内存须从监督采样解释，不得当作完整组装结果。检查点是阶段记录，不包含可续算的 Julia 对象。

每次启动先写新的 `run_id` 和 `running` 监督回执，异常/中断也写最终状态，避免复用同名旧成功回执。`n6_basis` 的一秒强制超时是这一失败路径的专门测试，不能当作 n=6 规模失败。初次 n=6/8 谱测试使用较早的监督脚本，两者正常完成、观测峰值远低于限制；后续大规模探测使用增加峰值检查和异常回执的版本。

结果保存在 `results/`，结论见 `RESULTS.md`。不提交集群作业；不对大系统的临界耦合做物理断言。
