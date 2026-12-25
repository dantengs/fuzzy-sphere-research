# 020 集群监控

改造自 `/nfs/work/researcher/fuzzy_sphere_cpu_refactor_20260914/cluster_monitor.py`。原脚本保留，020 独立部署于：

```bash
python3 /nfs/work/researcher/alpha_0.1.0_memory/alpha_0.2.0_final_20260921/cluster_monitor_020.py
```

默认显示当前部署的 N8/N9 单流程和 N10 六阶段 DAG。依据 `deployment.json` / `submission.json` 找任务与 telemetry，不再写死任务名或读取整个旧项目目录。其他由 `submit_dqcp_dag.py` 提交的任务可指定输出目录：

```bash
python3 cluster_monitor_020.py --root /path/to/dag/output
python3 cluster_monitor_020.py --watch 10
python3 cluster_monitor_020.py --json
```

`--watch` 只在当前终端刷新，Ctrl-C 结束；不创建定时任务或后台服务。脚本只读，不提交、取消或删除任务。

- CPU now：最近约10秒采样差分对应的忙核数；Avg 是进程启动以来平均忙核数。结束后使用 resources.json 中 child CPU 秒 / wall。
- Avg/use：平均忙核数除以申请的物理核数。Slurm allocation 的 cpu 可能包含 SMT 逻辑线程，不作为这个分母。
- 内存为十进制 GB；当前 RSS 与采样峰值分开显示。Slurm mem 是分配额，不是实际内存。采样可能漏掉短峰或重复统计共享页。
- 超过15秒未更新的采样不显示实时 CPU/RSS；已完成任务也不以最后一次采样冒充当前内存。运行时 CPU 差分受子进程退出影响，不代替最终 CPU 统计。
- 排队原因、`anchor_wait:stress` 等最新阶段和日志错误尾部直接展示。运行时间包含等待；已结束行显示被 measure.py 包裹进程的分钟数，完整数值在 JSON 中。
- `PROCESS_DONE` 仅表示资源报告退出0；marker 仅表示脚本写出阶段/分析/完整流程完成标志。监控不独立审计物理残差、简并和 KK/OPE，不据此宣布物理验收通过。
- DAG 每节点内存和耗时分别展示，不把同时运行的多个节点计作单节点加速。

2026-09-21 实机核对：识别2647/2648及2650–2655全部8条记录；N8/N9历史资源峰值4.349/22.459 GB与原记录一致；scalar/descendant等待stress时实时CPU约0，stress实际约235忙核。支持集群 Python 3.9，无第三方依赖。

2026-09-21 07:12：原监控命令默认切换到alpha_0.2.0_split_18868a7_20260921的2656–2665分段任务；查看原N8/N9及取消的旧N10可用--root指定alpha_0.2.0_final_20260921。
