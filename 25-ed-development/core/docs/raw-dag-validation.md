# 按 N 自动计算裸数据：实际验证

2026-09-15，已在 cluster-example 用 O5 和 DQCP 的 N=4 分别执行一次完整裸数据任务图。每个作业申请 2 个物理核、4 GiB、30 分钟，未指定分区或节点；提交器自动选择 `long,normal`。两批共 16 个作业全部正常退出。

```mermaid
flowchart LR
    B[共同局域最高权基底] --> S[L0 标量谱]
    B --> D[L1 后裔谱]
    B --> T[L2 应力候选谱]
    B --> V[带电 L0 向量谱]
    S --> G[原始生成元矩阵元]
    D --> G
    S --> O[原始向量插入矩阵元]
    V --> O
    S --> C[裸数据完成]
    D --> C
    T --> C
    V --> C
    G --> C
    O --> C
```

图中的后裔/应力等名称是扇区用途，不表示已经通过后处理完成共形态认定。KK 投影、生成元拟合和 OPE 分析不在任务图中。

| 检查量 | O5 | DQCP |
|---|---:|---:|
| 作业编号 | 2371–2378 | 2379–2386 |
| 完成清单 / exitcode=0 作业 | 8 / 8 | 8 / 8 |
| 基底作业开始至汇总结束 | 217.859 s | 215.428 s |
| 四个谱作业同时运行的重叠时间 | 60.457 s | 68.366 s |
| 单作业最大采样 RSS | 0.725 GiB | 0.777 GiB |
| 发布窗口最大 H 残差 | 1.215e-15 | 1.544e-14 |
| 发布窗口最大 C2 残差 | 3.763e-12 | 2.037e-12 |

这些是小尺寸功能性实测，进程启动占明显比例，不能用来宣称大 N 加速比。

O5 标量和后裔均由 8 态自动增长到 16 态，请求至少 6 态时实际发布 7 态，以完整保留边界简并簇，并保存其余 9 个 guard。向量空间维数只有 9，自动求到全空间；DQCP 的小空间也按同一代码处理。没有任何按 N 修改物理公式的分支。

## 独立测试与恢复

- 原统一物理回归 470/470 通过：`results/validation_raw_integration_regression.log`。
- 自适应窗与不倒退恢复 17/17：`results/validation_raw_window.log`。
- 冻结局域基底后，真实跨 Julia 进程坐标/矩阵元对照 21/21：`results/validation_raw_coordinates.log`。测试刻意改变有效局域基底相位，验证恢复不依赖重新 SVD 恰好取到相同相位。
- 调度器 9/9 测试同时在 Windows 和 Linux 通过。包括真实账户存在无关同名作业时的过滤、依赖关系、增加执行预算恢复、避免重复提交与 `--mem 0` 支持。
- 最终提交器在真实集群对已完成的 O5 批次执行 `--resume`，复用全部八个阶段，没有新增作业。运行中恢复的逻辑另由模拟 Slurm 测试覆盖。

## 部署与数据

实际 16 个计算作业使用隔离目录 `deployments/raw_dag_20260915_v2`，代码包 SHA256 为 `0eaad30d34a8f505dc5a61adfa1de0f4fd3c3d6aad0d09182ac3771ce46033d4`。

最终推荐入口是：

```text
/nfs/work/researcher/fuzzy_sphere_cpu_refactor_20260914/deployments/raw_dag_20260915_v3/cluster/submit_raw.py
```

v3 增加调度器对无关同名作业的过滤、整节点内存参数支持及对应测试；科学计算代码与 v2 相同。最终代码包 SHA256 为 `c002054b302c2c22cec15b44cbcd7f8f252066247220afd7310fc6d1e430107c`，已离线准备依赖。256 核、整节点内存、指定 `example-node-384-0` 的配置只做了提交计划预览，没有启动新的大尺寸计算。

集群裸数据位于 `/nfs/work/researcher/fuzzy_sphere_cpu_refactor_20260914/results/raw_dag_n4_20260915/{o5,dqcp}`。完整 JLS 数据已下载至 C 盘暂存区 `results/cluster_raw_n4`；Git 保存小型清单、配置、作业记录、日志和 CPU/RSS 采样，汇总为 `results/raw_dag_validation.json`。

使用方式及数据字段见 [提交说明](raw-submit.md)。默认四个 sector 延续此前 N8 验证的低能计算范围，不代表全部 Hilbert 空间。单 sector 的 256 核加速、按任务内存自动选择最优核数及更大的物理窗口收敛仍属于后续工作。
