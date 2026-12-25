# SO(5) 旧版 guarded 历史链原位验证

2026-12-12，ResearchCluster，使用已有的独立版验收工具回放旧轨迹。没有重做 Metropolis 接受判定、单粒子传播或 Green 收缩，没有读取 ED，未将原链复制到本地。原数据目录为 `/scratch/researcher/dqcp_cpp_release_20261212.XqXSzC/releasecheck/N{8,12}_r{0,1}/guarded`。

**6 条链全部通过。** Slurm 24033 在 epyc7j13-256-0 上于 16:16:51 至 16:18:31 运行，共 100 秒，终态 COMPLETED，退出码 0:0。共核对 9,520 链扫、2,160 个测量点、18 个场和 18 个块。所有被核验的字段都通过原有数值或字节精确相等检验。

| 批次 | 链 | 扫数 | 最高条件数场 | 最大 logdet 极差场 | 终场 |
|---|---:|---:|---:|---:|---:|
| N8_r0 | 0 | 1520 | 220 | 341 | 359 |
| N8_r0 | 1 | 1520 | 305 | 150 | 359 |
| N8_r1 | 2 | 1520 | 318 | 38 | 359 |
| N8_r1 | 3 | 1520 | 342 | 42 | 359 |
| N12_r0 | 0 | 1720 | 85 | 13 | 359 |
| N12_r1 | 1 | 1720 | 42 | 63 | 359 |

## 复现

[实际核验命令](legacy-24033.sbatch) 使用集群上原有的 `blindC-release/build/dqcp_cpu_fields`、`tests.legacy.rng_trace`、`frontend.config.tensors` 和 NumPy。运行前须确认没有禁用 Python assert，使用可写的独立临时目录和原始工具、数据源。脚本将重建的检查点字段放在临时目录，核验后自动释放。每个作业单任务，请求 1 CPU、2 GiB、上限 8 分钟，关闭多线程。Slurm 记账分配为 2 个逻辑 CPU。

```sh
sbatch --parsable --chdir=/scratch/researcher/dqcp_var_20261212.5jMCT9/legacy legacy-24033.sbatch
```

集群日志保存在 `/scratch/researcher/dqcp_var_20261212.5jMCT9/legacy/slurm-24033.out`。结果必须出现四个批次、六条链及最后的 DONE，另查调度器终态。附录保留本次原始标准输出，含工具 SHA-256、各批次 timing.json 和 execution.json 的 SHA-256。核验时逐一确认 checkpoint.npz、trace.npz、extra.npz 与其元数据中声明的 SHA-256 一致。另存的 `legacy_fields.py` 是独立草稿，未用于本次实测。

## 方法与边界

- 按原总片数、种子、任务名和链号生成每一扫的 PCG64 状态，与原有批次的联合 SHA-256 对比。N=8 每批两链，N=12 每批一链。解码器逐扫核对 PCG64 的四个状态字，按逐时间片接受位、集体接受记录和前一轮自适应后步长还原轨迹。核验局部最终步长与 checkpoint 完全相等，两类步长在热化结束后冻结。未重新推导热化阶段各次步长调整。
- 每链核验 360 个测量点的局部接受率和重权序列，按原测量顺序重算三个 120 点块的 14 类和，包括权重、能量、m²、八个自旋通道、单态两端一点量及两点矩阵。旧档的两端单态一点量在累加器内共用相同数据。自旋一点量、结构因子仅有原块和，未能逐样本复算。重权来自原记录，无独立的行列式或算符复测。首次作业 24032 在 N=12 第一批因 NumPy 批量归约改变加法顺序报错，权重和最大差 4.26 × 10⁻¹⁴。24033 改用原顺序累加，保留精确相等检查。
- 旧档没有所有测量的独立场摘要。每条链只对照编号 359 的终场和两类极值场的完整 binary64 字节。索引从 0 开始，极值场按生产扫数除以 2 再减 1。字段解码器不依赖测量几何，传入的单对占位端点不用于物理测量。结果只验证回放与存档相符，无法将这 6 条验收链当成新增的独立物理样本，也不验证新算符的信噪比。

## 作业 24033 输出

日志 SHA-256 为 `a655aba5ff4967f83fbaeb71a22c251364985231c21c2341a0c2714ff4c76356`。

```text
Installed tools da4a381ea3fcb9ea7d1bb6a29b6d3db3c9844c37d7ca38fb89bc0408cf7d2dbf 61b2015857c40da08a8c8bb5e2e63dbc81dc4d625d026c2c57c1a8feedc4ba0c
Auditing N12_r0 1e14f43985cc804c3f90c0164dd68a7ee7e56eebb30b355632380b6760d9d9cb b36eb4babfcc14c0364558ebc038ddad90d32a8c8a49d8bc1eb71d186a6e258a
Checked acceptance rates, steps, weights and blocks 14
RNG matched 1720
Matched final and extremal fields 0 {'max_condition': 85, 'max_cut_logdet_spread': 13}
Auditing N12_r1 be7888c4914e9d2d8cd15dc7a007614efed6f015f1679fb89b2003060321ef2d 68f2f2c7f23dc47d5eb2e84d139484c28c420c1e205560f5908df9a13a0b2a1b
Checked acceptance rates, steps, weights and blocks 14
RNG matched 1720
Matched final and extremal fields 1 {'max_condition': 42, 'max_cut_logdet_spread': 63}
Auditing N8_r0 407f83b61e94d1691faca9b89fedbee51d57c2bf5a642fe7c048b8122f01fd90 f904ba8578dbaae41ab143504e331820c42e26241921a65a373f4c79f9e4e472
Checked acceptance rates, steps, weights and blocks 14
RNG matched 1520
Matched final and extremal fields 0 {'max_condition': 220, 'max_cut_logdet_spread': 341}
Matched final and extremal fields 1 {'max_condition': 305, 'max_cut_logdet_spread': 150}
Auditing N8_r1 0616c897c1acd86511082056b2ec399c105d0c434c796821b29145beb40da57d dbe244d9806eb5ec8b7d41bd3d301970ce424acfda6376e0ae03d5822002be0f
Checked acceptance rates, steps, weights and blocks 14
RNG matched 1520
Matched final and extremal fields 2 {'max_condition': 318, 'max_cut_logdet_spread': 38}
Matched final and extremal fields 3 {'max_condition': 342, 'max_cut_logdet_spread': 42}
DONE
```
