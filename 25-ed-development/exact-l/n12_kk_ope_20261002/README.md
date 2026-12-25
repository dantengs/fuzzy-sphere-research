# N12 固定耦合 KK 和 OPE 后续任务

2026-10-02北京时间20:31:04提交的 **Job3062** 已按后续CPU优化要求在产出N12后处理检查点前取消，Linux N4/N6门槛已通过，现场保留。**当前任务为 Job3063（线程测试）及 Job3064（依赖测试成功的生产后处理）**，20:43:59提交，指定空闲`example-node-1536-0`独占。96物理核、1450G内存、1350GiB进程RSS保护；测试时限3小时，生产时限3天。构造BLAS线程数由同节点实测选择，冻结复合算符matvec继续按原实现暂设BLAS=1再恢复。

固定N=12、g=0.9753477137817606；不做耦合扫描、调优或连续极限外推。所有谱计算仍使用`Zhou_v0.0.3-freeze`普通Lanczos，不使用独立研究中的LockedLanczos修复版。

## 已完成的准备及验收

- 复用Job3059的41个源态及完整段基底；在新输出根的`inputs/source`建立只读使用的硬链接快照以保护输入不受原路径移除影响。
- N4实际原始和扩展目标谱、00KK及01当前流KK、Gamma2的raw/projected OPE数值通过独立CSV/TOML复算，14,361项检查通过。最高源态若没有严格目标窗守卫，明确标记排除，不以测试通过冒充全覆盖。
- 半整数扇区N4/N6实际测试通过：f_phi_phi_J=0.7343328726998971/0.7504299632109159；f_phi_phi_T14=1.1014564638818607/1.151548928698046，复现既有参考。修正了新适配器调用CompOperator时使用SubArray的不兼容，未修改冻结库。
- 对全局能窗、缺角动量、经全局窗证明的空C2通道、三角权重、不同目标相位和μ歧义分别测试。采用H残差确定strict-lowering容差，避免不同求谱中同一能级微小偏移造成伪lowering。
- Julia/Python/bash语法、冻结文件逐字节身份、全部部署清单已检查。生产节点会再运行N4/N6完整小尺寸门槛。

## 自动执行顺序

1. Linux节点小尺寸验收。
2. 从原41态先提取可用00KK及phi-phi-S/T14/stress原始与投影后有限N估计。
3. 保持原41态不变，新增目标谱：00的L0/1/2/3及01的L0/1/2，各请求24态。检查源态上方的全局目标前沿与边界间隙；不足时在独立目录扩至40态，不调g。
4. 以原41态为源做00的L0/L1/L2和01的L1 KK；保留Q、像Gram、每条边的原矩阵元、输入SHA、能窗和未解决身份。
5. 独立Python验收器重建K2、Q投影、能量、OPE及其归一化，并要求41个原始源态均有数值能窗覆盖。
6. 新增半整数(.5,.5) L0/L1谱，维数28,586,486与85,263,014；提取phi-phi-J，并用另一T14分量核对整数扇区归一化。
7. 汇总四个raw有限N OPE及独立的KK投影OPE文件，保存验收和资源记录。

完整流程成功时写`results/final_summary.json`及`final_raw_ope.csv`。这仅代表有限N数值流程完成，不是精确CFT认证；物理宇称、同表示的重复副本及窗口外谱仍有独立物理边界。

## 路径

- 当前远端根：`/nfs/work/researcher/ZhouN12KKOPE_20261002_cpu`。旧3062现场：`/nfs/work/researcher/ZhouN12KKOPE_20261002`。
- 原始输入：`inputs/source`。
- 阶段结果：`results/initial_post`、`results/full_post`、`results/current_kk`。
- 目标谱及half：`checkpoints/targets_k24`或`targets_k40`、`checkpoints/half`。
- 阶段资源：`telemetry/*.tsv`及`*.json`，包含最终child-tree CPU秒数、墙钟、平均忙核数及单进程最大RSS。
- 本地部署：`code/deployment.sha256`；回执：`receipts/submitted.txt`。
- 独立验证器依赖的numpy2.2.6 Linux wheel仅解压在该任务runtime中，来源SHA记录于`runtime/numpy_receipt.json`，不改变集群全局Python环境。

不持续轮询，不创建自动监控；断点按阶段保留，完成与失败可通过日志/回执复查。

## 线程测试及历史资料

Job3063使用同一冻结包、同一N12基底，取s=0和s=1两个段中最大的基底矩阵，保持完整Fock行数及目标列数，仅将测试源列限制为128。局域密度相互作用来自GetDenIntTerms(12,2)。分别测试原OpMat对这些真实源列的作用，以及目标基底伴随与同一算符像的稠密收缩。

原生worker与BLAS线程分别扫描1、4、8、16、32、64（1为基线），按正反顺序两遍，每项预热后测三次。验证完整测试输出与单线程参考的相对误差<1e-10，记录墙钟、CPU秒数、平均忙核数及整个阶段峰值RSS。生产构造阶段选择两组BLAS收缩聚合中位时间最快值5%以内的最小线程数。原生worker扫描仅提供诊断，不把它冒充完整CompOperator Hx扩展测试，也不由该抽样直接宣称端到端加速比。

历史依据：

- `.agent-worktrees/Zhou_v0.0.3/Zhou_v0.0.1/bench_so5_n10_256/README.md`：同输入、预热、正反顺序、完整输出比对；N10 Hx在64worker附近最快，128/256较慢。其结果不能替代本次段算符BLAS测试。
- `phase_memory_n11/RESULTS_N11_ABC_3013_3020.md`：早期C同时改变两文件，有性能归因混杂。
- 本次补收的`receipts/historical_cprime/`：后续Job3040的C′仅改变seg_operator，comparison及source_gate均accepted；H/C2全向量对照通过，墙钟11:31.16，峰值19038652KiB，CPU27044.75秒。这支持分片作为后续候选，但本次仍不修改冻结包。
- `docs/alpha_0.1.0_多核并行性能审查_20260921.md`：区分构造与作用、区分Julia与BLAS线程，避免嵌套过度并行，同时记录wall/core-seconds/内存。

## Job3059资源回顾

总墙钟31:18:44。全部已保存/proc监测中，主求谱进程最终VmHWM为638.3217GiB。Slurm在2026-10-02 10:35运行中曾报告709.2920GiB，因此作业层面峰值至少达到此数；最终Slurm MaxRSS未保存，不能把638.32GiB当成作业整体峰值。

3059的最终CPU累计量未保存，且集群关闭sacct storage，完成后任务记录被清理；无法准确恢复全程平均CPU。运行23:06:37时，已观测累计713251 CPU秒，对96物理核的累计平均为8.9302%。这是部分运行窗口的实测值，不是最终全程值。本次新包装器已补上最终CPU记录。
