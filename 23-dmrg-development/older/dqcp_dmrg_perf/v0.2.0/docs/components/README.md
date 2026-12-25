# SO(5) DQCP DMRG 组件库

v0.3.0 继续使用 `dqcp_dmrg/v0.2.0`。以下入口都从该目录出发。DMRG 是密度矩阵重整化群，MPS 是矩阵乘积态，MPO 是矩阵乘积算符。要找 **N≥7 的构型、全向量残差、粒子空穴宇称、独立稀疏参考**，先看 [验证组件](verification.md)。

| 我要做什么 | 首选入口 | 状态与边界 |
|---|---|---|
| 改模型或对称性映射 | [model.py](../../../../../main/v0.2.0/fsdmrg/model.py) → [ab.py](../../fsdmrg/ab.py) → [五扇区测试](../../../../../main/v0.2.0/tests/test_ab_small.py) | 模型与双 SU(2) 已用于 N=4–7，测试中的同源 Fock 对照只检验映射 |
| 真空和标量共用基底，流单独求 | [paired.solve、sweep](../../fsdmrg/paired.py) 和 [N=7 配置](../../configs/blind_N7.json) | 连续运行、升档和另起进程续算在 `9916a35` 通过 N=4–6，在 `0256e50` 通过 N07-01（原附件 N07-01.json） |
| 排查丢块、丢根或重启不一致 | 下文 KeepOne 和 [checkpoint.save、restore](../../fsdmrg/checkpoint.py) | N05-01（原附件 N05-01.json） 失败保留，开关对照（原附件 diagnostic-N05） 仅作诊断 |
| J 能量稳定但全态残差超限 | [diagnose_current.py](../../tests/diagnose_current.py) 与 [J 态公开诊断](verification.md) | 每块保留两个方向和末两扫 SVD 分开对照。原 N08-01 保持未通过，N10、12 不改冻结设置 |
| 求物理能量、标签及标度维数 | [paired.measure](../../fsdmrg/paired.py) → [verify_state.verify](../../fsdmrg/verify_state.py) → [current_dimension](../../fsdmrg/summarize.py) | [登记表](../../results_cluster/v0.3.0/trials.tsv) 中 N04-03、N05-02、N06-01、N07-01 是修复后独立样本 |
| 调度、续算对照、取耗时与内存 | [blind_trial.sh](../../scripts/blind_trial.sh) → [compare_blind.py](../../scripts/compare_blind.py) | 运行中只查封存状态，比较器会打开物理结果 |
| 多核、MKL、内存和等精度测试 | [perf_plan.py](../../tests/perf_plan.py) → [perf.sbatch](../../tests/perf.sbatch) → [perf_run.py](../../tests/perf_run.py) | 独立目录，仅开放 N=4–7。N≥8 可列出计划 |
| 逐键对比 Davidson 和 Block Lanczos | [局部回放](../../tests/local_eigs.py) → [KrylovKit 接口](../../tests/blocklanczos.jl) → [汇总](../../tests/local_eigs_report.py) | 仅限公开双根、串行 Tasked。保留相同算符和起点，统计各根残差及真实作用次数 |
| 多台机器共同扫描 | [perf_mpi.sbatch](../../tests/perf_mpi.sbatch) → [perf_mpi.py](../../tests/perf_mpi.py) → [perf_compare.py](../../tests/perf_compare.py) | 已公开 N=4 的功能对照（原附件 perf_N4.json），大 N 性能和 MPI 重启待测 |
| 复查旧算法或寻找替代实现 | 下文历史组件、[跨实现核验](verification.md) | 默认标为“源码”或“候选”，无对应实测时不外推到更大 N |

**检索**　在源码目录执行以下只读命令。首行搜任务和组件，次行定位调用方。复用前核对本次版本、活动配置和测试范围。

```powershell
rg -n '构型|KeepOne|MultiMPS|残差|宇称|续算|峰值' docs/components
rg -n 'sector_states|_expand|load_mps|TruncationTypes|GetEigensystem|sweep_max_' fsdmrg scripts tests
```

## 模型和驱动

- **四味半填充**　取 N 个球面轨道、2N 个费米子。[run.op_builders(N,g)](../../../../../main/v0.2.0/fsdmrg/run.py) 返回构造器字典，按键调用 `["H"]()`、`["L2"]()`、`["C2"]()` 得到含常数、一体、二体项的 `model.Op`。物理哈密顿量 `H=Hden−g Hpair`，接触赝势取 `[1.0]`。Python 轨道及味编号从 0 起，`model.orb(m,f)=4*m+f`，配对矩阵仅 `W[0,2]=W[1,3]=1`。不要再反对称化。角动量平方为 L²，SO(5) 二次 Casimir 算符 C₂ 的旋量、向量、伴随表示本征值分别为 5/4、2、3。
- **精确守恒量**　从 [TARGETS_AB](../../../../../main/v0.2.0/fsdmrg/targets.py) 取 `(twos_a,twos_b,two_lz)=(2s_A,2s_B,2Lz)`。调用 `ab.make_driver(N,*sector,scratch=path,n_threads=t,stack_mem=bytes)` 得到下文的驱动 `d`。真空和标量 S 用 `vacuum=(0,0,0)`，守恒流 J 用 `current=(2,0,2)`。驱动的 SAny 自定义量子数包括粒子数、A/B 两套 SU(2) 和 2Lz。每个轨道依次放 A=(味1,3)、B=(味2,4)，共 2N 站点。保留不同的 `CD` 与 `cd`、Lz 钩子和每个目标独立的进程与 scratch。
- **构造 MPO**　`mpo,report=ab.build_mpo(d,op,name=k,return_report=True)` 只接收 A、B 都为标量的算符。内置耦合树重构与 `FastBipartite`，记录 `gate_residual,n_terms,n_exprs`。重构门槛 1e−11 检查算符映射。波函数残差另算。流直接复用物理 H，双根另构造 `H+λL L²+λC C₂`，系数来自配置 `penalties`。旧 `TARGETS_AB["S"]` 只接 C₂，会漏掉与真空同为 SO(5) 单态的 L=2 应力张量竞争态。

## 双根、升档与续算

1. **入口**　`python -m fsdmrg.paired CONFIG TARGET FOLDER SCRATCH FREEZE_ID MODE` 是作业脚本内部接口。CONFIG 为 JSON，TARGET 为 `pair` 或 `current`，MODE 为 `full`、`prefix` 或 `resume`。SCRATCH 必须是新的路径。阶段写 `FOLDER/checkpoints`，结束写 `FOLDER/result.json`。盲测走下文调度入口。
2. **共同截断**　[原生 get_random_mps](https://github.com/block-hczhai/block2-preview/blob/v0.5.4/pyblock2/driver/core.py#L7859-L8007) 取 `tag="KET", bond_dim=M0, nroots=2, full_fci=cfg["full_fci"], dot=2`。检查 `ket.info.targets=[d.target]`、等权 `[0.5,0.5]`。各档把同一 MultiMPS 传给 `paired.sweep(d,ket,aux,cfg,m,noises)`，无外部真空投影。流用单根。每档偶数次扫描，末档再做两扫零噪声。等权截断只控制平均丢弃权重，不能推断各根等精度。
3. **KeepOne**　直接用 `sweep`。配置须显式设 `keep_one=true`。它借 [0.5.4 驱动](https://github.com/block-hczhai/block2-preview/blob/v0.5.4/pyblock2/driver/core.py#L4868-L4909) 的 `d.dmrg(...,n_sweeps=-1)` 完成初始化，给私有 `d._dmrg.trunc_type` 按位加入 `d.bw.b.TruncationTypes.KeepOne`，再初始化环境并 `solve`。仅按当前串行双站点路径验证。依赖私有接口，升级须重查。[原生截断](https://github.com/block-hczhai/block2-preview/blob/v0.5.4/src/dmrg/moving_environment.hpp#L3802-L3829) 在常规截断后补回当前各块的首个方向。不会凭空生成已经消失的块。实际键维数 `used` 可超过名义 M，同时查 `right_blocks`，块数相同也需留意块标签。
4. **局部本征问题**　先用 [多根 Davidson](https://github.com/block-hczhai/block2-preview/blob/v0.5.4/src/dmrg/effective_hamiltonian.hpp#L1750-L1790)。`thrds` 是局部残差平方阈值，`dav_def_max_size` 控制子空间，`lowmem_noise` 只修改噪声路径。[扫描停止条件](https://github.com/block-hczhai/block2-preview/blob/v0.5.4/src/dmrg/sweep_algorithm.hpp#L3096-L3105) 只比较最后一根。沿用 `tol=0`、固定扫描数并保存完整 `solver.energies[扫描][根]`。这些是辅助能量。逐态验收查 [物理测量](verification.md)。
5. **检查点**　`checkpoint.save(d,ket,root,identity,{"records":records})` 在扫描边界将公共张量、两侧基底、各根波函数、元数据及进度写入同一代。通过散列清单、`COMPLETE` 和目录改名发布。用 `ket,progress=checkpoint.restore(d,root,identity,nroots)` 读最新完整代，检查配置、冻结标识、目标、种子及规范中心。损坏代可回退，身份冲突拒绝续算。无代返回 `(None,None)`。恢复到独立 scratch，[load_mps](https://github.com/block-hczhai/block2-preview/blob/v0.5.4/pyblock2/driver/core.py#L7551-L7580) 默认单根，双根必须明确传 2。禁止用两个单根文件或指向归档的硬链接代替原检查点。

## 调度和性能记录

按 [冻结协议](../../scripts/blind_protocol.md)、资源约定（原附件 COMPUTE_DEFAULTS.md） 和 分阶段规则（原附件 AGENTS.md）。research-cluster 提交前用 `sinfo -N -o "%N %f %T %C %m"` 和 `scontrol show node NODE` 核实可分配的空闲物理核、内存和 `epyc9755`。只拆分既定工作量，串行部分按实际能力申请。保留 `--constraint=epyc9755`。[Slurm 参数](https://slurm.schedmd.com/sbatch.html) 可覆盖脚本头默认 2 核 8G。N=7 已按协议在提交时覆盖为每个预测或参考任务 4 核 16G，须核对实际分配，不能只改 JSON。

- **流程**　`scripts/blind_trial.sh ROLE FREEZE_ID CONFIG` 由调度器在独立试验目录调用。FREEZE_ID 是 `freeze.sha256` 本身的 SHA-256。先分别完成 `pair,current,pair_resume,current_resume`，续算角色以两个进程跑 `prefix→resume`。N=4–7 通过后用户指定 N=8、10、12 允许并行。各尺寸独立封存，四份封条齐全后仅在 `reference` 角色读取[单尺寸论文数据](verification.md)，不重算 ED。N08-01 的参考与揭盲脚本位于独立冻结的 amendment 目录，第四参数传 `amendment`。独立复核冻结内容、先后次序、封条和回执，获批后 `reveal` 一次性比较。封存期间只看状态、退出码、文件存在性和封条元数据。失败先确定影响并停受影响作业、核实停妥，保留日志与全部尝试。
- **分档计时**　[profile_scan.py](../../fsdmrg/profile_scan.py) 的 `python -B -m fsdmrg.profile_scan time FILE.time COMMAND ...` 从独立进程约每 20 ms 采样一次常驻内存，保留同名 `.rss`。仅在获准后执行 `python -B -m fsdmrg.profile_scan ROLE_DIR`。比较器已调用 `summarize(path,records)`，按 `phase_marks` 分开扫描和测量。高水位未增长时报告区间，采样可能漏掉短峰。Linux 进程采样与结束时内核统计可能不同，应分别保留。
- **时间和内存**　`timed` 对每阶段独立记录 `wall_s,peak_kib,exit`。[stats(role)](../../scripts/compare_blind.py) 对续算求和墙时、取进程峰值最大值。Linux 的 `ru_maxrss` 为 KiB，`records.rss_kib` 是进程截至当时的高水位。`cgroup_peak_bytes` 若存在是控制组峰值，单位字节。调度配额、block2 的栈大小均不可当实测峰值。
- **归因**　`iprint=2` 留逐键 `Ndav` 和分项计时。揭盲后先分 `dmrg_s` 和 `measure_s`，再看 `Teig` 求解、`Tprt` 扰动、`Tdm` 密度矩阵、`Tsplt` 分解及 `Tmve` 移动。`Tblk` 含子阶段，不能全部相加。`Torth` 未覆盖旧外部态的全部移动与分解。[Hmem/Wmem/Pmem](https://github.com/block-hczhai/block2-preview/blob/v0.5.4/src/dmrg/sweep_algorithm.hpp#L3184-L3193) 为有效算符、有效波函数和扰动态的局部统计，`last_sweep_sizes` 保存末扫元素计数。[双根 Wmem](https://github.com/block-hczhai/block2-preview/blob/v0.5.4/src/dmrg/sweep_algorithm.hpp#L2437-L2443) 已合计各根。默认 `SeqTypes.Tasked`，比较线程开销要固定精度和总任务量。

**实测边界**　N07-01（原附件 N07-01.json） 四个预测角色各有 234 条逐键 Davidson 迭代次数记录。双根连续运行的求解计时约 81.87 秒，测量计时约 35.25 秒。根据已揭盲阶段记录，追加末两扫前进程峰值为 675400 KiB。完成末两扫和全向量核验后的进程峰值为 3754408 KiB。两次采样间包含求解和核验，无法分离各自峰值。不能把后者视为纯 DMRG 峰值，也不能据此外推更大 N。

**扫描内存预测**　[estimate_scan_storage.py](../../tests/estimate_scan_storage.py) 复用 [block2 的 estimate_storage(info,2)](https://github.com/block-hczhai/block2-preview/blob/v0.5.4/src/dmrg/mpo.hpp#L165-L288)。在 Slurm 运行 `PYTHONPATH=. python -B tests/estimate_scan_storage.py CONFIG pair|current NEW_SCRATCH INFO_BIN ...`，只用已公开的 `*-mps_info.bin` 和同目录的 `F.MPS.INFO.*`，不读态振幅或能量。每次只传同扇区。返回字节数，`operator_bytes` 只计两站点算符浮点存储。场景 `scaled` 将现存分块按比例放大到名义 M 并取整，不减小已存维数。`plus_sectors` 另为每个缺失的可达量子数块增加一个方向。二者都不预测真实 Schmidt 权重。

- N08-01（原附件 N08-01.json） 连续双根与 J 分别扫描 931.47、116.19 秒，局部求解 864.70、48.52 秒。以末档元数据估计的 2.95、2.36 GiB 对照末扫 Hmem 为 2.95、2.35 GiB。升档时扫描 RSS 最高采样 5.29、5.22 GiB，约为末档算符量的 1.79、2.21 倍。采样与内核高水位略有差异。此点 J 残差超限，仅供性能诊断。
- N12 场景（原附件 storage_scenarios.jsonl）用历史真空 M=6000、S M=4500、J M=3000 元数据和新算符，双根共用算符，分别用真空、S 的分块作替代。按名义 M=6000，双根算符约 10.31–12.25 GiB，J 约 10.98 GiB。补齐可达块后分别约 10.87–12.95、11.65 GiB。按 N=8 的两种倍率分别外推约 18–23、24–26 GiB。考虑更大的初始开销、线程数和分块变化，按每作业约 25–30 GiB、规划范围 20–50 GiB 跟踪。范围没有概率含义，不能充当上界，不含单独的 QR 核验，暂不下调 288 GiB 配额。
- 集群保留 `dev-memory-shapes-01` 至 `05`。43514 初版把 MultiMPS 目标当作单根，已修为读取 targets。早期原分块估计（原附件 operator_storage.jsonl）来自 43515–43518。43519–43522 修订了多根互补秩和边界槽处理，最终采用 43523–43526。

**随轨道数变化**　作业 43529–43534（原附件 storage_scaling.jsonl） 在 research-cluster 比较三个尺寸的实际 MPO。省略 INFO_BIN 时，脚本只走 block2 的 `set_bond_dimension_fci` 和 `set_bond_dimension`，对名义 M=1000、2000、3000、4500、6000 给出相同分配规则的静态样本，不创建态振幅。若传入 INFO_BIN，再追加历史分块场景。下表单位为 GiB，只计有效算符，名义 M=6000。

| N | 最大算符通道数 | 默认分配，双根算符 / J | 历史真空 / S / J 分块归算 |
|---:|---:|---:|---:|
| 8 | 123 | 2.19 / 2.25 | 已揭盲双根与 J 实际最大内键 6443、5614，另见上文 |
| 10 | 185 | 5.03 / 4.98 | 7.63 / 8.50 / 8.42 |
| 12 | 259 | 5.29 / 5.16 | 10.31 / 12.25 / 10.98 |

每个算符通道只存储量子数相容的矩阵块。若左右两侧的块宽分布形状近似不变，内存按通道数与实际键维数平方的乘积估计。球面两体项的通道数在这里近似随 N² 增长。历史分块从 N=10 到 12 分别给出 1.35、1.44、1.30 倍。双根共享环境，表中真空与 S 两列不能相加。默认分配会随尺寸改变块数及分布，双根算符对应的默认实际最大键维数分别为 5574、6610、7687。以上均不是等精度下的内存拟合。

**并行能力**　第一批（原附件 scan_N7.jsonl） 和 扩展组（原附件 scan_N7_cores.jsonl） 用同一已揭盲 N=7 双根、g=0.957361、相同种子与精度，固定 18 扫。每项在不同空闲 EPYC 9755 上单次运行，均通过与原检查点的物理量对照。下表取扫描阶段，未含末态验证。迭代次数有变化，不能当作相同指令数的强标度测试。

| 物理核 | Davidson 最大维数 | 扫描秒 | 局部求解秒 | 扫描实测峰值 KiB |
|---:|---:|---:|---:|---:|
| 2 | 16 | 141.60 | 121.12 | 691364 |
| 4 | 16 | 81.68 | 63.71 | 708960 |
| 8 | 16 | 52.76 | 36.05 | 707684 |
| 16 | 16 | 41.81 | 25.19 | 787580 |
| 32 | 16 | 45.89 | 26.94 | 909956 |
| 64 | 16 | 44.05 | 25.44 | 1114028 |

4 核时将子空间改为 8 或 32，扫描用时分别为 120.21 和 82.85 秒。作业 43498 核实 `venv_block2` 的 SAnySU2 支持 OpenMP、Tasked、OperatorBatchedGEMM。16 核分配实际对应 16 个物理核，Global 和 Operator 都为 16，MKL 为 1。安装版缺少驱动所需的 `bw.brs.MPICommunicator`，无法直接将一次扫描分到多台机器。不同 N、目标和重启对照可独立调度。

## 局部本征求解

block2 0.5.4 的 [MultiMPS 入口](https://github.com/block-hczhai/block2-preview/blob/v0.5.4/src/dmrg/effective_hamiltonian.hpp#L1745-L1793) 在本项目的实对称、无度量设置中调用[预条件 Davidson](https://github.com/block-hczhai/block2-preview/blob/v0.5.4/src/core/iterative_matrix_functions.hpp#L866-L1173)。未找到直接切到 Block Lanczos 的选项。双根态平均仍由 block2 负责。

1. [回调](https://github.com/block-hczhai/block2-preview/blob/v0.5.4/src/dmrg/sweep_algorithm.hpp#L2445-L2485) 在原生求解前保存两列初态和对角。求解结束后，在同一键的有效哈密顿量仍有效时，用原生 Tasked 收缩队列重放。只接受无掩码和单一算符量子数。底层绑定和空描述符依赖当前版本，升级须重新验证。
2. 原生 `IterativeMatrixFunctions.davidson` 使用平方残差阈值 10⁻¹⁸。[KrylovKit 0.10.4](https://github.com/Jutho/KrylovKit.jl/blob/v0.10.4/src/eigsolve/blocklanczos.jl) 用宽度 2、名义子空间 16、绝对残差 10⁻⁹，QR 秩阈值 10⁻¹²。它[逐列应用算符](https://github.com/Jutho/KrylovKit.jl/blob/v0.10.4/src/factorizations/blocklanczos.jl#L39)，含首次类型探测。两者的工作区与重启策略不同。[Rust krylov 0.4.0](https://docs.rs/krylov/0.4.0/krylov/fn.block_eigsolve.html) 也是可选的重启块算法，需另接 LinearMap，未实测。
3. 在隔离目录用 [local_eigs.sbatch](../../tests/local_eigs.sbatch)，先按文件生成 `inputs.sha256`，再提交 `sbatch --constraint=epyc9755 -c2 tests/local_eigs.sbatch 4 replay`。仅支持公开 N=4–7。环境复用集群 Julia 1.11.7 和既有 depot，不安装包。输出为独立的 `local-作业号/local.jsonl` 及同目录的结果和检查点。
4. `replay` 逐键交替两种方法的先后，保持原生扫描轨迹。`seed` 逐键写入 Block Lanczos 双根，再由原生 Davidson 收尾，检查全态与物理能量。`space` 循环轮换各方法的顺序，复用 `perf_plan.cases`，增加 Davidson 24、32、48 和双根子空间重叠检查。每次单独计算两根的残差、正交误差及与原生两根的能量差。验算调用不计入求解成本。
5. [汇总脚本](../../tests/local_eigs_report.py) 接受成对的 replay、seed 作业号，或 `--space` 加独立作业号，在性能目录的计算节点运行。它同时读取固定的已公开 `../../v0.3.0/N08-01/pair` 计时。诊断文件及输入哈希在 research-cluster 的 `/work/example/dqcp_dmrg/perf-20261222/`。保留首次绑定失败 43561、收缩探针 43562–43563、只读缓冲区失败 43564。首组在 bl02，扩展组在 bl03。详见[优化清单](../DMRG优化清单.md)。

## 独立性能对照

[DMRG 优化清单](../DMRG优化清单.md) 跟踪已完成和待验证项目。N=7 五档测试（原附件 scale7-43560.json） 使用下方同一组件，提交版本 `87f997e`，作业 43555–43559，复核 43560。五档各测一次，均为共享节点。32 核扫描用时最短，16 核消耗的核时最少。早期 16 核更快的记录保留，需控制节点差异后复测。原始数据和审计脚本保存在 research-cluster 的 `/work/example/dqcp_dmrg/perf-20261222/scale7-01`。

research-cluster 的 `/work/example/dqcp_dmrg/perf-20261222` 存放独立版本 open01–03、audit01、运行日志、完整检查点及散列清单。未导入 ED 数据或盲测输出。每版在空目录放置 fsdmrg 源文件、scripts/compare_blind.py、tests/perf* 与已公开的小 N 输入，再执行 `sha256sum fsdmrg/*.py tests/perf* scripts/*.py configs/*.json > inputs.sha256`。Slurm 入口会校验该清单。测试按照项目约定使用 EPYC 9755 物理核。

- **OpenMP 和 MKL**　`python tests/perf_plan.py 7 --list` 列出案例。单机每个案例分别执行 pair 和 current。例如 `sbatch -c32 --mem=16G -t 04:00:00 tests/perf.sbatch 7 pair core32-mkl2`。总核数 T 取 16、32、48、64、96。MKL 为矩阵运算库，算符阶段的内部线程 B 取 1、2、4，`ab.make_driver(n_threads=T,n_mkl_threads=B)` 使用 T/B 个外层任务线程，其他阶段由 block2 调节。固定总核数和初始条件，核对 full.log 中的实际配置。
- **内存**　共用 core32 控制组，每次只改一项。Davidson 上限 16、24、32、48，临时目录使用共享盘、节点临时目录或 /dev/shm，扰动采用低、中、普通内存模式。检查点始终写在共享盘。tmpfs 需单独作业，确认挂载类型及容量，并结合 cgroup_peak_bytes 与进程峰值，缺少控制组统计时不宣称总内存收益。
- **等精度**　每个 M 从原始种子重跑相同升档前缀，保留最后两次无噪声扫描。完整日程为基线，`PYTHONPATH=. python -B tests/perf_compare.py BASE_PAIR BASE_J TEST_PAIR TEST_J` 比较各项。保留失败点。报告每档实际键维数 used 和通过检查的最低已测 M。KeepOne 会补回量子数块，实际维数可偏离名义 M。性能一致性仅供诊断，独立验收另需重启对照与冻结参考比较。

**跨节点**　现用 venv_block2 保持原样。隔离目录 mpi 使用 block2-mpi 0.5.4、mpi4py 4.1.1 和 Open MPI 5.0.11，见 [安装条件](https://block2.readthedocs.io/en/latest/user/installation.html)。wheel 的 libmpi.so 是链接脚本，隔离目录保留原件 libmpi.so.ld，将运行时链接指向同目录 libmpi.so.40。MKL 和 NumPy 等只复用原库。设置 `MPI_ENV=/work/example/dqcp_dmrg/perf-20261222/mpi` 并导出后，示例为 `sbatch -N2 -n2 --ntasks-per-node=1 -c2 tests/perf_mpi.sbatch pair`。固定总核数时另测单机 1×4 和 2×2。作业 43540 单独验证了集群 Open MPI 4.1.1 的 InfiniBand 链路。隔离版日志有 PMIx 的 psec/munge 组件警告，尚未确认 DMRG 实际网络传输方式。

**划分和复核**　复用 [ParallelRuleSimple.I](https://github.com/block-hczhai/block2-preview/blob/v0.5.4/src/dmrg/parallel_simple.hpp) 按最小站点分配整组自旋分量及共轭项，常数只在根进程保留。N=4 逐项重构检查分片总和，双根 260+140 项，J 为 236+116 项。每个目标全体进程共用一次局部求解、一个共享临时目录及一套 MPS。根进程写最后两档检查点，由独立的非 MPI 进程复用 paired.measure、verify_state 和物理 H。全量集合检查和单进程全构型测量限小系统，扩展前需改用可扩展审计和已核验的 QR 测量。

**2026-12-22 的 N=4 功能验证**　43542、43545 测 MKL，43543、43544、43546–43551 测 MPI，43552–43553 重复单机控制。43554 将全部八组（原附件 perf_N4.json）与首组单机结果对照。三能量最大差 3.56×10⁻¹⁵ 以内，Δs 最大差 2.67×10⁻¹⁵ 以内，全态最大残差 1.78×10⁻⁹ 以内。双机双根扫描为 3.56、5.59 秒，J 为 3.21、5.10 秒。计时按各档最慢进程取值，未计物理测量。节点有其他作业，重复间波动大。双机没有显示加速，不能外推到大 N。

## 历史组件和源码指纹

| 来源 | 可复用的部分 | 适用界限 |
|---|---|---|
| [v0.0.1 交接记录](../../../../pre-split/v0.0.1/docs/dqcp_dmrg_v001_conversation_report_zh.md)、[v0.0.2 operator_bridge.jl](../../../../pre-split/v0.0.2/src/operator_bridge.jl) | `build_model_terms(N,g)`、`operator_term_checks(model)`、`terms_to_opsum(terms)`，复查 QN 和常数项 | 旧 ITensorMPS 路线，部分文件仅在本机主工作区。两版同源 |
| [v0.1.0 spinfree.py](../../../../../main/v0.1.0/fsdmrg/spinfree.py)、[v0.2.0 run.py](../../../../../main/v0.2.0/fsdmrg/run.py) | `to_spinfree(op,N)` 返回常数、积分和往返检查。原单根入口保留 `sa2` 初始化与 `addition` 注入 | 对角 SU(2) 与双 SU(2) 不同。`sa2` 在初始化后拆根并用投影，不用于全程态平均 |
| [Schmidt 切分](../../../../../main/v0.2.0/tests/schmidt_symmetry_gain.py) | `schmidt_blocks(N,st,x,mcut)`、`multiplets(spec)`、`kept(mult,eps)` 评估单态截断 | 公开样本诊断。评估混合密度矩阵须保留同一切分的相对基底，不能合并两列谱 |
| FuzzySphereCore（原附件 solvers.jl）、SO5DQCP（原附件 SO5DQCP.jl） | 候选 `lowest_states(H;method=:iterative,nev=k,atol=a)` 是重启块 Rayleigh–Ritz，返回 `StateSet`。`build_sector(N;two_L,q1,q2)` 生成耦合角动量基 | 固定总 L 的基底不同于固定 Lz 的 Fock 位串。仅在相同精度实测显示局部求解占主导后评估替换。Block Lanczos 与态平均是两个独立选择 |

research-cluster 的根目录为 `/work/example/dqcp_dmrg/`。Python 3.9 环境 `venv_block2/lib/python3.9/site-packages/` 已核对 block2 0.5.4、NumPy 2.0.2、SciPy 1.13.1。安装版 `pyblock2/driver/core.py` 与 [上游 v0.5.4](https://github.com/block-hczhai/block2-preview/blob/v0.5.4/pyblock2/driver/core.py) 的 SHA-256 一致，前 12 位 `0f304a6e1c53`。未核验编译产物与源码的逐位对应。


