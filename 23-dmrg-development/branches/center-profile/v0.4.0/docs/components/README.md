# v0.4.0 组件库

开发前同时核对 [v0.3.0 组件库](../../../../../main/v0.3.0/docs/components/README.md) 和 [可开发项目](../可开发项目.md)。轨道站点有四个费米子模式，局域 Fock 空间维数 16。这里的约化只适用于半填充、总 Spin(5) 单态和总轨道磁量子数为零的实双根。

| 需求 | 可复用入口 | 本版验证及限制 |
|---|---|---|
| J、T 高档父态换点，单站点起步 | [复现入口](../../../../../main/v0.4.0/scripts/jt_onesite/README.md)、[完整比较](../../../../../main/v0.4.0/results_cluster/jt_onesite/README.md) | 双 SU(2) 单根，无投影。N=10 从 0.9437 换到 0.9441 后，单站点起步再严格双站点往返、独立 QR，顺序总用时降低 21.38%。两态首轮真能量均有回升，须保留严格复核。 |
| Tμν 检查点只读四个标量 | [独立入口](../../../../../main/v0.4.0/scripts/spin5_t_readout/README.md)、[AB 与 Spin 转换](../../../../../main/v0.4.0/scripts/spin5_t_readout/measure.py)、[同末态对照](../../../../../main/v0.4.0/results_cluster/spin5_t_readout/README.md) | N=6、8、10 公开 T 末态测 ⟨H⟩、⟨P⟩、⟨L²⟩、⟨C₂⟩。Spin 原生 8 线程版本 N=10 用 37.27–37.42 秒，峰值 10.86–10.87 GiB。没有全态残差，原独立 QR 核验保留。 |
| Tμν 单根跨耦合热启动 | [独立入口](../../../../../main/v0.4.0/scripts/spin5_t_warm/README.md)、[两种检查点](../../../../../main/v0.4.0/scripts/spin5_t_warm/warm.py)、[实测重放](../../../../../main/v0.4.0/scripts/spin5_t_warm/review.py)、[匹配误差](../../../../../main/v0.4.0/scripts/spin5_t_warm/response.py) | 只读原 T 公开父代，先验证固定态线性变化，再做同档两次往返和独立末态核验。仅 N=6、8、10 三个换点。不可将此试验读数当成新的定标根 |
| 四态定标中单换 T | [密封预测](../../../../../main/v0.4.0/scripts/t_matching/predict.py)、[同点复查](../../../../../main/v0.4.0/scripts/t_matching/confirm.py)、[独立标量复算](../../../../../main/v0.4.0/scripts/t_matching/scalars.py) | 仅使用 DMRG 记录，保持真空、S、J 不变。N=10 热启 AB 和 Spin 在共同确认点均过 10⁻⁴，收紧到 10⁻⁵ 会改变判定。两个新根只是插值。见[复测与截止敏感性](../../../../../main/v0.4.0/results_cluster/t_matching/README.md) |
| Tμν 单根独立试验 | [启用与结果](../../../../../main/v0.4.0/scripts/spin5_t/README.md)、[独立组装](../../../../../main/v0.4.0/scripts/spin5_t/stage.py)、[检查点核验](../../../../../main/v0.4.0/scripts/spin5_t/recheck.py)、[迁移复查](../../../../../main/qa/spin5_t/readback.py) | 仅在隔离目录使用内部 Spin(5) 单态和轨道 Lz=2。N=6、8、10 只试过单个耦合的冷启。不可将 AB 罚项设零替代该边界。生产双根不加载这套模块 |
| 模型、规范及费米符号 | 旧版 [model](../../../../../main/v0.3.0/fsdmrg/model.py)、[spin5](../../../../../main/v0.3.0/fsdmrg/spin5.py) 和 [channels](../../../../../main/v0.4.0/spin_dmrg/channels.py) | 旧版固定位形依赖显式半链构型。本版按前后缀维护二体项和互补算符，C₂ 在单态内消失 |
| 单轨道融合与换树 | [fusion](../../../../../main/v0.4.0/spin_dmrg/fusion.py) 的 channels、irreps、fuse、recouple | 用有理递推固定 Spin(4) 分支归一化。双占据的标量通道先于矢量，简并时保留全部通道。见 [test_fusion](../../../../../main/v0.4.0/tests/test_fusion.py) |
| 约化算符递推 | [environment](../../../../../main/v0.4.0/spin_dmrg/environment.py) 的 Block.grow 是小规模参考，[fastenv](../../../../../main/v0.4.0/spin_dmrg/fastenv.py) 的 grow 为实算 | frames 同时投影两腿，inputs 只投影输入。原始算符通道按站和方向缓存，溢出区独立。见 [test_fastenv](../../../../../main/v0.4.0/tests/test_fastenv.py) |
| 物理作用及局部解 | [action](../../../../../main/v0.4.0/spin_dmrg/action.py) 的 prepare、image，旧版 [native_gemm.Plan](../../../../../main/v0.3.0/tests/native_gemm.py)，[davidson](../../../../../main/v0.4.0/spin_dmrg/davidson.py) | 复用 block2 的 Olsen 求解器和 MKL 路径，另算两次实际残差。image 会保留两轨道可达的全部输出。见 [test_action](../../../../../main/v0.4.0/tests/test_action.py) |
| 双根截断与扩充 | [truncate.select](../../../../../main/v0.4.0/spin_dmrg/truncate.py)、[expand.directions](../../../../../main/v0.4.0/spin_dmrg/expand.py) | 参考旧版 native_basis、residual_spaces。直接做奇异值分解，记录每根损失。残差捕获量属于局部窗口，不能代替全态测量 |
| 初态与整扫 | [seed](../../../../../main/v0.4.0/spin_dmrg/seed.py)、[sweep](../../../../../main/v0.4.0/spin_dmrg/sweep.py) 的 Sweeps、transport、end_sites | 随机、投影满壳层、投影满壳层及其物理响应。保留可达扇区以防两站局部更新无法访问。见 [test_seed](../../../../../main/v0.4.0/tests/test_seed.py)、[test_response](../../../../../main/v0.4.0/tests/test_response.py) |
| 运行与恢复 | [run](../../../../../main/v0.4.0/spin_dmrg/run.py)、[checkpoint](../../../../../main/v0.4.0/spin_dmrg/checkpoint.py) | 复用旧版摘要和代次工具，单写入者。只在扫完后发布，可换截断上限，禁止静默换模型、源代码、初态、线程数和扩充配置。[test_resume](../../../../../main/v0.4.0/tests/test_resume.py) 包括重启及损坏回退 |
| 全态核验与公开比较 | [verify](../../../../../main/v0.4.0/spin_dmrg/verify.py)、[stream_verify](../../../../../main/v0.4.0/spin_dmrg/stream_verify.py)、[baseline](../../../../../main/v0.4.0/tests/baseline.py)、[compare_scan](../../../../../main/v0.4.0/tools/compare_scan.py) | 无截断分回双 SU(2)，使用旧版 verify_reduced 与物理 H、L²、C₂、粒子空穴算符。校验在独立进程完成，比较器不参与求解。见 [判据](../../../../../main/v0.4.0/docs/benchmark.md) |
| J 和应力张量 T 的独立能级 | [单根作业入口](../../../../../main/v0.4.0/scripts/n10_jt/run.py)、[Slurm 作业](../../../../../main/v0.4.0/scripts/n10_jt/job.sbatch) | 使用 v0.3.0 双 SU(2) 扇区，不走本版原生双根。J 直接解 H，T 解 H + 8 C₂，再分别量 H、L²、C₂。N=6 已通过独立占据基底对照，N=10 首轮能隙与 ED 相差 41.75、32.59 ppm，未通过严格全态验收。详见[作业与验收记录](../../../../../main/v0.4.0/results_cluster/n10_jt/README.md) |
| 小尺寸能隙收敛 | [双初态取样](../../../../../main/v0.4.0/scripts/small_convergence/sample.py)、[校准与回放](../../../../../main/v0.4.0/scripts/small_convergence/assess.py) | 双 SU(2) 单根，N=6、7 校准，N=8 留出。能隙目标与全态验收分开，见[反例和成本](../../../../../main/v0.4.0/results_cluster/small_convergence/README.md) |
| 两端定标与确认 | [冷启动](../../../../../main/v0.4.0/scripts/coupling_n6/states.py)、[矩阵元](../../../../../main/v0.4.0/scripts/coupling_n6/project.py)、[求根](../../../../../main/v0.4.0/scripts/coupling_n6/predict.py)、[ED 评分](../../../../../main/v0.4.0/scripts/coupling_n6/score.py) | 复用双 SU(2) 分块、SciPy 的三次 Hermite 和广义本征求解，N=6 完成[三种方法对照](../../../../../main/v0.4.0/results_cluster/coupling_n6/README.md)。其中小空间投影尚未用于 N=10 新耦合求解 |
| 四态并行定标及独立复算 | [配置](../../../../../main/v0.4.0/scripts/calibration/cases.py)、[双根](../../../../../main/v0.4.0/scripts/calibration/pair.py)、[J/T](../../../../../main/v0.4.0/scripts/n10_jt/run.py)、[读档](../../../../../main/v0.4.0/scripts/calibration/measure.py)、[求根](../../../../../main/v0.4.0/scripts/calibration/match.py) | 真空与 S 复用原生 Spin(5) 双根，J 和 T 分开求解。两端相同随机流，确认点换种子，Hermite 插值与独立 Brent 法互检。对照 [N=6](../../../../../main/v0.4.0/results_cluster/calibration_n6/README.md) 和 [N=10](../../../../../main/v0.4.0/results_cluster/calibration_n10/README.md) |
| 小步换耦合与动态扫数 | [控制](../../../../../main/v0.4.0/scripts/fastg/policy.py)、[波函数转移](../../../../../main/v0.4.0/scripts/fastg/move.py)、[保留档位](../../../../../main/v0.4.0/scripts/fastg/caps.py)、[同档换点](../../../../../main/v0.4.0/scripts/fastg/step.py) | 复用既有检查点、双根整扫、物理期望和[辅助能量交叉比较](../../../../../main/v0.4.0/scripts/physics_jt/support.py)。[短程试验](../../../../../main/v0.4.0/results_cluster/fastg/README.md)仅给有限精度候选 |
| 定标误差与资源核对 | [能量分项](../../../../../main/v0.4.0/scripts/calibration/budget.py)、[单扫覆盖](../../../../../main/v0.4.0/scripts/calibration/scans.py)、[并行进程驻留内存](../../../../../main/v0.4.0/scripts/calibration/resources.py)、[路径对照](../../../../../main/v0.4.0/scripts/fastg/overview.py) | 只读已完成的测量、输入摘要、Slurm 终态和逐秒采样。区分同点 ED 偏差、定标位移和两者之和 |
| 四态定标加速 | [双根边界读数](../../../../../main/v0.4.0/scripts/calibration_speed/boundary.py)、[旧斜率与单端修正](../../../../../main/v0.4.0/scripts/calibration_speed/predict.py)、[提前换点和用时](../../../../../main/v0.4.0/scripts/calibration_speed/slope.py) | 原生双根只在末两站取值，按需补测密度项。N=6、8 原地往返，N=10 恢复旧态，见[实测与成本回放](../../../../../main/v0.4.0/results_cluster/calibration_speed/README.md)。预测不进入独立验收 |
| 低尺寸外推与定标 | [三点](../../../../../main/v0.4.0/scripts/cal12/launch.py)、[四点](../../../../../main/v0.4.0/scripts/cal14/fit.py)、[小尺寸核对](../../../../../main/v0.4.0/scripts/cal14/low.py)、[通用输入](../../../../bond-budget/v0.4.0/scripts/cal14/plans.py) | 复用现有双根、双 SU(2) 单根、ED 扇区。明确区分公开值、拟合中心与实算候选 |
| 有限尺寸定标起点 | [历史三项式和偶数递推](../../../../../main/v0.4.0/scripts/cal14/forecast.py)、[历史记录回放](../../../../../main/v0.4.0/scripts/cal14/prior_eval.py) | 复用 [ED.csv](../../../../../main/v0.4.0/scripts/cal14/priors/ED.csv) 和 [fit.csv](../../../../../main/v0.4.0/scripts/cal14/priors/fit.csv)，先截取更小尺寸再预测，显式列出误差放大系数。只读，不包含求解和提交 |
| 标量随耦合的响应 | [两端预测](../../../../../main/v0.4.0/scripts/cal14/scalar.py)、[独立留出检验](../../../../../main/v0.4.0/scripts/cal14/response.py)、[在机复核](../../../../../main/v0.4.0/scripts/cal14/evidence.py)、[归档复核](../../../../../main/v0.4.0/scripts/cal14/ledger.py) | 复用物理能量和斜率汇总、SciPy Hermite 及独立求根。记录每个测试点的标量维数、T 匹配量和各自的量子数与收敛判据 |
| 逐耦合内存和升档成本 | [ledger.memory_rows](../../../../../main/v0.4.0/scripts/cal14/ledger.py)、[N=12 图表](../../../../../main/v0.4.0/scripts/cal14/plot_n12.py)、[原始收据和结果](../../../../../main/v0.4.0/results_cluster/calibration_n12/README.md) | 用原始 g 和作业号归并，分别报告标准档、升档与跨作业时间重叠。区分同档漂移、插值误差和同点换键维漂移 |
| 按通道加精 | [跨点或同点升档](../../../../../main/v0.4.0/scripts/cal14/advance.py)、[T 预处理](../../../../../main/v0.4.0/scripts/cal14/relax.py)、[扫数选择](../../../../bond-budget/v0.4.0/scripts/cal14/solve14.py) | 父代摘要、角色、键维和 g 在恢复前复核。临时降低 C₂ 只用于改善初态，进入定标前恢复原系数再测量 |
| T 态高角动量诊断 | [同父代](../../../../../main/v0.4.0/scripts/t_angular/trial.py)、[冷起](../../../../../main/v0.4.0/scripts/t_angular/cold.py)、[复核](../../../../../main/v0.4.0/scripts/t_angular/score.py) | 重用双 SU(2) 单根分支与能量测量。N=6、8 对照内部惩罚、角动量、噪声、键维和局部求解设置。见[四扫冷起与同父代恢复](../../../../../main/v0.4.0/results_cluster/t_angular/README.md) |
| 物理结果与成本核对 | [重叠](../../../../../main/v0.4.0/scripts/calibration/overlap.py)、[Tcc 参考](../../../../../main/v0.4.0/scripts/calibration/reference.jl)、[同点和分别定标](../../../../../main/v0.4.0/scripts/calibration/compare.py)、[误差分解](../../../../../main/v0.4.0/scripts/calibration/budget.py)、[资源](../../../../../main/v0.4.0/scripts/calibration/resources.py)、[逐档计时](../../../../../main/v0.4.0/scripts/calibration/scans.py) | 先锁定 DMRG 结果再对照 ED。保留三路重叠和单态量子数。用 Slurm 起止时间与每进程 RSS 区分总工时、并行用时和峰值 |
| 旧检查点的配对项与截断诊断 | [固定态测量](../../../../../main/v0.4.0/scripts/coupling_n6/observe.py)、[数据整理](../../../../../main/v0.4.0/scripts/coupling_n6/response_table.py) | 复用原生 Spin(5) 环境、双 SU(2) 测量和旧版线性外推。仅支持开放样本 N=6、10。核对源散列与指定代次，见[斜率和外推误判](../../../../../main/v0.4.0/results_cluster/response_table/README.md) |

保留 v0.3.0 的依赖与来源标注。源码直接导入旧版，发布时须同时提供对应的旧版组件。缓存重放诊断 [fastenv_replay](../../../../../main/v0.4.0/results_cluster/fastenv_replay/README.md) 对应集成之前的版本，脚本会在独立进程内切换实验选项。

## 成本研究

[短扫记录读取](../../../../../main/v0.4.0/scripts/sweep_budget/records.py)复用相同耦合的检查点历史，按作业和扫描代次去重计费。[单端切线与差分校正](../../../../../main/v0.4.0/scripts/sweep_budget/replay.py)按能级先预测，再读取同一耦合处的实算值。适用范围和失败项见[回放表](../../../../../main/v0.4.0/results_cluster/sweep_budget/README.md)。

在联合试验分支查看 [时间分布、规模与复现说明](../../../../../main/v0.4.0/docs/cost_audit.md)。三个诊断入口只读使用历史快照，输出到独立目录。

| 用途 | 可复用工具 | 限制 |
|---|---|---|
| 比较相同母空间的罚项求解和严格 L=0 子空间 | [cost_joint](../../../../../main/v0.4.0/tools/cost_joint.py) | 中央两站与固定两腿各一组。N=8、10 的固定基底只得到两个严格方向。完整两站先检查工作区 |
| 重放末次单向扫与独立全态核验 | [cost_replay](../../../../../main/v0.4.0/tools/cost_replay.py) | P0 a11 公开检查点，按 N=6、8、10 使用原线程数，内部计时与外层分开统计 |
| 复用现有 C++ 执行器计算矩形双根作用 | [cost_image](../../../../../main/v0.4.0/tools/cost_image.py) | 输入输出用互斥键，不补厄米路径。N=10 对照仅记录该环节，仍用旧输出推进 |

## 性能分支组件

[多核对照](../../../../../main/v0.4.0/docs/多核效率.md) 复用 [thread_profile](../../../../../main/v0.4.0/tools/thread_profile.py) 和 [verify_profile](../../../../../main/v0.4.0/tools/verify_profile.py)。装配可显式选择 native1、native2、native4、native8、native16。只改对应内核线程数，受作业分配的物理核数限制。

见 [计算流程](../../../../../main/v0.4.0/docs/计算流程与代码结构.md) 和 [实测与复现](../../../../../main/v0.4.0/docs/核验优化.md)。以下入口只对公开检查点开放，保留原始求解器和全态验证器作为对照。

| 用途 | 入口 | 复用与边界 |
|---|---|---|
| 环境批处理 | [Batch](../../../../../main/v0.4.0/tools/env_batch/benchmark.py) 和 [project](../../../../../main/v0.4.0/tools/env_batch/project.cpp) | 复用 fastenv 遍历、能量和相位约定，输出块独占，大项回退 |
| 真空与 S 双根环境复用 | [独立插件](../../../../../main/v0.4.0/speed/README.md) 和 [N=6 专项](../../../../../main/v0.4.0/results_cluster/pair_env/README.md) | 仅显式启用。原程序保留模型、检查点、局部求解和尺寸许可。44743 通过冷启动与换点，N=8、10 历史增量只计两扫 |
| 双根环境路径与批投影入队 | [显式试验](../../../../../main/v0.4.0/tools/env_path/README.md) 和 [44751、44755–44758](../../../../../main/v0.4.0/results_cluster/env_path/README.md) | 保持 96 MiB 插件与原投影核，改在 C++ 枚举路径和提交小项。N=6、8、10 同父态两代检查点摘要一致，N=10 反序两扫均快。仅供新点对照，未改默认加载 |
| 双根换点至同一稳定阈值 | [换点对照](../../../../../main/v0.4.0/tools/pair_transfer/README.md)、[实测文件打包](../../../../../main/v0.4.0/tools/pair_transfer/pack.py)、[原始收据和成本](../../../../../main/v0.4.0/results_cluster/pair_transfer/README.md) | 复用原始身份恢复、边界读数、逐轮停止及已验收的原生库。N=6、8、10 分开核对新 g 的同档双根漂移、斜率、标签和峰值。部署包仅用于显式核验的新点 |
| 双根首次往返精度 | [原始计划](../../../../../main/v0.4.0/tools/pair_transfer/TOLERANCE.md)、[逐轮独立核验](../../../../../main/v0.4.0/tools/pair_transfer/audit_tolerance.py)、[实测](../../../../../main/v0.4.0/results_cluster/pair_tolerance/README.md) | 同父态、同进程配置。复用原换点组件，允许求解路径改变，分别检查每个切口的残差、末轮物理精度和完整墙钟 |
| 核验装配和计数 | [verify_profile](../../../../../main/v0.4.0/tools/verify_profile.py)、[verify_join](../../../../../main/v0.4.0/tools/verify_join.py) 和 [join](../../../../../main/v0.4.0/tools/verify_native/join.cpp) | 复用 stream_verify 的分扇区、通道、QR 和残差，分开测纯计数、原版、Python 缓存、单线程及并行装配 |
| 两种优化合用 | [perf_pair](../../../../../main/v0.4.0/tools/perf_pair.py) 和 [convergence](../../../../../main/v0.4.0/tools/convergence.py) | 复用 a11 的 Sweeps、检查点与历史判据。区分末次往返、冷启动日程和同预算收敛诊断 |

[独立复核](../../../../../main/v0.4.0/tools/check_cold.py) 以原验证器读取加速版冷启动末态。[逐代复核](../../../../../main/v0.4.0/tools/cold_history.py) 读取同一冷启动作业的指定检查点，报告累计求解时间和该次全态核验耗时。

## 核数与内存选择

[parallel.py](../../../../../main/v0.4.0/scripts/cal14/parallel.py)复核相同父态、精度与核心绑定。[placement.py](../../../../../main/v0.4.0/scripts/cal14/placement.py)从通过的单路计时估计核数分配，另复核真实三路跑出的历时和峰值。见 [EPYC 9755 实测](../../../../../main/v0.4.0/results_cluster/calibration_n12/performance/README.md)。

## 历史性能复查

[外部评审复核](../../../../../main/v0.4.0/scripts/review_audit/review.py)按原生产作业号拆分核数试验，对双根按一次往返计费，并从 block2 原日志读取中心三处迭代次数。[八张回放表与限制](../../../../../main/v0.4.0/results_cluster/review_audit/README.md)覆盖截断权重、切线预测和逐态误差。

[verify_archives.py](../../../../../main/v0.4.0/docs/review/verify_archives.py) 用标准库和独立仓库内已固定的 Git 对象复算环境共享、分根、J 与 T 的同点成本及误差分项。原始试验不需要覆盖当前求解器。口径和适用范围见[审查报告](../../../../../main/v0.4.0/docs/review/README.md)。

## 联合约化试验入口

从分支 `feature/dqcp-dmrg-v0.4.0-joint` 的 `docs/joint_benchmark.md` 与 `docs/joint_kernel.md` 查 P1 原型。新增 `spin_dmrg/joint.py`、`tests/joint_sweep.py` 与 `tests/joint_compare.py`。完整小空间的 S/T 控制在 `tests/joint_st.py`，不适用于直接在受限空间识别 T。N=7 的联合路线时间和内存均高于对照，因此没有引入 P0 默认求解路径。

## 谱学停扫和升档

[同点验收工具](../../../../../main/v0.4.0/scripts/spectral_control/README.md)复用 cal14/resolution.py、cal14/scalar.py 及 calibration/budget.py 的归一化和逐态展开。单路调用 decision.classify，已有三路终态用 inspect_point.py，固定档案用 report.py。它们不写检查点或启动求解器。

## 键维和资源

[容量工具](../../../../../main/v0.4.0/scripts/bond_budget/plan.py)复用 cost_projection.estimate 和 reserve。三路预算先独立比较，另列整机预留量之和。详见[模型、限制和事后核对](../../../../../main/v0.4.0/results_cluster/bond_budget/README.md)。

## J/T 初始往返对照

[jt_onesite](../../../../../main/v0.4.0/scripts/jt_onesite/README.md) 共用旧父态核对、两站点更新、原生截断参数验证和 QR 读数。warm_report.py 对照局部阈值和 KeepOne 的独立影响，按作业汇总时去除共享的重复对照。

[双根扩充试验](../../../../../main/v0.4.0/tools/pair_transfer/SUPPORT.md)复用原选择器、方向预算、批量环境增长与检查点。检查同一输入两侧支撑用 pair_support.py，按实际切口核验方向数用 compare.verify_limit，重放用 audit_support.py。仅用于对照。

[双根组合重放](../../../../../main/v0.4.0/tools/pair_transfer/audit_combined.py)复用 audit_transfer 和 audit_tolerance 的父代、读数与进程核验，沿用 audit_support 的正反序裁决。

[J/T 四标量](../../../../../main/v0.4.0/scripts/jt_onesite/SCALAR.md)复用 spin5_t_readout.measure.physical_means、原扇区核验和 trial.audit。scalar_report 逐代次对照，combined_report 重放同一分配的求解及核验。

[逐切口计时](../../../../../main/v0.4.0/scripts/jt_onesite/center_report.py)从 trial.site_updates 取得原始计数，复用 combined_report 的核验，所有分组回对既有统计。
