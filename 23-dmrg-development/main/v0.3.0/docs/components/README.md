# SO(5) DQCP DMRG 组件库

v0.3.0 的源码根目录为 `dqcp_dmrg/v0.3.0/`，见[文件树](../项目文件树.md)。DMRG 是密度矩阵重整化群，MPS 是矩阵乘积态，MPO 是矩阵乘积算符。要找 **N≥7 的构型、全向量残差、粒子空穴宇称、独立稀疏参考**，先看 [验证组件](verification.md)。

| 我要做什么 | 首选入口 | 状态与边界 |
|---|---|---|
| 改模型或对称性映射 | [model.py](../../fsdmrg/model.py) → [ab.py](../../fsdmrg/ab.py) → [五扇区测试](../../tests/test_ab_small.py) | 模型与双 SU(2) 已用于 N=4–7，测试中的同源 Fock 对照只检验映射 |
| 真空和标量共用基底，流单独求 | [paired.solve、sweep](../../fsdmrg/paired.py) 和 [N=7 配置](../../configs/blind_N7.json) | 连续运行、升档和另起进程续算在 `9916a35` 通过 N=4–6，在 `0256e50` 通过 N07-01（原附件 N07-01.json） |
| 排查丢块、丢根或重启不一致 | 下文 KeepOne 和 [checkpoint.save、restore](../../fsdmrg/checkpoint.py) | N05-01（原附件 N05-01.json） 失败保留，开关对照（原附件 diagnostic-N05） 仅作诊断 |
| J 能量稳定但全态残差超限 | [diagnose_current.py](../../tests/diagnose_current.py) 与 [J 态公开诊断](verification.md) | 每块保留两个方向和末两扫 SVD 分开对照。原 N08-01 保持未通过，N10、12 不改冻结设置 |
| 求物理能量、标签及标度维数 | [paired.measure](../../fsdmrg/paired.py) → [verify_state.verify](../../fsdmrg/verify_state.py) → [current_dimension](../../fsdmrg/summarize.py) | [登记表](../../results_cluster/v0.3.0/trials.tsv) 中 N04-03、N05-02、N06-01、N07-01 是修复后独立样本 |
| 调度、续算对照、取耗时与内存 | [blind_trial.sh](../../scripts/blind_trial.sh) → [compare_blind.py](../../scripts/compare_blind.py) | 运行中只查封存状态，比较器会打开物理结果 |
| 多核、MKL、内存和等精度测试 | [perf_plan.py](../../tests/perf_plan.py) → [perf.sbatch](../../tests/perf.sbatch) → [perf_run.py](../../tests/perf_run.py) | N=4–7 可用常规方案。N=8 只开放下一行的双根对照。N=10、12 禁止执行 |
| 比较 Davidson 容量和中央三键收缩 | [perf_central.sbatch](../../tests/perf_central.sbatch) → [回调](../../tests/perf_central.py) → [审计](../../tests/perf_central_report.py) | 已公开 N=7、8 双根。复用 perf_run、profile_scan 与 local_eigs.action |
| 固定容量比较 Davidson 重启保留数 | [perf_central.sbatch](../../tests/perf_central.sbatch) 第四个参数 → [perf_restart.py](../../tests/perf_restart.py) | 已公开 N=7、8 双根。检查每键配置、整态残差和两个峰值 |
| 交叉验证 CPU 与内存位置 | [perf_numa.sbatch](../../tests/perf_numa.sbatch) → [实际页采样](../../tests/perf_numa.py) → [同核对照](../../tests/perf_numa_report.py) | 公开 N=7、8 双根，容量 16，保留 4，核对实际匿名页和任务内存 |
| 定位整态残差与局部求解代价 | [检查点入口](../../tests/residual_n8.py) → [四分量投影](../../tests/residual_spaces.py)、[扇区复核](../../tests/residual_sector.py)、[末两扫回放](../../tests/residual_replay.py) | [N=8 残差空间分解](#残差空间分解)仅接受公开样本 43856、43862，包含原失败 |
| 分辨初值、重启、预条件和精度代价 | [逐键回放](../../tests/perf_dav.py) → [审计](../../tests/perf_dav_report.py) | [双根 Davidson 轨迹](#双根-davidson-轨迹)保留每轮两根残差、耗时与真实算符作用次数。仅限已公开 N=7、8 双根 |
| 宽矩阵直接沿用行基底 | [verify_reduced.verify](../../fsdmrg/verify_reduced.py) 的 `skip_wide=True` → [回放](../../tests/replay_verify.py) | 可选。省略不能减少行数的中间 QR，详见[验证说明](verification.md#跳过不压缩行数的-qr) |
| 对比直接收缩和 Tasked，辨别实际指令及 BLAS | [perf_kernel](../../tests/perf_kernel.py) → [perf_kernel_report](../../tests/perf_kernel_report.py)，[稠密对照](../../tests/perf_dgemm.py) | 只用公开 N=7、8 双根。运行方法见下文 |
| 只替换最短边 17–64 的双精度矩阵乘法 | [LP64 接口](../../tests/perf_gemm.c) → [加载和回放](../../tests/perf_kernel.py) → [整扫复核](../../tests/perf_band_report.py) | 复用 AOCL-BLAS 或 LIBXSMM。仅限已公开的双根测试，见[分流规则](#小矩阵乘法分流) |
| 核查算符复用、预转置或缓存每对乘法的次序 | [Tasked 回放](../../tests/perf_reuse.py) → [缓存与次序](../../tests/perf_reuse.h) → [报告](../../tests/perf_kernel_report.py) | 已公开 N=7、8 双根，同一键的活动队列内有效。见[复用方法](#算符缓存与收缩次序) |
| 统计同一输入块跨线程和线程内的复用 | [末两扫重放](../../tests/perf_locality.py) → [逐键记录](../../tests/perf_reuse.py) | 复制已公开双根第 2 代检查点。仅统计第 18 扫中央三键，原件只读 |
| 整扫中按 X 分组、存收缩次序或组合 | [队列安排](../../tests/perf_x.cpp) → [绑定与复核](../../tests/perf_x.py) → [四组报告](../../tests/perf_x_report.py) | 只在公开 N=7、8 的 54 个中央双站点问题上启动。见[真实队列整扫](#真实队列整扫) |
| 估计内部 Spin(5) 和轨道角动量的约化潜力 | [multiplet_bounds.py](../../tests/multiplet_bounds.py) 与下文的全局建基原型 | N=4、6、8，整数计数，不需要谱或波函数 |
| 用公开 N=10 末态测纠缠、残差与完整 Spin(5) 约化 | [检查点入口](../../tests/spaces_n10.py) → [Spin(5) 分支](../../tests/spin5_n10.py) → [全局单态对照](../../tests/spin5_singlet.py) | [调用说明](#n10-检查点与完整轨道)，仅 N10-01 诊断。没有修改生产求解器 |
| 直接作用物理 H，比较 Spin(5) 与双 SU(2) | [约化通道](../../fsdmrg/spin5.py) → [完整轨道对照](../../tests/native_action.py) → [逐列核验](../../tests/native_audit.py) | [原生单态作用](#原生单态作用)支持固定完整轨道切口、实数、总内部单态。尚未接入整扫 |
| 逐键对比 Davidson 和 Block Lanczos | [局部回放](../../tests/local_eigs.py) → [KrylovKit 接口](../../tests/blocklanczos.jl) → [汇总](../../tests/local_eigs_report.py) | 仅限公开双根、串行 Tasked。保留相同算符和起点，统计各根残差及真实作用次数 |
| 多台机器共同扫描 | [perf_mpi.sbatch](../../tests/perf_mpi.sbatch) → [perf_mpi.py](../../tests/perf_mpi.py) → [双根核验](../../tests/perf_mpi_report.py) | 旧 N=4 继续用 [perf_compare.py](../../tests/perf_compare.py)，新增 N=7、8 双根。MPI 重启待测 |
| 复查旧算法或寻找替代实现 | 下文历史组件、[跨实现核验](verification.md) | 默认标为“源码”或“候选”，无对应实测时不外推到更大 N |

**检索**　在源码目录执行以下只读命令。首行搜任务和组件，次行定位调用方。复用前核对本次版本、活动配置和测试范围。

```powershell
rg -n '构型|KeepOne|MultiMPS|残差|宇称|续算|峰值' docs/components
rg -n 'sector_states|_expand|load_mps|TruncationTypes|GetEigensystem|sweep_max_' fsdmrg scripts tests
```

## 模型和驱动

- **四味半填充**　取 N 个球面轨道、2N 个费米子。[run.op_builders(N,g)](../../fsdmrg/run.py) 返回构造器字典，按键调用 `["H"]()`、`["L2"]()`、`["C2"]()` 得到含常数、一体、二体项的 `model.Op`。物理哈密顿量 `H=Hden−g Hpair`，接触赝势取 `[1.0]`。Python 轨道及味编号从 0 起，`model.orb(m,f)=4*m+f`，配对矩阵仅 `W[0,2]=W[1,3]=1`。不要再反对称化。角动量平方为 L²，SO(5) 二次 Casimir 算符 C₂ 的旋量、向量、伴随表示本征值分别为 5/4、2、3。
- **精确守恒量**　从 [TARGETS_AB](../../fsdmrg/targets.py) 取 `(twos_a,twos_b,two_lz)=(2s_A,2s_B,2Lz)`。调用 `ab.make_driver(N,*sector,scratch=path,n_threads=t,stack_mem=bytes)` 得到下文的驱动 `d`。真空和标量 S 用 `vacuum=(0,0,0)`，守恒流 J 用 `current=(2,0,2)`。驱动的 SAny 自定义量子数包括粒子数、A/B 两套 SU(2) 和 2Lz。每个轨道依次放 A=(味1,3)、B=(味2,4)，共 2N 站点。保留不同的 `CD` 与 `cd`、Lz 钩子和每个目标独立的进程与 scratch。
- **构造 MPO**　`mpo,report=ab.build_mpo(d,op,name=k,return_report=True)` 只接收 A、B 都为标量的算符。内置耦合树重构与 `FastBipartite`，记录 `gate_residual,n_terms,n_exprs`。重构门槛 1e−11 检查算符映射。波函数残差另算。流直接复用物理 H，双根另构造 `H+λL L²+λC C₂`，系数来自配置 `penalties`。旧 `TARGETS_AB["S"]` 只接 C₂，会漏掉与真空同为 SO(5) 单态的 L=2 应力张量竞争态。

## 多费米子表示约化

**解析诊断入口**　[完整 Spin(5) 的 J 补空间与切换条件](../../../../theory/joint/Spin5_J补空间压缩与按需切换.md) 的 D15–D16 给出单切口共享背景之外的权重和 J 可重组的独立方向。D23 已用于[公开双根末态](#残差空间分解)，仍未改变求解器。D28 要求跨切口的基相容。N=8 从 0 编号，站点 8、9 构成一个完整轨道，适合检查外侧 7|8 和 9|10 两个切口。8|9 内切口分开两种味分组，不能直接套用完整轨道的界。

**适用限制**　当前双根优化使用附加惩罚，J 单独用物理 H。共用环境须对齐物理基和算符规范，补齐新旧方向之间的耦合。按 D22 比较独立 J 和共用方案的建表、转换、重复收缩总时间及同时驻留峰值。D13 约束同一 Spin(5) 不变背景下新增表示拷贝数，不能据此外推整链键维或加速倍数。[物理复用率与审查记录](../../../../theory/joint/Spin5_真实J复用率的物理约束与历次结论审查.md) 列出能隙、特定 J 的谱权和反射闭合条件。

半填充空间为 Λ²ᴺ(Vⱼ ⊗ 4)，j=(N−1)/2，Vⱼ 表示单粒子轨道空间，4 为 Spin(5) 旋量。每个单粒子模只允许零或一次占据。可用外幂的分拆公式把轨道 Young 图 λ 与味空间的转置图 λᵀ 配对，再分支到角动量和内部不可约表示。不同耦合路径会出现零向量、线性相关和真实的多重拷贝。奇数粒子子块须保留旋量，偶数总粒子数的目标才可用 SO(5) 张量表示。

- **整数规模**　在计算节点运行 `python -B tests/multiplet_bounds.py`。复用 外幂字符与 Weyl 差分（原附件 dimensions.jl） 的算法和 [Schmidt 计数](../../tests/schmidt_symmetry_gain.py) 的双 SU(2) 约定。新脚本按完整轨道从中央切分，给出固定 Lz 的全局重数和最大约化秩。用相邻磁权之差得到精确 L 重数，另以全空间卷积核验左右块融合。43610（原附件 bounds-43610.json） 覆盖 N=4、6、8。对左右匹配块的拷贝数 l、r，单态双根的左共同支撑上限为各块 min(l,2r) 之和。J 将 r 换成右块与左块、伴随表示 10 的全部允许耦合重数，单根取 min(l,r)。含完整内部多重态，尚未加粒子空穴宇称。
- **全局建基**　直接 Fock 原型（原附件 README.md） 和 联合递推（原附件 basis.jl） 已处理费米符号、去零及正交化。例如 N=4、L=2 的 170 条路径只有 125 条非零，独立单态 6 个，再取 C+ 剩 4 个。按[辛群不变张量](https://arxiv.org/abs/1504.02586)构造真空/S 可用 N 个内部单态对。J 可尝试 N−1 个单态对加一个味对称伴随对，再耦合到 L=1。轨道交换相位为 (−1)^(N−1−ℓ)，前者要求 ℓ 与 N−1 同奇偶，后者与 N 同奇偶。J 的建基推广尚未实测。
- **MPS 适配**　先合并同轨道 A/B 成 16 维站点。占据数 0、1、2、3、4 对应 1、4、1⊕5、4、1。内部生成元在位，轨道升算符含跨切口的 c†(m+1,f)c(m,f)，不能直接沿用当前链的在位荷。先保留 Lz、升级完整 Spin(5) 并测量 L²。[block2 0.5.4 的 SAny](https://github.com/block-hczhai/block2-preview/blob/v0.5.4/src/core/symmetry.hpp#L30-L43) 没有现成 Sp(4) 标签。[QSpace](https://arxiv.org/abs/2405.06632) 支持辛群与外重数，需另接局部算符、费米符号和 MPO。[SO(3)lver](https://docs.fuzzified.world/so3lver/tutorial/) 可借鉴轨道分段。下一步按 [Spin(5)→Spin(4) 分支](https://arxiv.org/pdf/1006.2875#page=13) 在同一完整轨道切分、同一丢弃权重下比较共同密度矩阵谱。J 单一磁分量的密度矩阵一般不具备完整内部对称。

## 原生单态作用

在 [Spin(5) 分层与收缩推导 C3–C7](../../../../theory/joint/Spin5_N20_对称性层级选择与最低成本收缩.md) 的中心系数表示上实现物理 H。完整轨道按 m 排序，每个轨道有 16 个物理态。G 为 Spin(5)，K 为双 SU(2)。保留粒子数与 Lz，未约化轨道 SO(3)。不含 L²、C₂ 惩罚及伴随 J。

1. [native_basis](../../tests/native_basis.py) 的 full(4/6) 给出完整小系统单态输入，build 使用已揭盲的双根副本，复用 spin5_singlet、spin5_density、spin5_intertwine。按共同密度总权重降序取整，限制 G 拷贝数和分支展开后的 K 拷贝数。某个完整多重态放不下就停止，两侧不能配对的块不补额。两种算法选用同一物理半链支撑。
2. [reduced_paths](../../fsdmrg/spin5.py) 读取左右最高权等距列，返回目标块、来源块和两组实矩阵 L、R，执行 Y += Σ L X Rᵀ。复用 model.hamiltonian 中原符号 Hden−gHpair。切分正规序单项式，计入交叉的负号、奇数右费米子穿过输入左粒子的符号，右端做两套 π 旋转。按转移量及味结构保留左右纯项、单与三费米项、左右双线性项。通过位掩码批量执行 ed 的占据和费米符号规则。
3. 取输出最高权，利用 ⟨最高权|F=0 将输入的每一步降算符 F 移至算符对易子。每个权空间用全部同重数降算符排列的 Gram 内积求和，保留对易子为零但与其他路径不正交的方向。内积用升降对易关系递推，整数正交化消除线性相关路径，最后按 √(输出表示维数 / 输入表示维数) 归一。对小型通道系数表做 SVD 并检查重建。G 作用过程中不展开 K 分支或磁分量。
4. 同一通道表可交给 [block2 0.5.4 Tasked](../../tests/native_tasked.py) 或 [共用执行器](../../tests/native_gemm.py) 与 [C++ 收缩](../../tests/native_gemm.cpp)。前者复用 local_eigs 的偏移描述符与 block2.BatchGEMMSeq，临时 SZ 标签只编码块地址，检查布局、边界哨兵和实际乘加数。后者复用 MKL LP64、libgomp 与 perf_reuse 的乘法顺序，按输出块分配线程，合并共享输入的首乘。单侧项在 Tasked 显式乘单位阵，共用执行器省略。两者都缓存算符和路径，每次根据输入重算中间矩阵。
5. [N=4 全列](../../tests/native_debug.py) 和 [N=4、6 独立 Fock 作用](../../tests/native_oracle.py) 不求本征值。N=10 把 G 输出展开到 K，对两根和固定种子随机方向比较完整 K 向量，不能先投回 G 再比较。双 SU(2) 对照复用 block2 执行器，以相同完整轨道支撑重新建表，不是原生产 MPO 的两站点回放。

**复现**　research-cluster 的 `/work/example/dqcp_dmrg/native-spin5-01/` 各代独立存档。取 a7/inputs.tar 解至新目录，按 [Slurm 入口](../../tests/native_action.sbatch) 的 build 分支用集群编译器生成私有扩展，再用 `sha256sum fsdmrg/*.py tests/* > inputs.sha256`。核实空闲 EPYC9755 后使用 `sbatch --constraint=epyc9755 tests/native_action.sbatch` 加参数。先做 `debug all`、`4 tasked`，确认通过后做 `6 tasked`，全通过后才可做公开的 `pair cross`、`pair_resume cross`。reverse 为交换顺序的复核。每组四个独立进程。切口为 9|10，建表仍用至多 5 轨道半链的 Fock 最高权列，后续扩展需要改为逐轨道递推环境。

## N=10 检查点与完整轨道

汇总（原附件 spaces-N10-43915.json）的 `raw` 存原报告和平均弃重，`per_root_budget` 存逐根达标所需的保留数，`residual_percent` 存平方范数比例，`sha256` 索引原谱和报告。键维与计算量见[优化清单](../DMRG优化清单.md#n10-中央三键)。集群目录 `/work/example/dqcp_dmrg/n10-spaces-01/` 保留 v1 至 v7，每次部署独立，前五版及原始谱已归档在 `N10-diagnostics-43915.tar.gz`。

- [Slurm 入口](../../tests/spaces_n10.sbatch)只在新部署目录运行，需有 fsdmrg、相关测试与 `inputs.sha256`。先在空闲节点做 `test embedding`、`test spin0`、`test spin2`。参数 `pair H`、`current H`、`pair aux` 测主结果，`pair_resume state`、`current_resume state` 测续算谱。只接受已绑定收据的第 5 代，复用 checkpoint.final_states 和 verify_reduced 的工作副本。检查签名失败时不能换检查点。
- [residual_spaces](../../tests/residual_spaces.py) 复用 N=8 的分块 QR、切口重排和正交分解。[schmidt_j](../../tests/schmidt_j.py) 用 cg2 把右侧重耦到物理后缀，区分 A 三重态平均、右端带共轭自旋的路径、最高权纯态。谱文件按量子数和多重态总概率保存，`J_highest` 按磁态保存。
- `spin pair`、`spin current` 和两个续算角色复查相邻 v1 中的冻结输出。[prefix](../../tests/spin5_density.py) 和 [suffix](../../tests/spin5_suffix.py) 只展开至多 5 个完整轨道。两侧裸物理量子数为粒子数、两倍 A/B 自旋、两倍 Lz。[intertwiners](../../tests/spin5_intertwine.py) 在每个占据图样内沿用 ed 的费米符号，按模型 Fock 序构造最高权和降算符，检查等距性、完备性与双路径一致性。原 AB 站点序转回 Fock 序包含每轨道 1、2 号味的交换符号。
- 母表示 λ 的重数矩阵为各分支 μ 的 U† Dμ U 之和。Dμ 含磁简并，U 是上述分支等距矩阵。同一粒子数与 Lz 下先合并不同占据图样，保留相干。所有 Spin(5) 不变投影在此密度与原密度上保留等量权重。[spin5_budget](../../tests/spin5_budget.py) 的纯谱拟合只作反例对照。双根共同密度保留交叉基底关系。
- `singlet pair`、`singlet pair_resume` 另把左右同一 λ 的 AB 单态系数按 √(dim μ / dim λ) 相干合并，检查原 C₂ 的矩界，对投影双根做 Gram 逆平方根正交化。只计谱，不替换物理预测。[spin5_work](../../tests/spin5_work.py) 沿用 multiplet_bounds 和两步矩阵乘法代价，compare 在右侧使用互补后的左标签，local_dims 直接使用裸后缀标签。重数混合另列 mix_upper。
- [test_spaces](../../tests/test_spaces.py) 在随机 N=4 系数上用独立 Fock 投影、原模型 C₂ 消去多项式、磁态 Schmidt 谱交叉验证，不求 ED 能级。单轨道与双轨道分支的 C₂ 最大误差 7.78×10⁻¹⁶ 以内。N=10 直接分支和 QR 谱的最大 L1 差小于 10⁻¹⁴。
- [汇总入口](../../tests/spaces_n10_report.py) 的 `report` 模式固定审计这批作业。43909 因旧 Python 不支持下标解包而退出，43911 修正后通过。43917 在检查 N=8 旧阈值兼容性时，随机 N=4 大残差的闭合误差 1.78×10⁻¹⁵ 超过绝对 10⁻¹⁵。对 N=4、10 大于 1 的诊断残差改用 16 倍机器精度乘残差范数。N=8 与 N=10 物理 H 仍按绝对 10⁻¹⁵ 复核。43919–43921 通过，汇总除作业号与代码指纹外逐字节一致。历次测试记录（原附件 spaces-N10-qa-43919.txt）均保留。

## 残差空间分解

**调用**　在 research-cluster 的 `/work/example/dqcp_dmrg/perf-20261222/` 下建新的独立部署目录，与 `numa03` 同级。部署本版 fsdmrg、scripts/compare_blind.py、tests 下的 residual_*、perf_numa、perf_plan、perf_run、perf_dav、perf_dav_report、local_eigs 和 local_eigs_report。沿用 [Davidson 观察器](#双根-davidson-轨迹) 的 dav.so，生成 `sha256sum fsdmrg/*.py tests/* scripts/*.py dav.so > inputs.sha256`。核实空闲资源后按任务选用 [Slurm 入口](../../tests/residual_n8.sbatch)，例如 `sbatch --constraint=epyc9755 tests/residual_n8.sbatch 43856 H`。参数一只允许 43856、43862。参数二为 H、labels、aux、replay、sector2 或 sector3。每份报告含源结果、第 2、3 代清单和本批输入指纹。每次只复制指定代到新临时目录，复用 checkpoint.restore 校验全部分片，拒绝代次回退。

**末态**　H、labels 和 aux 分别测物理 H、L² 与 C₂、实际求解的 A=H+8L²+8C₂。用物理 H 的两根 Ritz 系数，逐算符减去对应均值。沿用 [verify_reduced](../../fsdmrg/verify_reduced.py) 的态副本、算符、半链递推和通道乘积；仅站点 6–9 保留显式行，其他站点照常分块 QR。先叠加同一输出块内的全部通道，再在切口 6 至 10 重新排布系数。每个块对并列的两根系数矩阵及各自转置分别做奇异值分解，取得左右共同支撑。三种判秩阈值 10⁻¹³、10⁻¹⁴、10⁻¹² 只用于检查投影稳定性。

**读取**　归档（原附件 residual-N8-43870-43885.json） 中 `jobs[作业号][算符].support` 每项的 `cut[c]` 表示左边 c 站点，`window[i]` 表示放开站点 i、i+1，外切口为 i 和 i+2。每项先真空后 S，四列为 PP、QP、PQ、QQ 的范数，P 是支撑投影，Q 是其正交补，左字母对应左侧。平方相加核对总残差。不同键和切口重复看到的同一分量不可累加。`ranks` 依次是左支撑秩、右支撑秩、原右基维数。`right_min` 仅用右维数约束固定残差的最佳逼近。`worst_S` 为单切口最大遗漏平方、前缀量子数、该块左右支撑秩和实际右维数。末态支撑无法复原历史求解时的左右环境。

**两个独立检查**　sector2、sector3 沿用 verify_state._expand 和 ed.apply_columns，在确定的极端扇区只展开一次算符作用所需的占据构型，无本征搜索。只在共同右支撑占满该块实际右维数时解释为真实保留空间。replay 从第 2 代开始，用 paired.sweep 重放末两扫，复用 local_eigs.action、perf_dav.trial 的 keep4 模式和 perf_dav_report.trace。归档 `traces` 保存初值、两根残差、逐次重启空间大小、时间和作用计数，`jobs[作业号].local.tail` 取两根同时稳定过线后的代价。原生局部迭代、观察器与父作业分别计数，回放轨迹不写回检查点。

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

## 双根扫描的中央三键

- **适用范围**　仅在独立性能目录用已揭盲的 N=7、8 双根配置。复用 `paired.solve`、`perf_plan` 和 `perf_run.check`。测试程序通过原生回调读取局部求解前后的墙钟时间和进程 CPU 时间，按同一时钟对齐 `profile_scan` 的 RSS 样本。所有双站点求解按扫序与 block2 的 Ndav 和 Tdav 对账。中央三个键的左端点为 N−2、N−1、N，站点从 0 编号。
- **部署**　research-cluster 的 `/work/example/dqcp_dmrg/perf-20261222/central01` 保留输入清单、原始日志、每键时间、检查点与失败记录。在新的独立目录放置 fsdmrg、已公开配置、scripts/compare_blind.py、tests/perf*、tests/local_eigs.py 和 tests/local_eigs_report.py，先生成 `inputs.sha256`。本轮作业启动后才单独加入汇总脚本，其哈希另记。无需 Julia 进程、ED 谱或在跑的预测目录。历史对照仅指向相对路径 `../../v0.3.0/N0{7,8}-01/pair/result.json` 的对应已公开 DMRG 双根。
- **调度**　提交前检查节点物理核、内存、CPU 分配和本地空间。预检 43579 验证了双路 EPYC 9755 上的分配。脚本用 `-N1 -n1 -c32 -B 1:128:1`，实查物理插槽为 1、物理核 32 个才继续，保留每核一个硬件线程。临时文件用节点本地 /tmp，检查点和日志留在共享盘。仍有整机功耗和文件系统共享。每个节点一次只执行一个对照。
- **调用**　正式组如 `sbatch --constraint=epyc9755 tests/perf_central.sbatch 7 core32 native`，四组依次用 core32、dav24、dav32、dav48，子空间为 16、24、32、48。第五个独立作业用 `7 core32 probe`。等五组停止并保留完整输出后在计算节点执行 `PYTHONPATH=. python -B tests/perf_central_report.py 7 JOB16 JOB24 JOB32 JOB48 PROBE`。N=8 同理。汇总标明各自节点、物理能量差、全态残差、阶段峰值、中央键、探测样本与输入哈希。
- **计时口径**　四个 native 作业直接执行全部扫描。probe 作业在 18 扫的中央三键独立验证两根局部残差，在第 1、8、9、10、13、16、18 扫重放相同张量收缩。按 8、16、32、32、16、8 核轮换，每段预热一次，计时五次。算符工作线程恢复后才继续扫描。每个样本使用同一键的第一根已求解向量。高档加速比用各线程数的 15 个样本均值之比，不按 Ndav 加权。分配的 32 核保持不变，只调整 block2 算符线程数。CPU 时间含运行库等待，不能据此推断实际浮点运算吞吐量。probe 的扫描和进程总时间包括附加验证，不能混入正式组。

- **结果与失败处理**　扫描代码 `e3568a3`。见 N=7（原附件 central-N7-43594.json）、N=8（原附件 central-N8-43595.json） 和分块 QR 复核（原附件 central-N8-p48-qr-43593.json）。集群汇总脚本 `tests/perf_central_report_v3.py` 与本地 [perf_central_report.py](../../tests/perf_central_report.py) 一致，SHA-256 记在两个汇总的 `report` 字段。若某组已完成全部扫描且被原验收程序拒收，汇总保留 `passed=false` 和 `failed_residuals`，写出 JSON 后返回 2。N=8 的作业 43590 属于此类。不可将不完整作业当作通过或据此放宽残差。可对最终检查点副本调用 [checkpoint_checks.py](../../scripts/checkpoint_checks.py) 独立复核。

## 双根 Davidson 轨迹

1. **输入与隔离**　在 research-cluster 的独立性能目录使用原生 `core32` 日程，固定 18 扫、32 物理核、MKL 1 线程、子空间上限 16、残差平方阈值 10⁻¹⁸。只读 N=7、8 公开配置。先复核该节点无盲测占用。本轮目录为 `/work/example/dqcp_dmrg/perf-20261222/dav02`，版本指纹见该目录 `inputs.sha256`、`analysis.sha256`。
2. **复用上游**　计算节点上执行 `bash tests/perf_dav_build.sh ../optxcheck/block2-preview-0.5.4`。脚本核对头文件 SHA-256，在临时副本的 [第 1078 行](https://github.com/block-hczhai/block2-preview/blob/v0.5.4/src/core/iterative_matrix_functions.hpp#L1078)之后插入[只读记录点](../../tests/perf_dav.cpp)，与安装版相同的 GNU OpenMP 和 LP64 MKL 链接，生成独立 `dav.so`。保留安装版和上游源码。更新测试目录的输入清单时包含此库。
3. **原生轨迹**　在已核对的空闲节点使用 `PERF_SOCKET_ID=allocated sbatch --constraint=epyc9755 tests/perf_central.sbatch 7 core32 davtrace`。N=7 验收后同法运行 N=8。复用 [perf_run](../../tests/perf_run.py)、[局部算符与核验](../../tests/local_eigs.py)。原生求解前保存两列，结束后用相同的有效算符，在正交化初始子空间内对角化两维投影，计算两根初始残差和与终态子空间的最小奇异值。局部根按能量排序。每次回放使用初值副本，不写回生产波函数。
4. **同键对照**　每键回放 Olsen 保留 2。扫次从 1 起算，第 8、9、18 扫的中央三键按位置轮换次序，额外测 Olsen 保留 4、标准对角预条件及无预条件。后两种均保留 2。所有回放均用原阈值。核对末态残差、正交和两根对原生局部能量偏差，完整态仍由原生轨迹和 Fock 核验给出。
5. **统计**　作业结束后用 `PYTHONPATH=. python -B tests/perf_dav_report.py open-JOB-core32`。逐键记录 `dav.jsonl` 中每轮六列依次为当前子空间维数、当前检查根、两根残差范数、累计秒和累计算符作用数。另存两条局部能量相对原生终值的绝对差。CSV 中扫次、键左端点、根号从 0 起。每档记录首次、此后持续达标的首次及其相邻档差。最宽档包含首轮双向量作用，两根共用墙钟，不可相加。看总开销取 `both`。重启按维数从 16 回落到 3 或 5 计。回放秒计至残差检查，扣除观测本身，含 Python 调用和向量复制。原生局部时间单独计。整次诊断扫描和日志中的 Tprt 含回放开销，勿当作原生生产耗时。过线后开销只描述严格轨迹，放宽阈值可改变换根时刻和后续方向。

6. **精度代价**　[按校正来源归类](../../tests/perf_dav_cost.py)使用 `PYTHONPATH=. python -B tests/perf_dav_cost.py open-JOB-core32`，依赖上一步原始记录和审计报告。每次有效算符作用新增一个方向时，将两次检查之间的时间归给上一次检查时要求扩展的根。分箱下界包括在内，1e0 档包含所有 ≥1 的残差。单独核算首次投影和不新增方向的换根确认。该分解与双根联合过线后的开销有重叠，不能相加。

## Davidson 重启保留数

在独立性能目录使用 `PERF_SOCKET_ID=allocated sbatch --constraint=epyc9755 tests/perf_central.sbatch 7 core32 native 4`。第 2 个参数 core32、dav24 对应 Davidson 子空间容量 p=16、24。第 4 个参数为每次满空间重启保留的方向数 k。[restart_choices](../../tests/perf_plan.py) 允许 p=16 时 k=2、4、6、8，p=24 时 k=2、4。省略则沿用原流程。只限已揭盲 N=7、8 的双根 native 组。每作业单插槽 32 个物理核，和盲测分节点，临时文件按作业隔离。

两轮试验分别以当轮 k=2 为基准。用 [replay_verify.py](../../tests/replay_verify.py) 对每个 `open-JOB-core32 pair SCRATCH --reduced --skip-wide --open-pair` 复核，输出命名为 `qr-复核作业号-JOB.json`。再用 [perf_restart.py](../../tests/perf_restart.py) 的 `--qr N JOB:16:2 JOB:16:4 JOB:16:6 JOB:16:8` 逐轮审计，JOB 分别换成各组原作业号。核对同节点、从头求解、种子、扇区、原结果摘要及复核的超标根，保存核号、两根相对基准的最大能差与整程 RSS 采样最大值。复核重现超标也保留失败判定。

[block2 0.5.4 双根回调](https://github.com/block-hczhai/block2-preview/blob/v0.5.4/src/dmrg/sweep_algorithm.hpp#L2439-L2454) 先于本征调用。首轮测试在每档首键设置 `davidson_def_min_size`。从 `0990e4f` 起由 [paired.sweep](../../fsdmrg/paired.py) 按可选字段 `restart_keep` 在求解器初始化时设置，回调只负责逐键核对最小、最大维数。适用于 KeepOne 双根，要求 2 ≤ k < p。该字段计入检查点身份，不能中途切换。向量和作用结果按 p 预留，满空间时[保留 k 个方向](https://github.com/block-hczhai/block2-preview/blob/v0.5.4/src/core/iterative_matrix_functions.hpp#L1098-L1113)。未触发重启的键无直接收益。原配置不含此字段，沿用默认值。

本次目录 `perf-20261222/keep01`，整扫代码 `a68f30b`，后处理 `d7957f3`。保留输入清单、design.txt、每轮作业和 k 的 TSV、逐键记录、检查点和复核文件。实际部署的后处理副本为 restart_post.py，设置 `PYTHONPATH=.:tests`。N=7 用脚本原有的 `-B 1:128:1`，N=8 提交时用 `-B 1:96:1` 使两路各放两组，实得核心见 [四档对照](../DMRG优化清单.md#容量-16-的四种重启保留数)。N=8 第二轮作业 43810 超标，报告保留失败并返回 2。

早期对照路径 `perf-20261222/optrestart1`，代码 `ba4a562`。在同一隔离目录的计算节点运行 `PYTHONPATH=. python -B tests/perf_restart.py 7 43633:16:2 43634:16:4 43635:24:2 43636:24:4`，N=8 用 `8 43638:16:2 43639:16:4 43641:24:2 43640:24:4`。首项为总基准。passed 只表示双根数值通过，faster_within_budget 还要求扫描和整程都更快，两项常驻内存峰值分别至多提高 5%。作业 43632 在空闲节点分到第一路插槽，启动检查退出，未创建计算目录，保留原日志。

同机复测用 `optrestart2`，空闲节点通过 `PERF_SOCKET_ID=0` 明确选择第一路插槽，脚本仍核验实际 CPU 归属和物理核数。共享节点默认选第二路。N=7 顺序运行 `43654:16:2 43655:16:4 43656:16:4 43657:16:2`，两组比较平均时间与各自最大峰值。

## NUMA 内存位置

复用 [Slurm 入口](../../tests/perf_numa.sbatch) 和原生整扫。每台空闲 EPYC 9755 在每轮各提交两次 `sbatch --constraint=epyc9755 -w HOST tests/perf_numa.sbatch 7 local`，由 Slurm 分配两路各 32 个物理核，下一轮切到 `remote`。第二台机器按反序。确认每轮两项同时运行、不同插槽，下一轮原核号不变。两轮都验收后才扩到 N=8。使用独立目录和原有 inputs.sha256 检查，另存 design.txt、按提交顺序写的 n7w1.tsv 与 n7w2.tsv，每行依次是作业号、主机号和 local 或 remote。

1. 读 sysfs 的 cpu*/node* 和实际亲和性，在作业步调用 `srun --mem-bind=map_mem:目标编号`。节点号指一台机器内的 NUMA 域。NumPy 自带的 OpenBLAS 在分配临时工作区时另设 local 策略。仅在这条测试路径中，按 [bind_workspaces](../../tests/perf_numa.py) 的筛选条件，将符合本机库特征的进程私有匿名映射用 libnuma 的 mbind 绑到指定域并迁移其已驻留页。筛选依据是 local 策略、私有可读写匿名区域和 32 或 64 MiB 长度，迁移前须在新环境复核这些特征。生产路径不变。
2. 外部进程读取求解子进程的 numa_maps，按匿名且无文件后备的映射统计两个域内的实际页字节，同时读本任务 cgroup v2 memory.numa_stat 的 anon、file。每条记录含单调时钟起止，N=7 每隔 0.5 秒、N=8 每隔 2 秒采一次。原 20 毫秒 RSS 计时保留。用每档 phase_marks 取完整落在扫描期内的样本。逐次求解进程目标比例和每档任务匿名内存汇总比例均须 ≥99%。页驻留比例不等于访问流量比例。
3. 每份末态在副本上用 [replay_verify.py](../../tests/replay_verify.py) 的 `--reduced --skip-wide --open-pair` 复核。复用 [重启试验的检查](../../tests/perf_restart.py)，输出 qr-复核号-原作业号.json。用 `PYTHONPATH=. python -B tests/perf_numa_report.py 7 n7w1.tsv n7w2.tsv` 汇总。报告嵌入原始页样本、各档时间窗和逐组核号，按主机及物理核匹配本地和远端。数值或页分布验收失败时保留报告，返回码 2。

**部署与失败记录**　research-cluster 的 `/work/example/dqcp_dmrg/perf-20261222/numa03` 对应整扫 `defe6d1` 与审计 `2c18982`，部署目录中保留输入清单、事先写定的判据、Slurm 日志、检查点、逐键计时和页记录。[优化清单](../DMRG优化清单.md#numa-四组交叉试验) 给出各组时间和精度判定。

前两个目录只作诊断。numa01 的 43816 预检因 shell 引号提前退出，43817–43823 确认机器拓扑与 Slurm 绑定。43824–43827 的采样器遇到 local 映射提前结束，整扫已完成但没有完整页记录。43828 的辅助脚本重名，改名后 43829–43830 完成。numa02 的 43832–43835 完整记录了页位置，远端组早期未满足 99% 门槛。43836 定位 NumPy OpenBLAS 的 mbind 调用。43837 短位掩码长度参数报错，43838 按机器字长修正，numa03 的 43839 通过单扫迁移复核。上述预检和诊断保留在原目录，均不参与性能汇总。

## 收缩与指令采样

1. 复用中央三键部署。仅在独立性能目录运行 `sbatch --constraint=epyc9755 tests/perf_central.sbatch 7 core32 kernel`，通过后才测 8。用同一算符和两根检查 Tasked 预排队列与 Nothing 直接收缩，保持原生轨迹。第 1、8、9、13、18 扫轮换先后，各方法两段、每段五次计时。两根都核验，计时取第一根。第 18 扫另用 glibc profil 对每段 MKL 映射组做 48 次调用，按文件偏移量、ELF 符号范围和 objdump 核查热点。只采样自己的进程，不采集其他作业。2 字节地址箱不等于精确的硬件事件计数。不得把不同地址区间单独重放的命中数解释成精确占时比例。
2. `blas` 模式需要在新的测试目录事先用 `gcc -O3 -fPIC -shared -std=c11 -Wall -Wextra -o gemm.so tests/perf_gemm.c` 编译[LP64 接口](../../tests/perf_gemm.c)，把二进制和测试源文件一起计入输入清单。仅此测试进程在导入 block2 前加载该接口，默认调用 MKL。回放时将独立的 DGEMM 调用在原版 MKL 和 SciPy 自带单线程 OpenBLAS 之间切换，保持计算精度、输入向量、算符及线程预算。额外一次非计时调用按线程统计 min(m,n,k) 为 ≤4、5–16、17–64、≥65 的乘法次数与 2mnk，必须与 block2 总量相符。不要将该接口用于盲测进程。
3. 复核用 `PYTHONPATH=. python -B tests/perf_kernel_report.py 7 JOB kernel` 或 `blas`。复用 perf_central_report.audit。轨迹耗时和峰值含探针。比较收缩请只取 low/high/high_by_bond。第 1、8 扫为低档，第 9、13、18 扫为高档。没有按 Davidson 迭代数加权。单独的 `python -B tests/perf_dgemm.py` 在第二路 32 个物理核上对照稠密 DGEMM，启动时设置 OPENBLAS_NUM_THREADS、MKL_NUM_THREADS、OMP_NUM_THREADS 均为 32，关闭 OMP_DYNAMIC 和 MKL_DYNAMIC。程序核对两个库的矩阵乘积与投影。
4. research-cluster 的 perf-20261222 下，kernel01 是预检，kern7a 和 kern7b 保留 Auto 在回放中段错误的 43605、43606，未确定底层成因。kern7c 的 43607 因运行时库映射跨度超限中止。kern7d 使用分段采样，43608 预检后完成 43609、43612。blas7a 使用独立 DGEMM 接口。已归档的每个复核文件记录了对应输入清单和复核脚本指纹。

## 小矩阵乘法分流

复用 block2 0.5.4 的 Tasked 队列，不改张量顺序与求解器。[block2 的 Fortran 调用](https://github.com/block-hczhai/block2-preview/blob/v0.5.4/src/core/batch_gemm.hpp#L206-L235) 在接口处交换操作数。这里的 A、B、转置和步长均按实际接收顺序，乘法是 C ← α op(A) op(B) + β C。m、n 是输出行列数，k 为收缩维数。仅处理 17 ≤ min(m,n,k) ≤ 64，仍使用 FP64 双精度。其余乘法保留 MKL。固定线程计数器，不存储矩阵副本。

| 开源组件 | 回放 / 完整扫描 | 条件及边界 |
|---|---|---|
| [AMD AOCL-BLAS 5.2](https://github.com/amd/blis/blob/5.2/config/zen5/bli_cntx_init_zen5.c) | `band` / `scanband` | 私有 LP64 动态库，检查库散列、Zen 5 分派和单线程。调用原生 dgemm_。另有 `scanright`，仅在从零计数的 N–(N+1) 键启用，逐键检查其他位置命中必须为零 |
| [LIBXSMM 2.1.0](https://github.com/libxsmm/libxsmm/tree/2.1.0) | `xsmm` / `scanxsmm` | 库自身即时编译并缓存乘法，只用 α=1、β=0 或 1、A 无转置、B 无转置或转置、mnk ≤ 64³。其余或分派失败退回 MKL。实测自动选择 cpx。回放按上述先后把每个退回乘法只记一次 |

**复现**　在独立测试目录构建，每个目录只用一个候选库。AOCL 使用 conda-forge 的 `aocl-blas-5.2-hc65338a_0` 解出的 `libblis-mt.so.5.2.0`，接口沿用上一节的 gcc 命令。LIBXSMM 的预编译包需要比节点更新的 glibc，采用[源码包](https://github.com/libxsmm/libxsmm/archive/refs/tags/2.1.0.tar.gz)，SHA-256 为 `704ed8f99b61a767798ed1ee1cadc5d185ca449f466a2bae37930f68c65961e9`。在 EPYC 9755 计算节点解压，在源码根目录运行 `make -j8 STATIC=0 FORTRAN=0 BLAS=0 clib`，然后在测试目录执行下列命令。变量 root 指向编译后的源码根目录。

```bash
cp "$root/lib/libxsmm.so.2" .
gcc -std=c11 -fPIC -shared -O3 -Wall -Wextra -Werror -DPERF_XSMM \
    -isystem "$root/include" -o gemm.so tests/perf_gemm.c \
    -L. -l:libxsmm.so.2 -Wl,-rpath,'$ORIGIN'
sha256sum libxsmm.so.2 gemm.so >> inputs.sha256
```

AOCL 则将其库和接口的散列加入清单。每组分别提交 `native`、回放和完整扫描，例如 `sbatch --constraint=epyc9755 --mem=8G tests/perf_central.sbatch 7 core32 scanband`。N=8 用 12G。32 个物理核、库内单线程，先核实节点和空闲插槽。仅在 [eff_ham 两个回调之间](https://github.com/block-hczhai/block2-preview/blob/v0.5.4/src/dmrg/sweep_algorithm.hpp#L2438-L2478) 切换整扫内核。LIBXSMM 在各键局部求解结束时查询注册表，N=7、8 的检查线分别为 32、128 MiB。查询开销计入整扫，注册表大小不能代替实测进程峰值。回放的 first_seconds 含首次分派、计算及计数。

在计算节点用 `PYTHONPATH=. python -B tests/perf_band_report.py 7 PROBE NATIVE SCAN` 复核。LIBXSMM 加 `--xsmm` 放在 N 前。仅右键的探索对照用 `--right 7 NATIVE SCANRIGHT`，仅检查完整扫描，独立回放状态不变。可追加对照对，耗时取各组均值，内存取各组最大值。passed 表示该报告内的数值检查，fits_memory 要求扫描和进程峰值都在基线的 105% 以内，faster_within_budget 还要求扫描和整程均提速。完整结果见[优化清单](../DMRG优化清单.md#最短边-1764-的矩阵乘法)。

原始文件位于 research-cluster 的 `perf-20261222`。optband1 为 AOCL，optxs1 为编译记录，optxs2 为 N=7 初测，optxs3 为退回统计与 N=8，optright1 为右键对照。接口预检 43663 检查 180 例，43674 检查 360 例，43681 扩至含方阵边界在内的 720 例。43685 插槽不符，在运行前退出，取消其汇总 43686 后由 43687 和 43688 接续。43691 所在节点缺 gcc，43692 在有编译器的节点构建并重过 180 例。原日志均保留。

再次部署时直接使用[统一预检](../../tests/perf_gemm_smoke.py)。各库单线程，在对应目录运行 `python -B tests/perf_gemm_smoke.py band` 或 `xsmm`。覆盖转置、非紧凑步长、缩放、边界、输出保护区及 MKL 退回。optsmoke1 的双库预检（原附件 gemm-check-43702.jsonl）中，各 720 例通过。该处命中比例只描述测试用例。

## 算符缓存与收缩次序

复用 [local_eigs.action](../../tests/local_eigs.py) 创建的 block2 0.5.4 实数 Tasked 队列。每次局部哈密顿量作用记作 Hₑff x。对队列中连续的两次乘法，[原实现](https://github.com/block-hczhai/block2-preview/blob/v0.5.4/src/core/batch_gemm.hpp#L564-L575)先算 W = X R，再将 α L W 累加到结果。X 是当前向量的一块，L、R 是本键固定的左右算符，转置已吸收进记号。Fortran 接口收到的第一乘 A 是 R，第二乘 B 是 L。只读算符与临时工作区指针不可混用。

1. 先逐线程记录第一根的完整调用对，检查 X 范围、系数、临时矩阵衔接和步长。再用第二根核验顺序、常量块、X 偏移和形状。最短边 17–64 的首乘按右算符、转置、步长、维度、系数和 X 子块识别。每次换向量都重新计算依赖 X 的乘积。队列结束即释放，绝不跨键沿用地址。
2. `reuse` 以 oneMKL 的 `MKL_Domatcopy` 存储转置或缩放后的连续矩阵，原本无需改变的矩阵不复制。每个格式只建一次，按组内 2mnk 总量除以对齐后的存储字节数排序，固定 16 MiB 或 128 MiB 的数据上限，超额保留原调用。可另外用 `pack` 预检 [oneMKL 原生打包](https://www.intel.com/content/www/us/en/docs/onemkl/developer-reference-c/2024-0/cblas-gemm-compute-002.html)。报告里的 mkl_bytes 是根据库查询计算的全量需求，不是实分配。每个键的缓存分开释放，不能把各采样点的需求相加当峰值。
3. 换序方案只为原两乘中至少一个满足尺寸条件的乘法对做选择。若先算 L X 既减少 2mnk 又不扩大 W，则存下换序标记，仍用原 MKL 和线程私有 W。最多 32 线程，每线程 8192 对，标记表共 256 KiB。只允许连续配对的实数队列。出现未验证的分组、布局或工作区必须停测。
4. 最新回放对原生、只查表、换序、实际读取缓存四路按正反序轮换。每路两段，每段五次第一根热计时，另核对两根作用与残差。lookup_ms 只适用于预处理矩阵的查表对照。packed.ms 表示实际使用紧凑副本，order_ms 表示换序。cold_s 包括两根跟踪、验证、计划和缓存构造。换序热计时也含配对检查。整个进程峰值包含所有方案和原生扫描，不能用作换序单独内存或生产整扫提速的证据。

**计算节点复现**　在新目录按上一节准备清单。MKLROOT 指向 venv_block2，保持原有 32 物理核与库内单线程。编译节点须有 GCC。先做单线程接口预检，然后按 N=7、8 逐级执行。

```bash
gcc -DPERF_REUSE -isystem "$MKLROOT/include" -std=c11 -Wall -Wextra -Werror \
    -O3 -shared -fPIC tests/perf_gemm.c -o gemm.so
sha256sum tests/perf_reuse.h gemm.so >> inputs.sha256
for m in reuse pack; do
    OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 MKL_NUM_THREADS=1 python -B tests/perf_gemm_smoke.py "$m"
done
sbatch --constraint=epyc9755 --mem=8G tests/perf_central.sbatch 7 core32 reuse
PYTHONPATH=. python -B tests/perf_kernel_report.py 7 JOB reuse
sbatch --constraint=epyc9755 --mem=8G tests/perf_central.sbatch 7 core32 locality ../optreuse3/open-43715-core32
```

**输入块复用**　`locality` 复用 [checkpoint.restore](../../fsdmrg/checkpoint.py)、[paired.solve](../../fsdmrg/paired.py) 和 [perf_run.check](../../tests/perf_run.py)。上述命令复现 43738，N=8 对应 `8 core32 locality ../optreuse3/open-43717-core32`，申请 12 GiB。两次均在 optreuse7，保留源结果、清单、复制的检查点和续算结果的哈希。只接受已公开的同尺寸、同配置、通过末态检查的完整双根作业。记录的 sweep_s 含回放，rss_kib 含末态核验。

在每个键的一次作用内，用 X 的元素偏移、列步长和行列数识别视图。`first / x_blocks` 是全体线程对每个视图的平均引用次数，`first / x_worker_blocks` 先在各线程内去重，同一块跨线程各计一次。只按键累加计数，不跨键合并地址。`x_adjacent` 只统计同线程筛出目标首乘后相邻的相同视图，中间可能有其他乘法。各 bytes 字段按每元素 8 字节核算逻辑矩阵大小，不测量硬件缓存或内存带宽。不同视图可能覆盖部分相同的元素，不同地址也可能存有相同数值。

**审计记录**　research-cluster 的 perf-20261222 下保留 optreuse1–5、optreusecheck 和 optreusecheck2。43710 的 1 MiB 不足以容纳原生打包块，43711 核对查询值，43712 以 12 MiB 验证。43713 误用同名 Fortran 导出导致预检段错误，按 mkl_trans_names.h 选 C 导出后 43714 通过。43721 和 43725 的预检分别误查快速路径配对计数和使用了换序后的空命中表，修正后 43722、43726 通过。43734 的测试参考在更换向量后仍指向已建计划，改为每轮用原生 MKL 形成参考。43735 统一预检（原附件 reuse-smoke-43735.jsonl） 两种缓存各 160 例均通过，覆盖同地址修改 X、非紧凑步长、仅一段满足尺寸条件和两种转置。实际 DMRG 回放自始独立保留原生双根参考。

## 真实队列整扫

**复用边界**　[block2 的双根求解](https://github.com/block-hczhai/block2-preview/blob/v0.5.4/src/dmrg/effective_hamiltonian.hpp#L1748-L1790)在扫描回调之后预计算队列。[建队](https://github.com/block-hczhai/block2-preview/blob/v0.5.4/src/core/tensor_functions.hpp#L68-L130)可以动态分配，独立回放的任务序号不能直接用于整扫。[原生 Tasked](https://github.com/block-hczhai/block2-preview/blob/v0.5.4/src/core/batch_gemm.hpp#L1613-L1688)把已完成的队列静态切片，执行成对乘法，按线程分配临时块 W 及输出，最后树形归约。保留这些实现以及原 MKL、Davidson 和双根截断。现有 Python 绑定不能直接修改乘法描述符，所以增加一个仅供性能测试的 C++ 适配器。

**接入**　通过 [pybind11 conduit](https://github.com/pybind/pybind11/blob/master/include/pybind11/conduit/pybind11_conduit_v1.h) 检查类型和编译器 ABI，在回调期间保留队列所有者。导入 block2 前在测试进程加载 x.so，向该 wheel 自带的 libgomp 转发并行区域。第一次独立双根作用识别 Tasked 区域。每个键仅在真实队列首次执行前整理一次，之后直接复用。结束即断开绑定。扩展不写入环境或生产包，不设置全局预加载。仅支持此版 32 个物理核、LP64、双精度实数、每组一对乘法的队列，最多 150000 对。升级须重新核查。

- `scanx` 用 X 偏移、行列数和行步长识别输入。将同一 X 的乘法切为小组，每组估计乘加量上限为整键总量的 1/(32×12)，单次乘法对不再拆分。按工作量从大到小，将小组分给仍有位置且负载最低的线程。每个静态切片内再按 X 和原任务号排序。成对原地置换两段描述符，矩阵和向量不复制。同一输出的浮点加法顺序可能变化。
- `scanorder` 复用最短边 17–64 的换序判据。仅对 X R 后左乘 L 改为 L X 后右乘 R 能降低乘加数且 W 放得下的项，设置原生 `acidxs=3`。两段的转置、缩放、步长和输入位置随之调整。决策保存在当键队列中，临时空间另计。此前独立热回放的 256 KiB 表不计作此处实测内存。
- `scanboth` 先换序，用新乘加量分组，保持原 X 身份。三个候选都在第 1 至 18 扫的中央三键启用，其他键及测量均用原生路径。首次双根自检、建表、内核和检查点时间都计入整程。

**复现**　research-cluster 的 `perf-20261222/optxcheck` 保存 [v0.5.4 源码包](https://codeload.github.com/block-hczhai/block2-preview/tar.gz/refs/tags/v0.5.4)，SHA-256 为 `3902b0ed8f7a3b6cb78dbada9fb5bba751f31674f8420e75edfa9cde71be1c54`。43742 确认绑定及运行库。43743 因 C++ 名称冲突和枚举命名空间未通过编译，修正后 43744 在 optxbuild 编译通过。N=7 整扫目录 optx1，代码 `0f2dbec`。N=8 与两个尺寸的补充检查使用 optx2，代码 `4de258e`。两者使用同一 x.so。两次汇总均用 optx2 的脚本。计算节点上在新目录沿用中央三键的输入清单和单线程数学库。

```bash
g++ -std=c++17 -D_GLIBCXX_USE_CXX11_ABI=0 -fvisibility=hidden -O3 -Wall -Wextra -Werror \
    -isystem ../optxcheck/block2-preview-0.5.4/src/core -fPIC -shared tests/perf_x.cpp -o x.so -Wl,-z,defs
sha256sum x.so ../optxcheck/b2.tar.gz >> inputs.sha256
sbatch --constraint=epyc9755 --mem=8G --export=ALL,PERF_SOCKET_ID=allocated tests/perf_central.sbatch 7 core32 scanx
PYTHONPATH=. python -B tests/perf_x_report.py 7 NATIVE_ID X_ID ORDER_ID BOTH_ID
sbatch --constraint=epyc9755 --mem=8G --export=ALL,PERF_SOCKET_ID=allocated tests/perf_central.sbatch 7 core32 xcheck ../optx1/open-43747-core32
```

**验收**　四种模式依次为 native、scanx、scanorder、scanboth。N=8 申请 10 GiB。allocated 要求整个 CPU 集合落在同一插槽，逐核检查和单硬件线程绑定照常执行。各作业单独的进程、临时目录和控制组，调度配额按物理核与硬件线程分别核对。原表字段 `before/after` 是所有乘法对按线程内去重后的 X 视图总数，`runs_before/after` 是连续同一 X 的段数，`weighted` 逐键乘实际作用次数再累加。两倍 `old_work/new_work` 给出换序前后的理论浮点操作量，线程切片和负载按静态分配推算。不能据此声称实测缓存命中率。`plan_bytes` 是容器空间估计，峰值看 profile_scan、ru_maxrss 和 cgroup。

正式计时外，`xcheck` 在第 2 代原生检查点副本上重放末两扫，6 个中央问题分别用三种调度和同队列原生结果核对两根。必须实际触发换序，作用相对差 ≤10⁻¹⁰，局部残差 ≤10⁻⁹，末态物理残差 ≤10⁻⁶。整扫精度按原有 audit，并要求相对同轮原生的两根能量差 ≤10⁻⁸。速度门槛仍是扫描和整程都更短，扫描与进程峰值各增幅 ≤5%。拒收时保留报告及失败判定。

## 独立性能对照

[DMRG 优化清单](../DMRG优化清单.md) 跟踪已完成和待验证项目。N=7 五档测试（原附件 scale7-43560.json） 使用下方同一组件，提交版本 `87f997e`，作业 43555–43559，复核 43560。五档各测一次，均为共享节点。32 核扫描用时最短，16 核消耗的核时最少。早期 16 核更快的记录保留，需控制节点差异后复测。原始数据和审计脚本保存在 research-cluster 的 `/work/example/dqcp_dmrg/perf-20261222/scale7-01`。

research-cluster 的 `/work/example/dqcp_dmrg/perf-20261222` 存放独立版本 open01–03、audit01、运行日志、完整检查点及散列清单。未导入 ED 数据或盲测输出。每版在空目录放置 fsdmrg 源文件、scripts/compare_blind.py、tests/perf* 与已公开的小 N 输入，再执行 `sha256sum fsdmrg/*.py tests/perf* scripts/*.py configs/*.json > inputs.sha256`。Slurm 入口会校验该清单。测试按照项目约定使用 EPYC 9755 物理核。

- **OpenMP 和 MKL**　`python tests/perf_plan.py 7 --list` 列出案例。单机每个案例分别执行 pair 和 current。例如 `sbatch -c32 --mem=16G -t 04:00:00 tests/perf.sbatch 7 pair core32-mkl2`。总核数 T 取 16、32、48、64、96。MKL 为矩阵运算库，算符阶段的内部线程 B 取 1、2、4，`ab.make_driver(n_threads=T,n_mkl_threads=B)` 使用 T/B 个外层任务线程，其他阶段由 block2 调节。固定总核数和初始条件，核对 full.log 中的实际配置。
- **内存**　共用 core32 控制组，每次只改一项。Davidson 上限 16、24、32、48，临时目录使用共享盘、节点临时目录或 /dev/shm，扰动采用低、中、普通内存模式。检查点始终写在共享盘。tmpfs 需单独作业，确认挂载类型及容量，并结合 cgroup_peak_bytes 与进程峰值，缺少控制组统计时不宣称总内存收益。
- **等精度**　每个 M 从原始种子重跑相同升档前缀，保留最后两次无噪声扫描。完整日程为基线，`PYTHONPATH=. python -B tests/perf_compare.py BASE_PAIR BASE_J TEST_PAIR TEST_J` 比较各项。保留失败点。报告每档实际键维数 used 和通过检查的最低已测 M。KeepOne 会补回量子数块，实际维数可偏离名义 M。性能一致性仅供诊断，独立验收另需重启对照与冻结参考比较。

**跨节点**　现用 venv_block2 保持原样。隔离目录 mpi 使用 block2-mpi 0.5.4、mpi4py 4.1.1 和 Open MPI 5.0.11，见 [安装条件](https://block2.readthedocs.io/en/latest/user/installation.html)。wheel 的 libmpi.so 是链接脚本，隔离目录保留原件 libmpi.so.ld，将运行时链接指向同目录 libmpi.so.40。MKL 和 NumPy 等只复用原库。设置 `MPI_ENV=/work/example/dqcp_dmrg/perf-20261222/mpi` 并导出后，示例为 `sbatch -N2 -n2 --ntasks-per-node=1 -c2 tests/perf_mpi.sbatch pair`。固定总核数时另测单机 1×4 和 2×2。作业 43540 单独验证了集群 Open MPI 4.1.1 的 InfiniBand 链路。隔离版日志有 PMIx 的 psec/munge 组件警告，尚未确认 DMRG 实际网络传输方式。

**划分和复核**　复用 [ParallelRuleSimple.I](https://github.com/block-hczhai/block2-preview/blob/v0.5.4/src/dmrg/parallel_simple.hpp) 按最小站点分配整组自旋分量及共轭项，常数只在根进程保留。N=4 逐项重构检查分片总和，双根 260+140 项，J 为 236+116 项。每个目标全体进程共用一次局部求解、一个共享临时目录及一套 MPS。根进程写最后两档检查点，由独立的非 MPI 进程复用 paired.measure、verify_state 和物理 H。全量集合检查和单进程全构型测量限小系统，扩展前需改用可扩展审计和已核验的 QR 测量。

**2026-12-22 的 N=4 功能验证**　43542、43545 测 MKL，43543、43544、43546–43551 测 MPI，43552–43553 重复单机控制。43554 将全部八组（原附件 perf_N4.json）与首组单机结果对照。三能量最大差 3.56×10⁻¹⁵ 以内，Δs 最大差 2.67×10⁻¹⁵ 以内，全态最大残差 1.78×10⁻⁹ 以内。双机双根扫描为 3.56、5.59 秒，J 为 3.21、5.10 秒。计时按各档最慢进程取值，未计物理测量。节点有其他作业，重复间波动大。双机没有显示加速，不能外推到大 N。

**双根 MPI 性能组**　research-cluster 的 perf-20261222/mpi7a 保留日志和输入。先在 N=4 用 43598 验证双机 IJ 分配，再做 N=7、8。指定 MPI_ENV 后，例如 `sbatch --constraint=epyc9755 -N2 -n2 --ntasks-per-node=1 -B 1:128:1 --distribution=block:block -c32 --mem=24G -t 01:00:00 tests/perf_mpi.sbatch pair 8 local`。只在第二路插槽的空闲物理核运行。shared 沿用共享临时目录。local 使用节点 /tmp 存 MPO 与环境，MPS 写共享目录。balanced 再把四费米项改用 [ParallelSimpleTypes.IJ](https://github.com/block-hczhai/block2-preview/blob/v0.5.4/src/dmrg/parallel_simple.hpp#L66-L89)，单体项仍用 I。逐项核对重构，再由独立非 MPI 进程重载两代并做全态核验。复核命令 `PYTHONPATH=. python -B tests/perf_mpi_report.py 7 43599 43600 43601 43602 43603 43604`。首项必须为单进程 32 核。脚本比较对应尺寸已公开 DMRG 双根，报告扫描耗时、每秩高水位、前两扫和剩余扫，退出码 2 表示数值拒收。

**通信口径**　新增 N=4 作业 43614 和本轮 N=8 双机控制用 UCX_LOG_LEVEL=info 确认 inter-node tag 路径 rc_mlx5，早期日志未验证。保留 PMIx 组件警告。原生 [Tidle](https://github.com/block-hczhai/block2-preview/blob/v0.5.4/src/core/parallel_mpi.hpp#L119-L135) 计同步屏障，Tcomm 含阻塞通信中的等待。[按秩平均](https://github.com/block-hczhai/block2-preview/blob/v0.5.4/src/dmrg/sweep_algorithm.hpp#L3146-L3154)后随扫累计，不能再与 Teig 等相加。[perf_collectives.py](../../tests/perf_collectives.py) 单独用同一 MPI 环境、双机各一物理核、srun --mpi=pmix_v3 --cpu-bind=cores 执行，输出取 rank 0。用合成 FP64 向量模拟 [局部乘法后的求和](https://github.com/block-hczhai/block2-preview/blob/v0.5.4/src/core/parallel_tensor_functions.hpp#L51-L55)、[方向和状态广播](https://github.com/block-hczhai/block2-preview/blob/v0.5.4/src/core/iterative_matrix_functions.hpp#L968-L1166)。每方式预热一轮，正反顺序各五轮，每轮 16 组，按最慢秩取时间后报告中位数。只覆盖通信，无实际求解器变更。

## 历史组件和源码指纹

| 来源 | 可复用的部分 | 适用界限 |
|---|---|---|
| [v0.0.1 交接记录](../../../../older/pre-split/v0.0.1/docs/dqcp_dmrg_v001_conversation_report_zh.md)、[v0.0.2 operator_bridge.jl](../../../../older/pre-split/v0.0.2/src/operator_bridge.jl) | `build_model_terms(N,g)`、`operator_term_checks(model)`、`terms_to_opsum(terms)`，复查 QN 和常数项 | 旧 ITensorMPS 路线，部分文件仅在本机主工作区。两版同源 |
| [v0.1.0 spinfree.py](../../../v0.1.0/fsdmrg/spinfree.py)、[v0.2.0 run.py](../../../v0.2.0/fsdmrg/run.py) | `to_spinfree(op,N)` 返回常数、积分和往返检查。原单根入口保留 `sa2` 初始化与 `addition` 注入 | 对角 SU(2) 与双 SU(2) 不同。`sa2` 在初始化后拆根并用投影，不用于全程态平均 |
| [Schmidt 切分](../../tests/schmidt_symmetry_gain.py) | `schmidt_blocks(N,st,x,mcut)`、`multiplets(spec)`、`kept(mult,eps)` 评估单态截断 | 公开样本诊断。评估混合密度矩阵须保留同一切分的相对基底，不能合并两列谱 |
| FuzzySphereCore（原附件 solvers.jl）、SO5DQCP（原附件 SO5DQCP.jl） | 候选 `lowest_states(H;method=:iterative,nev=k,atol=a)` 是重启块 Rayleigh–Ritz，返回 `StateSet`。`build_sector(N;two_L,q1,q2)` 生成耦合角动量基 | 固定总 L 的基底不同于固定 Lz 的 Fock 位串。仅在相同精度实测显示局部求解占主导后评估替换。Block Lanczos 与态平均是两个独立选择 |

research-cluster 的根目录为 `/work/example/dqcp_dmrg/`。Python 3.9 环境 `venv_block2/lib/python3.9/site-packages/` 已核对 block2 0.5.4、NumPy 2.0.2、SciPy 1.13.1。安装版 `pyblock2/driver/core.py` 与 [上游 v0.5.4](https://github.com/block-hczhai/block2-preview/blob/v0.5.4/pyblock2/driver/core.py) 的 SHA-256 一致，前 12 位 `0f304a6e1c53`。未核验编译产物与源码的逐位对应。


