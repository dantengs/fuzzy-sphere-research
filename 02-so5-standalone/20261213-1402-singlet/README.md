# SO(5) DQCP 独立整链程序

固定版本 [standalone-v4-frozen-20261212](../../24-mc-development/so3-ritz/docs/release-20261212.md) 记录分支取舍、旧链兼容边界和标杆复算条件。

适用于半填充球面最低 Landau 能级、连续高斯场、二阶求积传播、逐片 pCN、时间零模集体更新和反射闭合端点。生产入口是一条逻辑链一个 Linux C++17 进程。调度层用 Slurm 数组并行多条链。原版的其他算法与历史战役脚本只保留在对照目录。

| 目录 | 职责 |
|---|---|
| `configs/` | 固定小例、N=8 短链、整链的完整物理参数和流编号 |
| `frontend/` | Python 生成输入表和 PCG64 初态、冻结快照、提交作业、归档和离线分析 |
| `backend/` | C++ 独立抽样、传播、接受判定、Green、Wick 收缩、原始量分块、续算 |
| `cluster/` | Slurm 单核作业、主机与库信息、退出状态 |
| `validation/` | 独立非零场 Fock 核验、有限投影 ED、角动量相位和场重放 |
| `tests/` | 解析例、短链标杆、强制重放、续算与回滚、旧整链读取和特定场重放 |
| `reference/dqcp_v2/` | 自带的 v2 Python/Numba 和原生加速代码快照，仅供对照 |
| `../dqcp_data/` | 独立数据目录，含 `fixtures`、运行证据和只读分析归档，不进入代码库 |

前后端只共享文件格式。C++ 可直接用只读输入和 OpenBLAS 运行，无 Python 回调、Numba、解释器或原工程路径依赖。数学习惯与归一化（原路径 `docs/physics.md`） 和 设计与验收约定（原路径 `docs/contract.md`） 给出适用范围。

## 构建与使用

在 Linux 源码根目录运行。需要支持 `__float128` 的 GCC、GNU Make、OpenSSL 开发包、libquadmath 和 OpenBLAS。支持常见 LP64、ILP64 和 SciPy 前缀符号，启动时检查整数 ABI。声明的动态库须能独立加载其依赖。Python 使用 3.9 以上版本、NumPy、SciPy。旧后端重建另需 Numba 和 threadpoolctl。严禁 fast-math 和隐式 FMA。下面的 `BLAS` 指向实际共享库绝对路径。

```bash
export OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 MKL_NUM_THREADS=1
D=$(realpath ../dqcp_data)
make OUTPUT="$D/build/dqcp_cpu"
python -B -m frontend.run configs/tiny.json "$D/demo" --binary "$D/build/dqcp_cpu" --blas "$BLAS"
python -B -m frontend.analysis "$D/demo" --output "$D/demo.json"
```

若准备端和计算节点分开，先用 `python -B -m frontend.run configs/tiny.json "$D/standalone" --prepare-only` 取得摘要，连同两个输入文件一起传递。在计算节点只需启动下列程序，`ATTEMPT` 每次唯一，`SHA256` 使用准备端给出的值。

```bash
"$D/build/dqcp_cpu" "$D/standalone/input.bin" "$D/standalone" "$BLAS" "$ATTEMPT" "$SHA256"
```

## 集群工作流

在可编译的登录节点生成一个**新的**只读快照。首次使用修复版本时重新冻结源码，旧发布目录仍会运行旧脚本。确认标杆作业日志退出码为零及各报告通过后，再按需提交整链。同一快照可重复用于短测和断点续算。相同数组编号绑定相同的逻辑链，不受作业号或节点影响。

```bash
R=$(realpath -m ../releases/new)
python -B -m frontend.submit freeze "$R" "$BLAS"
python -B -m frontend.submit benchmark "$R" "$BLAS" "$D/check" "$D/fixtures"
python -B -m frontend.submit run "$R" "$BLAS" "$D/n8" n8.json --chains 0
python -B -m frontend.analysis "$D/n8/chain-0" --output "$D/result.json"
```

- 在同架构 AMD 节点复现实测时，冻结命令可加 `--arch=-march=znver3`，提交可加 `--node epyc7j13-256-1`。不同硬件或 BLAS 须重新通过小标杆。生产目录与快照、源码分离。需要自定义参数时先把完整 JSON 放在 `configs`，再冻结。
- `--chains 0 1 2` 提交三个独立任务。完整分析给出复数分子、分母、比值及逐截面对的单态和纵向连通量。独立链数达到三条时给出整链删一误差和协方差因子。三个时间块共用同一条链。未做谱拟合或连续极限外推。多点调度详见任务计划（原路径 `docs/campaign.md`）。
- `--stop-after S` 可用于本地命令验证停止。再次运行同一目录、同一输入与可执行程序即可恢复。大轨迹按测量段写出，校验后发布代目录并更新 latest。最新代损坏时只恢复完整且校验通过的旧代。两代共享的历史段损坏可能导致均无法恢复，此时程序停止。旧程序、不同 BLAS、不同输入或注入模式均不能混用断点。
- `python -B -m frontend.compact RUN NEW` 把完整链转为只读分析包。它保留分块原始和、标量序列、压缩接受位、随机字、极端样本及原数组摘要，逐项验证重读结果和分析一致性。精简包不能续算。此命令本身不删除源数据。

## 盲分析与独立验证

[S1 单态负值审查](../../24-mc-development/so5/dqcp_standalone/docs/singlet_results.md) 在固定投影长度、相同插入截面逐项比对小系统的完整单态矩阵，再重放 N=8、12 的极端构型和对照。
[事前规则](../../24-mc-development/so5/dqcp_standalone/docs/singlet_protocol.md) 和 [观测封存](../../24-mc-development/so5/dqcp_standalone/docs/singlet_seal.md) 分离采样、参考计算与历史诊断。当前单态结果不支持可靠提取能隙。

[LQ1 相关多态联合拟合](../../24-mc-development/so5/dqcp_standalone/docs/lqcd.md) 通过 `frontend.lqcd_study` 分析 T 三算符矩阵，按预登记对拟合窗口和态数作模型平均。
[比较结果](../../24-mc-development/so5/dqcp_standalone/docs/lqcd_results.md) 含原 PP1 探索性复算及独立短投影对照，保留弱辨识和删组失败。

[物理算符同场重放](../../24-mc-development/so5/dqcp_standalone/docs/physical.md) 通过 `frontend.remeasure measure --physical` 输出 ∂J 四算符和 T 三算符矩阵。
[PP1 登记](../../24-mc-development/so5/dqcp_standalone/docs/physical_protocol.md) 固定新链、留出角色、方向和时间窗，[执行锁](../../24-mc-development/so5/dqcp_standalone/docs/physical_lock.md) 绑定采样前的代码与输入。
[实测报告](../../24-mc-development/so5/dqcp_standalone/docs/physical_results.md) 和 [44 行结果](../../24-mc-development/so5/dqcp_standalone/docs/physical_methods.md) 保留两个尺寸的主比较、失败和成本。
仅 N=12 的 ∂J 中点信噪比通过同场优势判据。两尺寸均未确证 T 的能隙提取更稳定或固定总预算收益。

[双算符与时间相关分析](../../24-mc-development/so5/dqcp_standalone/docs/crossfit.md) 提供交叉拟合、噪声约束投影、相关谱拟合、时间滤波与移位变分入口。
[八组旧链结果和合成反例](../../24-mc-development/so5/dqcp_standalone/docs/crossfit_results.md) 给出配对误差、成本、失败率及适用边界。
[镜像锚点诊断](../../24-mc-development/so5/dqcp_standalone/docs/anchor_measure.md) 直接读取 v4 逐锚补测包。这些探索结果不改变生产主值和判据。

已有双算符测量的封存、匿名拟合、解盲和只读复核见归档重分析（原路径 `docs/masked.md`）。重复使用旧链的结果仅作探索，不进入新样本的生产验收。

[变分补测说明](../../24-mc-development/so3-ritz/docs/variational.md) 给出了如何从整链或精简包重建测量场，保留逐磁分量的双算符矩阵，再分开训练与验证。新基用于探索。六组盲分析可预先设置 `retain_full_grid`，保留早时间和窗后数据。

生产能隙研究使用 盲分析工作流（原路径 `docs/blind.md`）。`frontend.blind` 预先登记规则，由三档 PQMC pilot 逐通道检验平台，锁定网格、投影和窗口，再提交基准、半步长和深投影各自的冷热初态独立链。静态表在 pilot 前生成一次。先完整冻结 PQMC 结果，再从独立入口 `validation.compare` 读取外部 ED 表。有限窗口的有效斜率通过筛查也不能证明已达到最低激发。示例参数只供流程测试。

## 固定标杆和验证级别

提交端与 Slurm 作业都校验冻结清单。配置须是清单中唯一登记的 `src/configs/*.json` 文件。提交记录包括配置摘要、配置内容和逻辑链号。计算端校验完直接解析同一份字节，使用 Slurm 数组编号覆盖链号。通过 `frontend.submit` 提交，避免手动 sbatch 丢失绑定信息。

标杆身份由 [固定摘要](tests/fixtures.sha256) 确定。提交和启动都核验 8 个必选文件及已提供的可选文件，每个可选组须成对出现。队列等待期间也不能增删整组。作业在私有暂存目录使用核对过的字节。单独校验可用 `python -B -m tests.fixtures "$D/fixtures"`。

常规强制回放测试检查整扫恢复。单独编译的 `make boundary` 测试按真实负阈值和两个相邻浮点数替换 log(u)，验证单侧 QR 路径与严格小于判定。仅测试二进制编入注入接口。`make physics` 在测试链接时拦截传播函数，验证 5 种破坏 J 恒等式的输入都被拒绝，程序不会提交受损状态。

日常使用 `benchmark`，无需重建参考链。固定标杆有 N=3 的逐层数据和 N=8 的 8 扫、3 次测量。若提供附加的 `spot.npz` 和 `bridge.bin`，还会分别检查高条件数和桥权重舍入场。归一化误差定义为 `abs(new-old)/max(1,abs(new),abs(old))`，binary64 主标杆上限为 64 ε，接受位、RNG 和整数逐值严格，重启数据逐字节一致。Numba 路径另列相对两个旧后端固有差异的增量。不得用新程序的输出覆盖旧标杆。

重建小标杆时，从 `reference/dqcp_v2/native` 使用 Makefile 的 `OUTPUT` 和 `COMPUTE_OUTPUT` 分别指定两个外置共享库，按 `cluster/reference.sbatch` 冻结版本并设置 `DQCP_PYTHON`，提交数组 0、1 到空数据目录。历史 N=8 特例首次抽取用 `tests.spot --legacy`、`tests.replay` 与 `tests.freeze_case`，均须通过原存档 SHA 校验。日常测试不依赖旧工程或历史整链。完整对照可在单链 0 首次验收时给 `frontend.submit run` 附加 `--legacy OLD_GUARDED`，只读旧数据。

重启检查比较按测量次序拼接后的所有逻辑数组，包括随机状态、接受位、场摘要和观测量。小例在第 4 扫正常停机、第 5 扫周期外停机、第 12 扫模拟最新代损坏。第 5 扫提前写出第一行测量会改变分段边界、`_trace_head` 和 `state.bin` 摘要，恢复后的逻辑数组仍须逐字节一致。

重建结果只作候选。作业号和耗时变化也会改变元数据的字节摘要。先核对候选的物理约定、原始数组和来源，经独立审查后，才可单独提交新的摘要清单并重新冻结。自动测试始终使用已登记的标杆。

版本 4 须在新目录重新生成输入。`integers` 第九项为实现修订号，C++ 读取时验证，代清单另存实现版本。版本 2 和 3 可各自离线分析，不能跨版本续算或混合汇总。历史场的验证工具只在临时副本中适配输入，保留原文件和摘要。

## 版本 4 的验证与运行诊断

标杆自动运行独立物理检查（原路径 `docs/validation.md`）、局部和集体更新的真实判定边界检查、场摘要重放。每次测量保存 32 字节辅助场摘要。`frontend.analysis` 与 `frontend.compact` 可用 `--top-k K` 选择各观测量的最大影响样本。完整的场只按需重建。下例中的 `RUN` 指向完整链或已验收的分析包，目标目录必须尚不存在。

```bash
python -B -m validation.replay "$RUN" "$R/build/dqcp_cpu_fields" "$D/replay" --top-k 3 --retain
```

可省略 `--retain` 只存报告。对于 N=8 或 N=12、g=1 且开启桥的链，可加 `--spot "$R/build/dqcp_cpu_spot" --blas "$BLAS"`，对同一构型比较默认 Green 路径与强制 binary128 重算。已有升精度标志时两次走同一路径。桥权重的测试 GEMM 顺序可能不同。上述结果只作诊断。历史链无中间场摘要时只证明随机状态和终场相符，详见设计约定（原路径 `docs/contract.md`）。

采样默认用 QR 三角因子的对角行列式与保守条件数上界。重叠矩阵、Green 诊断及参考回放保留完整检查。冻结构建的 `--arch='-march=znver3 -DDQCP_R_LOGDET=0 -DDQCP_R_SCREEN=0'` 可恢复采样的普通 LU 和 SVD 以作对照。筛选模式 2 同步执行完整 SVD 复核，1 启用筛选，0 关闭。禁用 N=16 专用传播可加 `-DDQCP_DYNAMIC_N16`。每个变体使用单独的新输出文件或发布目录。计时对照命令见 `python -B -m tests.performance --help`。

运行期保留 `UNRESOLVED_LONG_PRODUCT_CERTIFICATE`。确定性回归约束实现误差。物理模型、投影长度、时间步长和采样系统误差各自需要独立证据。
