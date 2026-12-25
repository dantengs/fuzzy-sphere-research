# 模糊球子空间求谱、成对抽样与标度维数

本页不含历史 MC 数据或物理结果。SO(5) 模型的 N 是每味轨道数，半填充时粒子数为 2N。固定 \(g=V_0=1\)。完整求解器、独立复算和小体系收敛检验分别存放。2.0.0 主求解器只用 Python 标准库。2.1.0 另用 C++17 和 NumPy。这两个源码包均可脱离此仓库的调度器、集群账户和历史算例使用。

## 从哪里开始

- [2.2.0 成对抽样源码](../../so3_deep/paired/README.md)复用有限试探列，在同一分层抽样中求标量与流的矩阵，传播共同真空及跨扇区相关性。[方案](paired/plan.md)、[物理约定](../../../../24-mc-development/so3-ritz/experiments/so3_deep/paired/design.md)、打包凭据（原路径 `paired/standalone/pairedsrc1.json`）和[合成测试审查](../../../../24-mc-development/so3-ritz/experiments/so3_deep/paired/reviews/matrix4.md)单列。私有源包为 scratch/so3_paired/pairedsrc1/so3-paired-2.2.0.zip，覆盖 3 ≤ N ≤ 12。正式计算还需要独立反向对照、封存和审核。
- [边界扩充检验](boundary/plan.md)是确定性计算，用于区分限制试探方向和实际测量 H 的影响。它与抽样结果分开签核。
- [Ising 基准](ising/plan.md)在两个自旋分量中用 N 个粒子，改用应力张量候选态定标。只检验共享抽样、矩阵求谱和统计处理，不能据此证明 SO(5) 试探空间的收敛性。
- [保留与重算说明](../../../../24-mc-development/so3-ritz/experiments/so3_deep/study/reviews/retired-states.md)记录已退役的确定性大向量及保留的小型证据。历史全向量复算入口须先检查适用范围。
- [2.1.0 独立入口](../../so3_deep/capped/README.md)与[公式](../../so3_deep/capped/THEORY.md)使用统一的 N 依赖公式。独立压缩包为 scratch/so3_capped/release1/so3-capped-2.1.0.zip。摘要（原路径 `capped/release1.json`）、[包检查](../../../../24-mc-development/so3-ritz/experiments/so3_deep/capped/reviews/release1.md)、[物理审查](../../../../24-mc-development/so3-ritz/experiments/so3_deep/capped/reviews/physics.md)和[计算判据](capped/plan.md)分别保存。C++ 使用 64 位占据字，可表示 3 ≤ N ≤ 16。验证范围受实际资源限制。2.0.0 的任意精度整数实现可处理不同的 N，采用更浅的试探空间。
- 直接使用 [2.0.0 命令行说明](../../so3_deep/README.md)及[物理与算法推导](../../so3_deep/THEORY.md)。发行包在独立工作树的 scratch/so3_deep/release2/so3-spectrum-2.0.0.zip。它含所有求解依赖，没有数据文件。压缩包摘要见 release2.json（原路径 `release2.json`）。
- 查看[标量子空间定义](plan.md)、[小尺寸独立对照](control/plan.md)、定标与交付约定（原路径 `publication.md`）和[旧方法的解析限制](../../../../24-mc-development/so3-ritz/experiments/so3_ritz_v1/dimensions.md)。物理上必须区分总角动量与磁量子数、单态与中性零权、变分间距与已收敛的能隙、有限尺寸比值与连续极限维数。
- 主计算与对照都在独立工作树的同一分支。对照从解析定义独立构造，没有给主求解器提供输入。历史 MC、旧 ED 谱与本征矢、拟合的目标维数均未进入数值源快照。

## 文件树

~~~text
dqcp_standalone/
├─ so3_deep/                        2.0.0
│  ├─ README.md, THEORY.md          入口、模型与推导
│  ├─ run.py                        按 N 写出 CSV 或完整矩阵 ZIP
│  ├─ pairs.py, projected.py        两体投影、内部旋转平均与矩阵元
│  ├─ ritz.py, calibrate.py         去除零方向、求根、标度维数换算
│  ├─ tests/test_block.py           人造矩阵测试
│  ├─ capped/                       2.1.0 独立源码
│  │  ├─ README.md, THEORY.md       构建、物理约定与复算说明
│  │  ├─ run.py, table.py           多尺寸入口、完整表和原始数据导出
│  │  ├─ orbit.cpp                  截断试探列、内部投影和完整 H 插入
│  │  └─ spectrum.py                度量筛选、变分求根和同真空定标
│  ├─ paired/                       2.2.0 统一成对抽样
│  │  ├─ paired.cpp, measure.py     占据标签与共用抽样
│  │  ├─ solve.py, joint.py         分扇区求谱、成对删组、比值误差
│  │  └─ run.py, README.md          独立包冻结、执行与核验
│  └─ validation/
│     ├─ explicit.py, tcheck.py     独立显式矩阵和 T 通道
│     ├─ neutral.py, ladder.py      小系统解析种子及多步 Krylov
│     └─ independent.py, assess.py  独立中性基底与冻结判定
├─ so3_ritz/                        1.0.0 有理数矩与 J 的独立求解
├─ so3_dimensions/                  1.0.0 定标与数值核查
├─ experiments/
│  ├─ so3_ritz_v1/                  两列基线、归档核查
│  └─ so3_deep/
│     ├─ plan.md, plan.json         事前定义和逐批作业
│     ├─ campaign.py, bundle.py     白名单、提交和阶段依赖
│     ├─ block_worker.py            互相隔离的求解作业
│     ├─ block_audit.py, proof.py   数学核对、验签和受控导出
│     ├─ records/, proofs/          作业实录与摘要
│     ├─ reviews/, failures/        独立审查、失败和修正证据
│     ├─ repeat.py                  逐字节重放首批失败的核对
│     ├─ release.py, portable*.py   打包和空目录命令行测试
│     ├─ paired/                     抽样任务、反向复算、精度核对与独立打包
│     ├─ boundary/                   内外方向和完整求和检验
│     ├─ ising/                      两分量模糊球对标
│     │  ├─ trial.py                 解析种子、共同分层、求谱与误差
│     │  ├─ reference.py             独立的完整空间 ED
│     │  ├─ ischeck.py, penalty.py   原始数据复算与四根独立检查
│     │  └─ publish.py, verify_table.py  受控导出、表格核对
│     ├─ artifacts.py               图表与归档公共代码
│     ├─ publish_block.py           主结果全量导出
│     ├─ verify_release.py          从归档矩阵独立重算并核对每一行
│     ├─ test_publication.py        人造数据测试，不生成物理证据
│     ├─ control/
│     │  ├─ plan.md, plan.json      独立试探和对照方案
│     │  ├─ control_worker.py       分开产生试探或参考谱
│     │  ├─ control_replay.py       基底、奇异值和每层空间验证
│     │  ├─ control_audit.py        末态、权重、重复谱和定标核查
│     │  ├─ publish_control.py      有限尺寸低态及收敛性诊断
│     │  ├─ tower.md, tower.py      偶极作用后谱宽的独立下限检验
│     │  ├─ repeat_control.py       改进真空探针修正后的重放绑定
│     │  └─ records/, proofs/, reviews/
│     ├─ filtered/                  额外逐步量子数投影的小系统对照
│     │  ├─ filters.py, ladder.py   稳定化、完整 H 递推与诊断
│     │  ├─ control_replay.py       另一套生成元和反向多项式递推
│     │  ├─ trial.py, TRIAL.md      从解析种子计算的独立试探包 1.0.1
│     │  ├─ package_trial.py        独立分发、源码摘要和非物理测试
│     │  └─ smoke_trial.py          空目录命令行及全深度检验
│     ├─ extension/                 追加 N = 8 的完整中性基底对照
│     │  ├─ large.py, prior.py      计算节点验证和前置证明认证
│     │  └─ publish_extension.py    与小球相同判据的独立汇总
│     ├─ capped/                    2.1.0 的运行与独立验证
│     │  ├─ design.md, plan.md      试探空间、误差项与预先固定的判据
│     │  ├─ build.py, native3.json  双重编译及已核对的原生库摘要
│     │  ├─ cap_worker.py           两组轨道求和及隔离输入
│     │  ├─ explicit.py, charges.py 显式基底的独立矩阵元对照
│     │  ├─ cap_audit.py            跨实现比较与灵敏性标记
│     │  ├─ reconstruct.py          独立广义本征方程和残差重建
│     │  ├─ campaign.py, proof.py   逐批隔离、输入和数据来源核验
│     │  ├─ package.py, portable.py 命令行打包与集群检验
│     │  ├─ publish_capped.py       全部深度、秩和阈值的归档
│     │  ├─ verify_release.py       独立重算全部比较和签名数值
│     │  ├─ readback.py             脱离仓库用十进制复算全部根的矩
│     │  ├─ retention/             相邻层的度量截断和变分上界检验
│     │  └─ records/, proofs/, reviews/, failures/
│     ├─ response/                  S 与调谐算符的连通跃迁和矩阵检验
│     │  ├─ plan.md, plan.json      物理约定、归一化和预定分组
│     │  ├─ response.cpp, measure.py 两套算符插入和完整连通模方
│     │  ├─ small.py                小球完整基底的直接作用
│     │  ├─ observe.py              连通权重、态重叠与变换后的变分根
│     │  ├─ compare.py, independent.py 原始矩、量子数与变换谱核验
│     │  ├─ publish_response.py     所有响应及相邻尺寸斜率
│     │  ├─ replay_spectrum.py      由原始矩重建全部根与简并子空间
│     │  ├─ verify_release.py       独立复算发布表及核验全部来源
│     │  └─ test_replay.py, negative_check.py 人工矩阵与篡改测试
│     ├─ tower/                     追加物理诊断
│     │  ├─ plan.md                 点接触归一化、能量偶极和灵敏性
│     │  ├─ dipole.py               两套完整作用和已封存试探态
│     │  └─ publish_tower.py        不作拟合的相邻尺寸比较
│     ├─ build_probes.py            独立构建两次并固定两个 C++ 库
│     ├─ residual/                  标量与真空的完整能量残差
│     │  ├─ scalar_norm.cpp         两组轨道分量、完整左插入
│     │  └─ explicit_k.py           小尺寸有理数显式复核
│     ├─ scales/                    两种能量单位的独立完整残差
│     │  ├─ scale_norm.cpp          J、T 分量与迹重建
│     │  └─ scale_worker.py         流式收缩及显式中性基底检查
│     └─ study/                     原四组证据汇编与可携复算
│        ├─ publish.py              汇总表、图、独立发行包和原始证据
│        ├─ readback.py             只用标准库核验归档并从根重算
│        ├─ verify_release.py       独立核验摘要、量纲、表格和图点
│        ├─ complete.py             汇合原有两个发行包与原始对照
│        ├─ cartan.py               简并电流权重的额外复查
│        ├─ final.py, cap_chart.py  全部有限球定标与截断灵敏性比较
│        └─ verify_final.py         核对原始数据、汇总表及全部绘图点
└─ scratch/                         不纳入 Git 的实验归档
   ├─ so3_ritz_v1/                  两列基线与原始矩
   ├─ so3_deep/                     发布包、分批封存件和主表
   ├─ so3_control/                  独立小尺寸作业及核查表
   ├─ so3_filtered/                 单独的对称性稳定化检验
   ├─ so3_capped/                   2.1.0 源码包与受限试探空间实测
   ├─ so3_response/                 额外算符插入和已核验的矩阵证据
   ├─ so3_extension/                N = 8 的独立完整中性基底对照
   ├─ so3_tower/                    能量偶极与连通局域跃迁诊断
   ├─ so3_residual/                 标量的完整能量残差原始矩阵
   └─ so3_scales/                   J、T 的完整能量残差原始矩阵
~~~

2.0.0 发行包有 29 个成员，包括说明、SHA256SUMS 和两套数值模块。上树中的 control、作业、发行测试、显式中性基底和原始档案均不参与命令行求根。测试目录名以 synthetic 开头的图和表一律为非物理的人造数据。

## 盲态核验

所有操作遵守工作树规则（原路径 `../../AGENTS.md`）。不要直接翻阅 scratch、汇总表、已有物理日志或含历史结果的文档。首次接手先屏蔽历史蒙卡，已暴露的人不得参与后续受影响的选择和计算。以下是已完成作业的离线执行证据检查，只输出状态，不揭示物理量。

~~~powershell
python -I -B experiments/so3_deep/proof.py offline bs_check4
python -I -B experiments/so3_deep/proof.py offline bm_check1
python -I -B experiments/so3_deep/proof.py offline bl_check1
~~~

离线检查要求当前工作树与冻结源码及本地密文档案一致。live 还重新绑定远端同一封存目录的回执和数学核对摘要。没有密钥的独立审查员可以复核归档成员、源码和摘要链，不能据此声称自己复算了解密内容。受控导出需先具备全部批次的通过记录。每个实验标识只用一次。历史失败保留，不能删除失败行、覆盖结果或择优重跑。

- 主机别名为 ResearchCluster。主作业目录为 /nfs/work/researcher/dqcp_so3_deep_v2_20261214.L50z5h7x，独立对照目录为 /nfs/work/researcher/dqcp_so3_small_control_20261214.7JjGDNLC。
- 已有第一轮 bs3 的求解输出已封存。29653 为核对作业的浮点相消失败。bs4 保留全部原求解和对照，核对程序使用精确度量。详见[失败审查](../../../../24-mc-development/so3-ritz/experiments/so3_deep/failures/bs_check3_review.md)、字节复核（原路径 `proofs/repeat.json`）和[批准记录](../../../../24-mc-development/so3-ritz/experiments/so3_deep/reviews/bs_check4.md)。
- 指纹和同账户加密有助于防止误用和追踪版本，不能抵御有权改写全部存档和 Git 历史的攻击者。可复核性以保留当前工作树、作业回执、归档与受控密钥为条件。

## 2.0.0 主计算和实测代价

| 尺寸 | 独立任务 | 数值核验 | 盲态技术审查 |
|---|---|---|---|
| 2 至 5 | 29673 至 29677 | 29679 | [小尺寸](../../../../24-mc-development/so3-ritz/experiments/so3_deep/reviews/bs_check4.md) |
| 6 至 8 | 29712 至 29716 | 29730 | [中尺寸](../../../../24-mc-development/so3-ritz/experiments/so3_deep/reviews/bm_check1.md) |
| 9 至 12 | 29763 至 29773 | 29794 | [大尺寸](../../../../24-mc-development/so3-ritz/experiments/so3_deep/reviews/bl_check1.md) |

N = 12 的主矩阵作业 29769 单线程，调度时长 66 秒，CPU 时间约 65.1 秒，进程峰值常驻内存约 813 MiB。改变迹求和方式的 29773 单线程，调度时长 65 秒，进程峰值常驻内存约 813 MiB。独立的 J、T 复算 29767 另需约 86.9 秒 CPU 时间。以上是各单独任务的实测，未计排队、打包、其他尺寸、交叉审查及参考态成本。资源摘要（原路径 `proofs/bl_check1.json`）与作业记录（原路径 `records/bl1.json`）提供原始时长与索引。

物理审查（原路径 `reviews/physics.md`）区分了试探空间最低激发、本征态和共形初级算符。在改进真空上不能直接省略能量密度中的密度通道。四个旧对照求解已保留，原核验 29792 主动取消，[原因和保留证据](../../../../24-mc-development/so3-ritz/experiments/so3_deep/control/failures/cs_check6_review.md)均已存档。校正版分别核查完整能量、配对、密度四极矩。主求解器中初始填满壳层的等式不受此修正影响。


## 小系统和全空间检验

固定 N 下子空间本征方程的误差不能衡量空间外的能量分散。追加的[标量检验](residual/plan.md)和[J、T 检验](scales/plan.md)独立算出移位哈密顿量的完整作用，直接核验完整残差平方。它们与 2.0.0 的主求解器分离，辅助 C++ 实现仅用于指定验证范围。封存后的每批先作独立矩阵核验，再对照已经封存的 2.0.0 原始根及系数，最终用另一套收缩次序复算。辅助验证器没有修改主估计。大尺寸两套轨道分量的求和共享作用核，额外显式四阶矩核验仅到标量 N = 6、定标通道 N = 7。

- [原始控制汇总](../../../../24-mc-development/so3-ritz/experiments/so3_deep/control/control1.json)覆盖 N = 3 至 7，Trial 由解析种子开始，Reference 独立对角化，比较端还用另一随机起点核对谱重数。所有原始标记都保留。同一深度的空间相符、最深时的有限系统低态达标、共形初级态的识别是三项不同的检查。
- 小尺寸三组分别为 [cs9](../../../../24-mc-development/so3-ritz/experiments/so3_deep/control/reviews/cs_check9.md)、[cm1](../../../../24-mc-development/so3-ritz/experiments/so3_deep/control/reviews/cm_check1.md)、[cl1](../../../../24-mc-development/so3-ritz/experiments/so3_deep/control/reviews/cl_check1.md)。原始有序能级的覆盖由 [check_order.py](control/check_order.py) 补充复核。独立[汇总校验](../../../../24-mc-development/so3-ritz/experiments/so3_deep/control/reviews/verified-control1.md)另检验 50 个深度、20 个同深度根比较和六张数据表。
- [追加对照](filtered/plan.md)等到主组和上述确定性结果发布后才提出。其目的在每一步清除有限精度造成的非目标量子数分量。原有深度、初始种子、取根、验收门槛和未通过行保持原样。该对照使用完整中性基底，不具有主算法的多项式成本保证。合成格点和人工联合量子数测试仅检查投影程序。
- rs2 的两个流式计算作业 29904 和 29905 因节点上缺少编译器而失败。已完整保留这批尝试（原路径 `residual/failures/rs2.json`）及[独立核查](../../../../24-mc-development/so3-ritz/experiments/so3_deep/residual/failures/rs2_review.md)。29903 的有效计算随后以新编号 29936 重跑，字节摘要相同。新库分别在两个空目录编译，逐字节核对，固定输入和映像（原路径 `native1.json`）。29931 在计算节点只作装载与无效尺寸检查（原路径 `abi1.json`）。
- 主目录下的 residual.SZOn8KVo、scales.AvaWc55L、filtered.wchVOUxy 分别存放三个附加检验。原始数据只在受控发布后可读。非本次结果以及历史蒙卡继续隔离。

## 发行物和复查入口

早期两个独立程序分别用于固定深度和小体系收敛性检查。二者的数值输入均只有尺寸，物理参数和选态规则已经固定。没有附带目标能量、预存模型波函数或旧蒙卡数据。简短复算用法见[主命令行](../../so3_deep/README.md)和[小体系试探端](../../../../24-mc-development/so3-ritz/experiments/so3_deep/filtered/TRIAL.md)。第二个入口要求解压完整的发行包，每个通道的观测深度逐一检查，用于补充复算，不授予低态通过标记。

- 主汇总回执（原路径 `study/study1.json`）对应的归档含主程序、主计算（原路径 `block1.json`）、[小体系原组](../../../../24-mc-development/so3-ritz/experiments/so3_deep/control/control1.json)、标量宽度（原路径 `residual/residual1.json`）及标尺宽度（原路径 `scales/scales1.json`）的计算与核验摘要。独立核验结果见 [study1](../../../../24-mc-development/so3-ritz/experiments/so3_deep/study/reviews/verified-study1.md)。[复查脚本](study/readback.py)只用标准库。
- 1.0.1 发行回执（原路径 `filtered/release3.json`）含源码摘要、命令行异常处理及人工缺行测试。[初版与当前版核验](../../../../24-mc-development/so3-ritz/experiments/so3_deep/filtered/reviews/clipre.md)记录数学实现的一致性。作业 30070（原路径 `filtered/portable1.json`） 和 30137（原路径 `filtered/portable3.json`） 在两个独立的空目录运行。30115 在求解写完后因隔离解释器缺少系统加密库而失败，原输出保留在私有目录。失败调查（原路径 `filtered/portable2_failed.json`）与[修正预审](../../../../24-mc-development/so3-ritz/experiments/so3_deep/filtered/reviews/portable2_failed.md)记录了影响范围与重放条件。每个作业请求一个任务、每任务一个 CPU。在开启双硬件线程的节点上调度器可能按两个逻辑 CPU 计费。
- [偶极检验方案](tower/plan.md)只读取追加对照中的解析试探态和其能级。两套实现直接计算完整能量偶极作用、对易子残差及调谐算符的真空到 S 跃迁。独立参考谱只在汇总解释时影响低态有效性，受保护维数只用于定标。工作目录在主目录下的 dipole.Z7w1ZOnI。


## 2.1.0 的范围与复查

原始 2.0.0 和部分独立对照读出后才提出此项改进。对 S、T，只在生成极点方向时保留至多四次味翻转，对 J 保留至多三次。三个通道的投影、求能量和残差计算都不裁掉完整哈密顿量外层作用。相对真空能量、两种标度维数、受保护态的能量单位比和带符号的能量方差分别保存。主行取首套求和的第八层，相对度量阈值为 10⁻⁸。所有原定深度和阈值都保留，未从物理结果挑选根或拟合维数。

- 当前受限空间的集群根目录为 `/nfs/work/researcher/dqcp_so3_deep_v2_20261214.L50z5h7x/capped.YN9dvKdu`。在空目录中以同一份源码独立编译两次，计算节点先验证动态库哈希并密封载入。可查 ABI 记录（原路径 `capped/reviews/abi.json`）、[独立装载审查](../../../../24-mc-development/so3-ritz/experiments/so3_deep/capped/reviews/abi.md)、[数值审查与修正](../../../../24-mc-development/so3-ritz/experiments/so3_deep/capped/reviews/replay.md)和[首次启动前的快照审查](../../../../24-mc-development/so3-ritz/experiments/so3_deep/capped/reviews/pc1_pre.md)。最初一次编译失败的证据见 native1（原路径 `capped/failures/native1.json`）。
- 额外显式小球的根目录为 `/nfs/work/researcher/dqcp_so3_deep_v2_20261214.L50z5h7x/extension.3jCyMJTj`。其中的试探作业和对角化作业分开封存，读表前的同深度、低态及权重判定见[预先固定的设计](extension/plan.md)。此项核验按完整多体基底求解，成本与受限空间不同。
- 该版本不含蒙卡抽样。残差、双定标的分歧、同一截断加深与不同截断的差别反映不同误差来源。较小的残差不能单独确定态的次序。在有限球上得到的比值也不能直接给出无限体积共形场论的标度维数。

## S 与调谐算符的独立检验

[补充方案](response/plan.md)在打开 2.1.0 的物理结果之前确定。它与 2.1.0 共用解析试探列。独立测量作业不接收任何能量或矩阵数据。对每个 N 先计算 V = −∂H/∂g，再走密度作用的另一条路线，用两者重建同一个接触插入。比较端只在测量封存后取得已签核的 2.1.0 试探矩阵。按 N 从小到大整批核对，原始连续两次作用保留全部中间态。N ≤ 6 另用完整中性基底核验。

- [物理审查](../../../../24-mc-development/so3-ritz/experiments/so3_deep/response/reviews/physics.md)解释连通权重和局域点值的含义。微观调谐算符可以耦合到同一量子数的多个态，故列出跃迁幅度、完整连通权重、相邻尺寸的有效斜率及其归一化依赖。相邻尺寸斜率与两个能隙定标分开。
- [变换后的变分问题](response/observe.py)只用原始的零、一、二次矩，检验有限试探空间的影响。每个绝对能量根的变化有方向约束，两能隙比值没有。保留原主行与所有诊断标记。
- 集群根目录为 `/nfs/work/researcher/dqcp_so3_deep_v2_20261214.L50z5h7x/response.4vdreLBD`，核对脚本与结果归档单独存放，均不参与独立源码包的命令行求解。

## 2.1.0 实际作业

下面列出核心数值任务。运行时限、分配的内存和单个进程的实际用量是不同的量。作业申请一个任务及一个 CPU，数值库也只用一个线程。另有密文归档、节点复核和发行测试作业，没有计入表中。

| N | 主计算 | 独立复核 | 补充接触测量 | 复核 |
|---|---|---|---|---|
| 3、4 | 30284–30286（原路径 `capped/records/pc1.json`） | 30289（原路径 `capped/proofs/pc_check1.json`） | 30421–30423（原路径 `response/records/vc2.json`） | 30427（原路径 `response/proofs/vc_check2.json`） |
| 5、6 | 30314–30316（原路径 `capped/records/pd1.json`） | 30329（原路径 `capped/proofs/pd_check1.json`） | 30453–30455（原路径 `response/records/vd1.json`） | 30460（原路径 `response/proofs/vd_check1.json`） |
| 7、8 | 30355、30356（原路径 `capped/records/pe1.json`） | 30365（原路径 `capped/proofs/pe_check1.json`） | 30474、30475（原路径 `response/records/ve1.json`） | 30484（原路径 `response/proofs/ve_check1.json`） |
| 9 至 12 | 30400–30407（原路径 `capped/records/pf1.json`） | 30494（原路径 `capped/proofs/pf_check1.json`） | 30527–30532（原路径 `response/records/vf1.json`） | 30570（原路径 `response/proofs/vf_check1.json`） |

N = 12 的四个主计算作业均在 xeon8474c-512-0 上运行。下表使用调度器时长、程序计入的用户和系统 CPU 秒及进程峰值常驻内存。N = 12 的 J 和 T 由每套方法的同一进程顺序求解。这里不包含排队时间。

| 作业 | 求和 | 扇区 | 时长 | CPU 秒 | 峰值 GiB |
|---|---|---|---|---:|---:|
| 30402 | 首套 | S | 16 分 01 秒 | 956.5 | 2.572 |
| 30401 | 首套 | J、T | 14 分 28 秒 | 863.7 | 2.177 |
| 30406 | 替代 | S | 30 分 50 秒 | 1842.3 | 3.353 |
| 30405 | 替代 | J、T | 17 分 59 秒 | 1073.7 | 2.630 |

- [首次补充预审](../../../../24-mc-development/so3-ritz/experiments/so3_deep/response/reviews/vc1_pre.md)发现仅对比低能根，已停止在输入冻结阶段，没有提交。修正后从 [vc2](../../../../24-mc-development/so3-ritz/experiments/so3_deep/response/reviews/vc2_pre.md) 开始核对每个保留根，主计算不受此修正影响。
- [第一次读出审查](../../../../24-mc-development/so3-ritz/experiments/so3_deep/response/reviews/export_pre.md)后加入离线的完整谱和简并簇重建。[审查一](../../../../24-mc-development/so3-ritz/experiments/so3_deep/response/reviews/vd_check1.md)和[审查二](../../../../24-mc-development/so3-ritz/experiments/so3_deep/response/reviews/synthetic.md)分别指出归档核验清单缺少设计文档，已要求同时验证其内容和来源。[人工检验记录](../../../../24-mc-development/so3-ritz/experiments/so3_deep/response/reviews/negative.md)给出额外构造的独立矩阵和篡改测试。人工算例与实测来源完全分开。
- 受限试探路线的显式逐项对照截至 N = 6。更大尺寸中，两个极点实现仍共享若干核函数。另一套 N ≤ 8 的完整基底检验比较有限尺寸低能量与试探截断效应，不能证明 N = 12 已经收敛。

## 可复查的主归档

- 从 capped1 回执（原路径 `capped/capped1.json`）核对本机 `scratch/so3_capped/capped1/Capped-results.zip`，再查看[独立发布复核](../../../../24-mc-development/so3-ritz/experiments/so3_deep/capped/reviews/verified-capped1.md)。其中两套求和、三个阈值及八个深度合计 480 行，原始矩、系数、非单调及舍入标记一并保留。启用的辅助显式完整基底只用于计算端交叉验证。
- [独立命令行复查](../../../../24-mc-development/so3-ritz/experiments/so3_deep/capped/reviews/secondary.md)把 N = 3、4、5 的空目录版本与主作业逐字节对照，还对两个归档从矩阵重算。N = 12 的两套接触测量作业为 30528 和 30531。执行时间分别是 13 分 31 秒与 2 分 53 秒，在不同型号计算节点上运行，不能直接当作算法加速比。
- [相邻层检查](capped/retention/plan.md)在原始结果发布后提出。它在已封存的矩阵和系数上核对度量筛选与试探方向损失，不更改主行。此目录与调度器、补充测量、参考谱和所有历史结果都不会进入独立 2.1.0 发行包。
- 补充值归档为 `scratch/so3_response/response1/Response-results.zip`。接触归档摘要（原路径 `response/response1.json`）和[独立重建](../../../../24-mc-development/so3-ritz/experiments/so3_deep/response/reviews/verified-response1.md)覆盖 480 行算符测量、432 行相邻尺寸比较和 1,440 个保留子空间的完整变分谱。两条路线都没有使用历史蒙卡输入。
- 相邻深度的原始回执（原路径 `capped/retention/retention1.json`）记录单核作业 30578。[独立复查](../../../../24-mc-development/so3-ritz/experiments/so3_deep/capped/retention/review.md)用第二套实现从原始矩重建 1,680 行。技术审查对当时未直接读取的 CSV 有明确保留意见，导出阶段继续将文件摘要与回执绑定。此项包括缺失和标记项。原表位于 `scratch/so3_capped/retention1/depth.csv`。
- [发布前的技术审查](../../../../24-mc-development/so3-ritz/experiments/so3_deep/study/reviews/final_pre.md)独立检查各个归档的来源、列和计算规则。另有[物理解读审查](../../../../24-mc-development/so3-ritz/experiments/so3_deep/study/physics-interpretation.md)，其中**含已披露的确定性数值，禁止作为任何新试验的输入**。该意见只涉及当时已验证的受限试探、接触测量和 N ≤ 7 的显式试探。
