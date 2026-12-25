# N8 DQCP 管理中枢恢复记录

## 范围与授权

接续任务 `historical-run`、`historical-run` 与恢复方案第11节。用户要求多个 gpt-5.6-luna / max 子智能体推进，由主控独立核查物理正确性。沿用测试均在 cluster-example、提交前审阅实际脚本、保护2469及所在节点、完整N8通过后才能推进N10的约束。

## 本轮已核实

- 分支基准 HEAD：`286e2ac906b51473782d7495175ee61068c9872f`，大量未提交改动保留；HEAD不能代表完整工作树。
- 本地 `git diff --check` 无空白错误（有Git换行提醒）。没有本地运行Julia数值测试。
- 普通沙盒SSH不能访问用户配置；使用已授权的提升权限SSH后连接正常，无需修改SSH配置。
- 实时队列：2469 `SimBootJob` 正在 `example-node-384-0` 运行，其余10节点空闲；未干预既有作业。
- 候选A已在修改L²模块前单独复制，源文件158个。后续工作树改动不会混入A。
- 远端唯一部署：`/nfs/work/researcher/fuzzy_sphere_cpu_refactor_20260914/deployments/n8-gemini-gpt-20260920-central-a`。
- 源清单 SHA256：`a3a4b6a2446eab418f37fa29b4b1e1ffc4a2f8e8225d157b01597252a32848a5`。
- 上传压缩包 SHA256：`5ac77e8b244b6f1767bf286bd2414c1ce3957ca7668f997f131bb8f237406207`。
- 远端逐文件清单、上传包哈希、五份shell脚本语法、只读与身份检查通过；r14未修改。

## 当前运行

code gate 作业 **2576** 已提交，初始查询为 PENDING，8物理核/16GiB/4小时，排除 `example-node-384-0`。主执行者在提交前阅读了实际脚本，核查独立stage、三套测试、退出码传播与身份记录。尚未有通过结果。

输出根：`/nfs/work/researcher/fuzzy_sphere_cpu_refactor_20260914/runs/n8-central-a`。

只有真实code gate通过，才提交对应候选的raw240、Atlas、q11谱对比。该候选明确报告L²原始基底action未测；窄谱通过不等于完整N8通过，不放行N10。

## 子智能体工作分配

| 子智能体 | 模型/强度 | 边界 | 当前验收状态 |
|---|---|---|---|
| l2_implementation | gpt-5.6-luna / max | 仅L² witness与对应测试；先估算复杂度，再考虑原始action或经审计交织映射 | 进行中，未接受结论 |
| acceptance_audit | gpt-5.6-luna / max | 独立只读检查阈值、匹配、窗口、实际入口及旧基线 | 进行中，未接受结论 |
| cluster_readiness | gpt-5.6-luna / max | 集群只读状态、实际脚本及输入路径复核 | 进行中，提交由主控承担 |

禁止子智能体继续分派、擅自提交/取消或用静态测试数量替代物理计算。新发现错误先定位首个失败条件，允许一次有证据的定向修复，反复无效时由主控接手。

## 候选A失败与B修复

2576最终退出1：main失败，robust与Python退出0。main中最大匹配真实runner测试53/53通过，L²小体系测试127通过、1失败，失败断言为raw字典的所有mask必须存在于oracle返回的稀疏支撑。oracle代码使用 `abs(coef)>1e-14` 截断，witness仅排除精确零。生产求解器与witness均未修改。

最小修复将双方扩展到完整物理占据基底比较（缺项补零），检查双方支撑均属于物理基底，并对oracle支撑外的分量范数保持2e-10门限；每case记录外部范数和计数，等待集群实测确认。另补两个真实action验收反例：C²完整残差约1e-6必须representation失败；Gram缺陷约1.5e-8必须numerical失败。

候选B从A复制，仅两份测试文件不同，逐文件清单已确认无生产源码差异。

- 部署：`/nfs/work/researcher/fuzzy_sphere_cpu_refactor_20260914/deployments/n8-gemini-gpt-20260920-central-b`
- 源清单SHA256：`7af3d81dfa2be76f0cb0e61fe9d804674b31b1fb9fc04149f35f5d780f42bf6b`
- 压缩包SHA256：`994a979c345618d561ed936334e9cd4b13bf3256c827c15a3604d7bc5d55eddd`
- 远端上传/源文件哈希、五脚本语法、只读和身份核验均通过。
- 完整代码门作业 **2577** 已提交（8物理核/16GiB/4h、同一排除节点），初始PENDING；尚未通过。
- 输出根：`/nfs/work/researcher/fuzzy_sphere_cpu_refactor_20260914/runs/n8-central-b`。

A不放行物理作业，待B完整代码门真实通过。L²分层交织映射检验继续独立开发，不混入B，不改变完整N8阻断状态。

## B代码门通过、物理计算启动

2577 于 2026-09-20 07:18:15 UTC 完成，main、robust、Python与job均exit_zero。deploy/stage源哈希逐项cmp一致。新增action拒绝测试6/6，matcher53/53，小体系raw L²测试144/144。唯一非空的oracle外支撑是N4、two_L=6的16个mask，总范数2.41701238956784e-16，证实A失败来自稀疏支撑截断口径，而非测得的物理偏离。其余7个case支撑外范数0。

在B全门通过后提交（初次查询均PENDING）：

| 作业 | 范围 | 请求资源 | 输出子目录 |
|---|---|---|---|
| 2578 | q00 raw240，20×12行 | 8物理核、64GiB、12h | `runs/n8-central-b/raw240` |
| 2579 | q00 Atlas，20×72态 | 8物理核、128GiB、24h | `runs/n8-central-b/atlas` |
| 2580 | q11旧源导出+新Exact-L，8扇区 | 8物理核、128GiB、48h | `runs/n8-central-b/q11` |

三个提交命令均显式 `--exclude=example-node-384-0`。实际物理脚本在冻结前已审查，并在冻结B副本上通过bash语法检查。上述是提交状态，不是谱/物理通过；完整L²、基底子空间、OPE/KK等门仍须逐项补齐，N10没有提交。

## 物理入口实际运行后发现的问题

- 2578 raw240：已进入N8、L0的真实context构建，维数26452，内存准入admitted；截至本节追加时仍在运行，无完整branch谱证据。
- 2579 Atlas：65秒后退出1，在参考表读取阶段报 `Atlas tuple mismatch for physical_key=nm8_physical_0003`，没有进入求解器。旧Atlas生成器按物理多重态聚类，以首成员作为normalized代表元，但保留每个零权重成员的独立tuple；当前reader错误要求每个成员tuple等于代表元tuple。正在按旧表生成规范修复，不能通过放宽数值阈值解决。
- 2580 q11：实际完成第一个40态旧源求解，H相对残差1.220e-10，但全态Gram最大绝对缺陷0.0065845318750887595，远超1e-8；exporter正确拒绝，未导出有效参考结果。
- 2581 q11定向诊断：仅在冻结B的拒绝前插入诊断输出，不改变源文件/态/阈值；重算后按原门失败退出。所有超过1e-8的overlap仅位于同E、ell、C2组：(7,8)为ell0/C2=14，(20,21,22)及(30,31)为ell2/C2=10；能量差6e-14到1.8e-13。Gram本征值范围约[0.9968208,1.0041381]，本次未见秩亏。这支持进一步测试簇内正交化与Ritz再验，不代表修复已经通过。

2581诊断脚本保存在工作区 `review/n8_central_20260920/q11_gram_diagnostic.jl` 与对应sbatch，远端 `/nfs/work/researcher/fuzzy_sphere_cpu_refactor_20260914/runs/q11-gram-diagnostic-20260920`。诊断脚本SHA256分别为 `eadbaf55b1f3083b8a390cf65d766de2e174dfe2744ec9c5f23a6c5300ca8371`、`197a866d7b0560f89d03fa279d00eeab9f1d4b571edac58a14501e7c4e29303f`。

后续由acceptance_audit负责Atlas参考表语义修复与真实输入测试，cluster_readiness负责q11受限joint-degenerate refinement及独立完整action重测，l2_implementation负责分层L²映射检验。主控逐项复核；当前没有任何完整N8门通过。

## 用户明确采用计算与优化并行

用户在询问是否引入新数学方案后，进一步明确：已确认路线应立即用于真实计算，同时做数学物理及计算技巧优化；仅当优化即将完成时才优先等优化。

主控判断：当前 L² 因子化草稿仍缺独立基底覆盖、多重度和费米符号证明/测试，尚未运行验证，不属于即将可交付。故继续冻结 B 的 raw240 计算，并独立补齐优化证据。最新实时查询 job2578 RUNNING、运行15分钟，L0完成10个branch，开始L1；这不是完整N8通过。Atlas最小表语义修复从B复制为C候选，单独完整代码门后再提交计算；不混入L²草稿。q11仍因旧源Gram失败而阻断，诊断不是修复通过。

子任务恢复：l2_implementation补上述有界缺口；cluster_readiness独立审计与设计最小集群验证；acceptance_audit准备仅Atlas三文件变化的候选C。子任务继续使用 gpt-5.6-luna / max。主控负责冻结、测试、提交和判定，不更换2578的运行代码，不提交N10。

### 候选C送检

C 从 B 独立复制，父控逐文件哈希确认仅三项源码变化：Atlas reader、新真实输入测试、runtests include。测试放入独立模块；L²草稿未纳入，q11源码未变。

- 源清单 SHA256：4e8b6df6c808de0437ec1eba402bd46ea38c3e84bc155e45f5bc1729b740f4bc
- 压缩包 SHA256：3e96ca628f331d3b6225bcd99ab41b06d7fc089e27ac19a816f52e1b61924879
- 部署：/nfs/work/researcher/fuzzy_sphere_cpu_refactor_20260914/deployments/n8-gemini-gpt-20260920-central-c
- 作业2582：完整代码门，8物理核、16GiB、4h，提交排除example-node-384-0。包哈希、逐文件哈希、五脚本语法、只读身份检查通过；代码门尚未有完成结果。
- 输出：/nfs/work/researcher/fuzzy_sphere_cpu_refactor_20260914/runs/n8-central-c

等2582所有测试真实通过后，才提交C的Atlas计算。B raw2578继续运行，不重复提交、不更换其代码。

## 07:49 UTC阶段更新：C通过，Atlas恢复，L²小体系实测

C代码门2582于07:48:24UTC结束：main、robust、Python与job全exit_zero；deploy/stage哈希cmp一致。随后使用已审查的冻结C Atlas脚本提交2584（8物理核、128GiB、24小时、排除保护节点），07:49UTC查询RUNNING；输出 runs/n8-central-c/atlas/n8_q00_atlas_2584。B raw2578同次查询仍RUNNING，已运行约30分钟，不重复提交。

L²实验L2a从B复制，仅witness和对应测试两文件变化，未接runner。部署 /nfs/work/researcher/fuzzy_sphere_cpu_refactor_20260914/deployments/n8-gemini-gpt-20260920-central-l2a；源清单8db13ccd34415f2ab51dbaef8fde2d6e47abe63680c976581e3bb1fe6e8a4ae1，压缩包340a0e8c20158c762c1f23ae484c2604b74f16236a9a40dce3be8fb9e9916c72。

定向测试2583 COMPLETED、ExitCode0:0，248/248通过：8个N≤4 raw交叉算符case及因子化估计、N2:4共69888个全占据mask/最多820224个bilinear候选动作的符号回归、缺失/重复mask、多重度、损坏leaf和预算拒绝。测量进程退出0，wall37.794100s，采样峰值RSS760147968B。仅小体系证据，无N8因子化结果、无生产runner集成。证据已下载到工作区review/n8_central_20260920/evidence_l2a。

下一项已派原L2实现子智能体：轻量Tower+four_channels入口，避免为了检验先构造H/transition tables；共享既有公式，保持sector入口兼容，小N一致性对照；禁止改求解器/runner或部署。新编辑与冻结L2a区分。

本对话压缩后首先读取 docs/N8_CENTRAL_CONTEXT_CHECKPOINT_20260920.md，再刷新Slurm与日志；不能把文档历史RUNNING当实时。

## 2026-09-20 08:09 UTC：优先完成q11与L²（用户新指令）

用户明确优先q11修复和L²检验，要求有益并行即并行。当前三条并行：acceptance_audit负责q11 exporter/helper/tests；cluster_readiness独立审计q11；l2_implementation负责L²正式共同入口绑定。主控负责consumer v5和guard负例、集群测试与裁定。子模型仍gpt-5.6-luna/max，不继续其他优化；raw2578/Atlas2584保持运行。

L2b冻结（源清单cb4c591a8a06afa6a9d755253778ca0851304def03b8efe0fa1a8fa1ecbdfc19，tar eb5b78f7a2cf0decc25c945c7d022447d087d15624b031d2b4ee42ceebc2fd57）新增轻量入口。2585 completed/exit0，小体系306/306通过，六个N8空间pilot均阈值内。

2586 completed/exit0：对q00 L=0:32及q11 L=0:32全部66空间检查。65个非空（q00 33/q11 32）L²浮点算子误差估计阈值内，q11 L32为空；用独立单味占据权重卷积所得 d(L)=weight(2L)-weight(2L+2)逐空间核对dimension全部一致（raw M0计数2594212/2080544）。最大L²估计1.6934162357619537e-8，最大Gram估计5.758245704047527e-12；wall84.276474秒，采样峰值RSS1194070016B。输出runs/n8-central-l2b/test_2586；仍为全坐标空间数值估计，生产实际state/lift绑定正在实现，不能标完整N8通过。

q11设计v5：内部求48、发布40主态和8guard，受限同(E,L²,C²)簇polar+Ritz，完整旧算符重测48态、Gram Frobenius与max、40→41 gap>1e-8。跨40简并拒绝，不要求边界簇大小为1。主控已写consumer v5与guard/跨界反例，但未测试；exporter正在实现。独立source来源与postprocessing来源分开，阈值不变。主控已指出worker helper初稿的链式聚簇及Ritz前后能量漂移未约束，要求按anchor直径和1e-8逐谱匹配修复，尚未验证。

重要：工作树当前q11 consumer已期待v5，helper/exporter仍在编辑，不能直接拿整个工作树部署。q11候选应从冻结C只复制q11限定文件；生产L²候选另立，避免混入未测试变更。
