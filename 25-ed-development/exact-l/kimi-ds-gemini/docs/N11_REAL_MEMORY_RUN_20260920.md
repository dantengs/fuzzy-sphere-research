# N=11 中性谱内存测算

## 用户授权与目标

用户明确要求先优化再提交一个 N=11 测算任务，独占一台 epyc9755 节点、256 个物理核心、全部可分配内存。优先产出谱，OPE 随后完善。允许本任务所需源码部署和一次集群计算；不重启 N8 作业、不干扰其它运行任务。

本次具体计算：N=11，L=0，q1=q2=0，最低 12 态（边界简并簇保留完整），不加离散特征投影。theta=-0.8904 仅沿用既有固定参数测算，不宣称是 N11 临界点。采用已接入的 KrylovKit，保存本征向量用于后续 OPE。

## 本轮范围

- 保留现有实数 H/迭代向量路线，不把整个本征态矩阵无条件转成复数。
- 后处理按完整能量简并簇进行；完整 Casimir 复数作用仍检查虚部，不能用丢弃虚部的实数接口自证正确。
- 减少全量 V/HV/C2V 的同时常驻副本；工作区按需创建和释放。
- 独立控制 Krylov blocksize/maxspace，不重写本征求解器。
- 仅一个 Slurm 作业；开头运行小型针对性正确性测试，通过后直接执行 N11。
- 内存从 Slurm 日志/运行中 step 的 sstat 读取；历史 accounting 不可用时明确说明，禁止捏造完整峰值或省内存比例。

## 实施位置与状态

新部署候选：`X:/research/fuzzy sphere计算优化/review/n11_real_memory_20260920/source`。

当前正在整合，尚未提交。作业号、节点、测试结果与测量值将在取得真实证据后补记。

## 独立维数计数（提交前）
按四味占据数 n1=n3=a、n2=n4=11-a，分别卷积每味角动量分布，再计算 d(L=0)=dim(M=0)-dim(M=1)，得到 17,137,224。该值待生产基底构建时核对。单个Float64向量0.1276823GiB，128个16.34333GiB；14态三套ComplexF64矩阵10.72531GiB。这里只是数组字节数，不是实测RSS或总峰值。
资源只读快照：example-node-384-2空闲，256物理核/512逻辑CPU，Slurm RealMemory=376000MB。-0/-1已有保护任务，不使用。

## 代码已冻结，准备提交
source含KrylovKit 0.10.4及相对路径vendor；不加载未构建PRIMME。入口按能量整簇处理，实数Ritz向量与小型复数旋转分开保存，完整复数H/C2残差保留。C2工作区逐generator正反一对复用；complex H复用两个real工作向量。maxspace=128、blocksize=16、max_states=64。专用wrapper在同一job内先2线程运行3个定向测试，再256线程执行N11。请求normal 48h、exclusive、mem=0、node-2。主控本地Python10项测试通过，计划确认仅1任务。尚未获得远端数值测试结果或jobID。

## 已提交：2616
remote runroot=/nfs/work/researcher/fuzzy_sphere_cpu_refactor_20260914/runs/n11-real-memory-20260920。唯一job2616已RUNNING于example-node-384-2。Slurm Exclusive=NODE, CPUs/Task=256, NumCPUs=512, AllocTRES cpu=512 mem=376000M，48h。512为独占节点逻辑CPU分配，Julia正式计算256线程。现阶段preflight运行，KrylovKit9项通过；尚不能宣称N11谱或内存结果。日志campaign/scheduler/L00-2616.out及.err。

## Preflight通过与实数适用范围更正
2616同作业内小测通过：KrylovKit9、complexH5、CFT fixture20。日志N11_PREFLIGHT_PASSED、phase=n11_spectrum threads=256；N11正式进程启动，尚无完成谱或峰值。用户强调并非所有扇区能用实数方案：本次证据和配置仅限q00 L0，不推广其他扇区；是否可实数由所选基底/算符/投影决定，不由中性标签单独保证。C2与旋转保留Complex，完整残差不丢虚部。

## 最新实时进度（作业elapsed 17:13）
主控重新读取日志：N11 build_sector_done dim=17137224，831.967368秒；hamiltonian_done 3.010109秒；已进入solve_start nev14（最低12态加守卫）。sstat正式step2616.1 MaxRSS=80642040K，约76.906GiB；AveRSS=80235064K；AveCPU=2-08:30:31。这是运行中采样峰值而非最终峰值，没有OOM/错误日志。正式results目录campaign/tasks/L00/results，非campaign/results/L00。旧agent随后送达的2分钟构建中快照已过时，以本次17分钟读取为准。
