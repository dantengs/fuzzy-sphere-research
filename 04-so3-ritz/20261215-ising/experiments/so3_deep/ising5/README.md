# 模糊球 Ising 5

盲法入口从仓库 AGENTS.md（原路径 `../../../AGENTS.md`） 开始。只读[预注册方案](plan.md)与白名单源码，禁止把旧数值、已揭盲结论、档案或日志带到新实验。这里的用户问题是全角动量通道的特殊共形投影能否区分应力张量和 ε 的二级张量后裔，以及有界复用能否降低局部哈密顿量递归成本。

- [local.cpp](local.cpp) 和 [sample.py](sample.py) 负责两种磁量子数的局部抽样、同精度内核配对比较、广义本征问题与组块统计。[moments.py](moments.py) 处理一阶矩改进、约化跃迁、全通道投影、主空间再对角化与家族权重。
- [reference.py](reference.py) 和 [reference_check.py](reference_check.py) 独立构造精确对角化与确定性试探空间求和。两份参考文件与 MC 不共享输入目录。
- [check.py](check.py)、[audit_stats.py](audit_stats.py) 在双边锁定后重建算符、所有抽签和矩阵、精确谱与投影统计。[score.py](score.py) 只在同一个封存审计任务内比较，记录精度、物理门槛与未满足项。
- [campaign.py](campaign.py) 和 [runner.py](runner.py) 是独立集群目录的冻结、分发和封存入口。任何试跑需另设标识，重用相同设计和随机流只算重放。禁止在交互式终端直接执行求解、参考或审计脚本。不要把密钥或原始解封产物放入 Git。

预注册后，在指定工作树根目录运行以下入口。请保留每步给出的摘要。审计前必须收齐并锁定求解和参考回执，缺失、中断、审计错误或意外暴露均按仓库规则隔离。最后一行仅在所需审查完成且进入获准揭盲阶段后执行。

~~~powershell
$p='experiments/so3_deep/ising5/campaign.py'
python -I -B $p freeze <新运行标识>
python -I -B $p pair <新运行标识> <冻结摘要>
python -I -B $p collect <新运行标识> <冻结摘要> pair
python -I -B $p audit <新运行标识> <冻结摘要> <双方锁摘要>
python -I -B $p collect <新运行标识> <冻结摘要> audit
python -I -B $p release <新运行标识> <冻结摘要> <双方锁摘要> <审计锁摘要> --decisions-locked
~~~

运行档案存在本工作树 scratch/ising5 及集群相应独立目录下。单个账户对密钥有访问权，隔离用于防止误读。**盲态勿打开** RESULTS.md、TABLES.md、release_manifest.json、任何解封文件和运行目录。packet.py 仅供本次正式揭盲之后汇集收据与调度证据。
