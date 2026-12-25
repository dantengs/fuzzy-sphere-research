# Ising 4 隔离审计记录

本页只含本轮流程和冻结摘要，不含物理数值。包含结果的 RESULTS.md 和已导出目录不供后续盲测读取。

* 交接祖先 4bc62bd476，直接基线 6fc397c82d2c768f43e1a674b3e31ad63176810f，独立分支 codex/fuzzy-sphere-so3-mc。本轮冻结提交 987867944c6765fb0b55b0d77acbc8f718db47c5。
* 运行 i4_261215_kk01。实验目录在工作树 scratch/ising4/i4_261215_kk01 与 ResearchCluster 的 /scratch/researcher/i4_261215_kk01。保留两端密文及本地每项的封存密钥，均不进 Git。登录端只编译及调度，数值任务在 normal 节点单线程执行。
* 求解、参考、复核三方分别自查上下文后启动。参考作者交叉审核 MC、独立机审，机审作者复核求解、参考、冻结、打分和隔离。冻结前修正 ED 非正间距归为科学失败，增加父回执与实际密文状态比对。机审独立通过递降构造双体投影、交换轨道与角动量分解、白化和奇异值分解完成重算。
* MC 仅获 sample.py、local.cpp、local.so、moments.py；参考仅获 reference.py、reference_check.py。两者另有 runner.py 与 plan.md，均无数值输入。独立审计取得 check.py、score.py、moments.py 与锁定双亲密文。check.py 不导入求解和参考模块。score.py 对试探 QR 结果重新计算坐标并与独立审计比对。
* Slurm 31686–31695 按 N 从 4 到 8、每个 N 先 MC 后参考，31696–31700 为机审。sacct 未启用，使用 scontrol 核实所有作业终态 COMPLETED，退出码 0:0。调度记录仅保留作业号、状态、退出码、时间、节点和资源字段。未查询既有作业。提交参数 -n 1 -c 1，每项请求 1 CPU，数值库线程数固定为 1。15 个作业记录均为 NumCPUs=2，不能将申请值当作实配，也未推断具体调度原因。

|文件|SHA-256|
|---|---|
|freeze.json|1cc44395307b53c36ed1c3043048b4f66bda7faa768838a0f9509fb58b8de45e|
|pair.staged|3d63d403bcb3a1dbfa0d854e69cd3f914e2e080a7fd877c3b22952d40a9755fd|
|pair.lock|4fabca7b9a9fac81322559fa5b3d7b50e5277d9e696b1d79c58cbbf97990769e|
|audit.staged|7f5cd513f512e914a1b084ec6ae0f078b99f9a5ef6abccbf15a6cf8132bdb75c|
|audit.lock|ff18eef512a5c78d1c492ad02cd531844eff34a4581419771efc81b298b8ea5b|
|scheduler_31686.txt|7e40a8c620fd8a97728d6ec2e5ae112928fdee78c8a05343e1b8b5d901d823b3|
|scheduler_31696.txt|5ad1dd3e8582dbb8ed35d4b0d88d6e4bebf4f3b9f617a4017a06e1f57e788008|

## 复现入口

仅在独立工作树上使用冻结提交和事先确认可用的新运行标识。相同种子重跑只算重放。以下是入口顺序，非重新运行指令。输出摘要需独立保留。机器核对和静审通过后才进入 release，导出目录内含数值。

~~~text
python -I -B experiments/so3_deep/ising4/campaign.py freeze <run>
python -I -B experiments/so3_deep/ising4/campaign.py pair <run> <freeze>
python -I -B experiments/so3_deep/ising4/campaign.py collect <run> <freeze> pair
python -I -B experiments/so3_deep/ising4/campaign.py audit <run> <freeze> <pair_lock>
python -I -B experiments/so3_deep/ising4/campaign.py collect <run> <freeze> audit
python -I -B experiments/so3_deep/ising4/campaign.py release <run> <freeze> <pair_lock> <audit_lock> --decisions-locked
~~~

publish.py 仅用于本次独立锁定后的制表，校验三个锁定摘要和导出分数与密文一致性。它不参与采样、参考或验收，不覆盖已存在的 RESULTS.md。
