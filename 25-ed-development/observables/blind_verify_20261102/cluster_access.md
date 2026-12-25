# 集群访问说明（交给 S6）

- 登录：`ssh <暂存账号或 researcher>@cluster-example`（由用户填写）。
- **暂存目录：** `/nfs/work/researcher/blindverify_staging/`（由用户创建）。部署代码、重算输出、解压数据都放在这里；除了 VERIFY_MANIFEST 列出的文件，不读其他目录。
- **Julia 环境：** `source /nfs/work/researcher/Tcc_v0.0.1_20261011/env.sh`。
- **可用节点：** `example-node-384-0`、`example-node-512-0`、`example-node-512-1`。
  - `example-node-512-0` 上的作业不能跨两颗 CPU：核数不超过单颗 CPU 的物理核数，并绑定到一个插槽（提交前用 `lscpu` 确认）。
  - 同一节点上多个作业的线程总数，不超过物理核数。
- **提交：** 每个作业先把 sbatch 和资源估算交给用户确认；提交后不要轮询，等用户通知。
- **删除：** 不删除任何文件。
- **多行脚本：** 用 base64 传到远端再执行（本地终端的管道可能带 BOM）。
