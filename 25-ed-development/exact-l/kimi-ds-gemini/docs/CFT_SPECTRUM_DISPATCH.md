# Exact-L CFT谱任务分配

配置示例见 `cluster/cft_spectra.example.json`（原路径 `../cluster/cft_spectra.example.json`）。工具使用Python 3.9及标准库；`plan`只生成计划，不调用Slurm。只有显式运行`submit`才会提交作业。

每个谱条目指定旋转自旋`L`、内部权重`(q1,q2)`、请求的低能态数`states`，以及可选的离散对称特征`characters`。省略`characters`表示计算该权重下完整的exact-L子空间。它不表示遍历全部SO(5)表示或全部CFT primary；`C2`也不能唯一标识所有表示。正确的群论分块本身不保证求解器收敛，仍需一次代表性已知谱对照及必要的H本征残差、C2检查。

同一`L`的条目合并为一个任务；相同`L,q1,q2,characters`的重复条目取最大的`states`。`characters`只接受`C`、`X1`、`X2`、`X`键，值为整数`-1`或`1`。`max_states`是最多求解态数，不是每项的目标态数。

示例固定`N=10, theta=-0.8904`，请求`L=0,1,2`的12、8、8个低能态。默认后端`block_ritz`在主仓库可用；只有部署中已接入并安装KrylovKit后才设置`backend`为`krylovkit`。不要把可配置值当作当前部署能力的证明。

Slurm默认值为`partition=normal`、8核、`64G`、`02:00:00`；`julia`必须是绝对路径，`depot`可选。可选`nodes`列表用于多机分配：工具按`L`排序后轮流分配到所列节点，因此示例的三个L任务分别分到三台节点。可按集群状态修改节点列表；省略`nodes`时由Slurm自行分配，不保证任务落在不同机器上。节点名由配置提供，不在程序中固定。省略`exclude`时默认排除保护节点`example-node-384-0`和`example-node-384-1`；`nodes`与`exclude`重叠会在计划阶段报错。示例省略`exclude`和`depot`，使用默认排除规则。

在集群登录节点运行，命令中的路径均加引号以支持含空格的仓库路径：

```sh
cd "/path/with spaces/to/kimi-ds-gemini"
python3 "cluster/submit_cft_spectra.py" plan "cluster/cft_spectra.example.json" --output-dir "runs/cft-n10"
```

计划会写入`runs/cft-n10/campaign.json`、`tasks/LNN/task.toml`、每个任务的输出目录及`jobs.json`，不会提交作业。先检查`campaign.json`和各`task.toml`，再显式提交：

```sh
python3 "cluster/submit_cft_spectra.py" submit --output-dir "runs/cft-n10"
```

所有任务结束后汇总已有结果CSV：

```sh
python3 "cluster/submit_cft_spectra.py" collect --output-dir "runs/cft-n10"
```

`plan`将项目绝对路径写入campaign；实际提交必须在集群登录节点重新规划，不能把Windows路径的计划直接带到集群。移动输出目录后也要重新运行`plan`。流程不自动重启N8，也不建立新监控；运行状态查看Slurm日志。
