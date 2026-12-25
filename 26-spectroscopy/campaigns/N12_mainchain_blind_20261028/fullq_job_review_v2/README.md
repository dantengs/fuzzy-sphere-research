# N12 fullQ 修订审阅版（未上传、未提交）

本目录只供审阅。用户要求先看 sbatch 与计算脚本，看过后再授权提交；当前没有提交授权。

## 当前谱分析的时间线

- 2026-10-25 的 `N12_blind_dual_gate_20261025/runs/gate090`、`gate085` 使用 shadow，属于初步版。
- 2026-10-28 的 `N12_mainchain_blind_20261028/runs/gate090`、`gate085` 已从3889新主链导出12个block、30条边，复用3675宇称并重新计算。窗内264态均有守护；0.90为P55/D160，0.85为P59/D167。这里已经完成“谱也换新KK输入”这一步。
- 只有新主链的盲OPE重收缩仍待fullQ；旧5537不能当作新fullQ。

## 审阅配置

| 项目 | 设置 |
|---|---|
| 输入run | `results/supp_v0116_20261012/N12/coverage_run.toml`，明确拒绝shadow |
| 宇称 | 复用3675：`results/parity_20261013/N12/parity_kk.csv`；不重算 |
| 覆盖检查 | 阈值0.25下，(0,0)/(0,1)/(0,2) × L0–3必须恰好12/12组 |
| 输出 | `results/fullQ_mainchain_20261028/N12`，拒绝已存在目录 |
| 代码 | 冻结Tcc0.2.7，COMMIT及完整src树SHA均检查 |
| 资源 | 64物理核，Slurm `--mem=350G`，预计约1–2小时；wall上限12小时，不含排队 |
| 节点 | 授权提交前实时查询，动态`--exclude`保护SO5G44/SimBootJob占用节点；作业启动时再检查 |
| 范围 | 三个整数pair，rank0–3；无新本征求解、无新parity、无half KK |

411是宇称KK表所有阈值的总行数；本脚本使用的0.25子集为109行，覆盖12/12组。12/12检查是输入KK/宇称分组覆盖，不要求每组都必有满足源能窗与选择条件的fullQ边。

## 文件

- `fullq_mainchain.sbatch`：资源与执行配置；调用输入、节点和源码树检查。
- `xy_full_sources_sectors.jl`：实际计算脚本，与已验收旧fullQ脚本逐字节相同，SHA为`e561eb36763e758e34430b412f8ef267154ad05e429ce45197a2d0bde2d44fba`。
- `check_inputs.py`：核对3889输入、3675宇称SHA和12/12覆盖。
- `check_source_tree.jl`：核对冻结Tcc源码树。
- `list_blocked_nodes.sh`、`check_node_is_clear.sh`：查询受保护项目的已分配节点，并在作业启动时阻止冲突。
- `submit_fullq.sh`：默认`plan`，不创建输出目录、不调用sbatch。**明确授权后通过该包装脚本提交，不能直接绕过它sbatch**，因为动态节点排除在这里设置。

授权后的入口是 `bash submit_fullq.sh submit`；本次未执行该入口，也未上传这些文件。

## 已完成的审阅检查

- 直接用本地保存的3675文件执行输入预检：12/12、411总行、109个0.25模式，SHA全部符合。
- 四个Shell文件通过集群原生`bash -n`，脚本仅经stdin送入解析器，没有执行其内容、没有上传或写集群。
- 实时队列与节点清单留到明确授权后的提交前检查；未声称今天的节点清单可在未来持续有效。

所有检查和修改只影响本地审阅目录；已冻结的谱结果没有改变。
