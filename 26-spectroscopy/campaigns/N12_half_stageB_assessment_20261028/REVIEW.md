# N11/N12 半整数 StageB 方案独立审核

日期：2026-10-28。结论：**当前方案不具备直接提交条件**。本审核仅阅读本地计划、下载的原脚本和 v050 分析代码；未提交作业，未修改生产或冻结脚本。

## 证据范围

- 计划：`E:/CodeXFiles/fuzzy sphere计算优化/analysis/half_stageB_N11_N12_plan_20261028.md`。
- 下载脚本：`inputs/xy_half_extend.jl`，SHA256：`53d551e21b158eca553340f548e74619d0a5ad207c52100fa4b260b621904800`。
- v050：`E:/CodeXFiles/fuzzy sphere计算优化/analysis/blind_pd_pipeline_v0.5.0-dev_descspan_20261025/blindpd/`。
- 本报告不把该 L5 原脚本认定为 N11 正式 KK3 变体。N11 真正运行版本、launcher 和节点资源尚由主线核验。
- krylovdim 已直接核对 `inputs/runner_v027.jl:97`；该文件由主线从 `refs/tags/Tcc_v0.2.7:Tcc_v0.0.1/src/runner.jl` 只读导出。以下计算采用这一实现。

## 1. 内存估计必须重算

原脚本第 95–99 行实际检查：

`8*D*(min(D,krylovdim(k))+4*k+prior_count+12)+2*resident_bytes(lib)`。

这里 k 是**本轮总目标态数**，不是新增态数。k≤90 时 krylovdim=min(max(2k,k+10),100)，k>90 时 krylovdim=k+max(30,k÷2)。按计划近似维数，仅向量预算如下；TB=10^12 bytes，TiB=2^40 bytes，尚未计入 2resident_bytes(lib)。L4 维数本身是外推值。

| L | 总 k | prior | krylovdim(k) | 向量预算 TB | 向量预算 TiB |
|---|---:|---:|---:|---:|---:|
| 0 | 54 | 36 | 100 | 0.083283 | 0.075746 |
| 1 | 122 | 81 | 183 | 0.521354 | 0.474168 |
| 2 | 183 | 122 | 274 | 1.276800 | 1.161243 |
| 3 | 122 | 81 | 183 | 1.179616 | 1.072855 |
| 3 | 183 | 122 | 274 | 1.760160 | 1.600856 |
| 4 | 122 | 81 | 183 | 1.472992 | 1.339678 |
| 4 | 183 | 122 | 274 | 2.197920 | 1.998997 |
| 3 | 275 | 183 | 412 | 2.635608 | 2.397072 |

L3 的 122→183 一级仅向量项已达 1.76016 TB（1.60086 TiB），因此不可能符合“0.8 TB”这一脚本预算，也不能通过 1.5 TB 或 1536 GiB 节点上限的 85% 门槛。L4 的 81→122 向量项也已有 1.472992 TB，尚未加算符预算。不能把历史 24 态 RSS 和一个“新增向量”估计代替这条实际执行的 guard。

**这证明的是保守内存门槛不通过，不是已实测峰值 RSS，也不是断言必然 OOM。** 若要修改预算模型，必须另立版本并以相应高 L/high-k 实测、分配生命周期及安全余量支持，不能简单把限制提高到节点可用内存之上。

脚本第 51 行默认是 280e9 bytes，绝无自动读取节点内存并取 85% 的逻辑；必须检查 launcher 是否显式设置 XY_MEMORY_LIMIT_BYTES，及 Slurm 实际分配。第 165–168 行还表明 H/C 构造和 prior_window 验证先于 memory_guard，保护范围不能描述为覆盖所有分配。原增长公式第 200 行会把 183 扩到 275，而非计划中的 274。

## 2. 6.4 不是当前脚本的可选配置

第 48 行硬性要求 raw_dmax≥6.6。第 312 行仍要求 projected targets 到 Δ=6.6。设置 6.4 会立即报错，不能与“只改 L 上限”同时成立。若需降低覆盖，需单独定义和审核新契约，包括 KK 源范围、target frontier、OPE 目标范围、导出元数据和验收条件；不能沿用已覆盖 Δ=6.6 的声明。

## 3. 只删除 L5 不能生成完整结果

- 第 88、154 行：comp space 和 window 都为 0:5。
- 第 244–249 行：KK 源为 0:4，L4 会请求 L5 target。
- 第 301、311–312 行：projected OPE 为 0:4，r4 需要 kk/L4.ckpt。
- 第 333–334 行：manifest 仍声称 spin_max=4、KK_target_spin_max=5。
- 当前 SHA 没有读取 XY_MAX_KK_L，环境变量本身不会改变任何循环。

应以核验过的 N11 KK3 变体为基线，把“窗口≤4、KK 源≤3、可分类/投影 OPE target≤3、raw L4 target 独立导出”统一定义并验证。若要求 L4 primary OPE，则需要 L4 的分类与身份依据；在现有 KK 路径下还需相应 L5 target 支撑，不能仅跳过缺失文件或为 raw L4 赋 primary 标签。

## 4. L0–L1 试跑与续跑需要预先设计

第 70–78 行 binding 冻结 script_sha、config_sha、source_tree_sha、calibration、normalization、basis、raw_dmax、max_nev、memory_limit 等，并进行整字典一致性比较。直接把循环改成 0:1 试跑，再改回 0:4，会改变脚本 SHA；改 cap、memory_limit 或配置也会拒绝原目录。当前原脚本没有完成 L1 后正常结束的控制参数。

第 187–192 行只在整个 L 的 frontier、补空间检查、PH 和 window gates 通过后保存；36/54/81/122 等中间级不保存。已合格的完整 L 可在相同绑定下复用，中断中的 L 可能需要重新求解。

建议在首次运行前完成一个不可变候选版本，允许在完整 L 后正常停止。试跑和正式续跑保持相同科学输入、SHA 和绑定；执行停止点另行记录，且试跑不可标记为完整 StageB。若必须更改科学契约，则采用新目录与显式、审核过的导入证据，不能绕过 SHA 检查。

## 5. N11 任务 A 的产物与科学声明要拆清

v050 的 `stageb.py:40–55` 按 KK **源**建立分类块；只有 raw L4 window 不会建立 L4 KK 源块。其 `ope_exact.py:191–209` 从已有 production ope_edges 获取边，并读取对应 rank 的 production KK target modes。

`recontract_stageb` 第 280–287 行遍历这些已有边，第 323–332 行只遍历传入的 blind primary modes；rawtarget 只是将既有目标向量的矩阵元收缩改为完整 raw-window 收缩。调用方 `run.py:251–269` 又要求 blind modes 已匹配 phys_id。

因此，在 KK 源只有 L0–L3 的前提下，补 gamma2/singlet/tensorG 的 rawtarget r4 **不会自动产生 L4 primary、production r4 遍历项或可发表的 spin4 blind OPE**。任务 A 可以作为原始矩阵元补齐，但不能说它单独完成了自旋 4 primary OPE。需要先明确目标身份认证方式和消费者接口，并保持 source/target SHA、列顺序、能量、回投影等校验。

## 6. 合理的下一步

1. 核对 N11 真正已跑通的 KK3 脚本、launcher、绑定和输出覆盖，纠正计划引用。
2. 以原 guard、确切 D 和实测 resident_bytes 重算各级预算，确认实际分配后决定是否存在可执行的 N12 路线。
3. 冻结一致的 L/Δ/OPE 覆盖契约及完整 L 检查点策略，先做静态/小规模验证，再准备有明确停止点的试跑。
4. 将“2–3 周”“任务 A <100 GB、1–2 小时”保留为未验证估计；L0–L1 只能初步校准速度，不能单独证明 L3/L4 高 k 的内存可行性。

P/D、“exact”等表述应限定为既定有限窗口、coverage gates 和分类阈值下的结论，不扩张为连续理论中的绝对身份判定。本审核不依赖实时队列状态或未读取的历史运行日志。

主线后续提供的 baseline 核验结果（此处保留为协作证据）：N11 实际已跑通的是 `xy_half_resume.jl`，SHA 前缀 `3729d7`；manifest 明写 `projected_L4_status=not_computed_user_excluded_required_L5`、`spin_max=3`、`KK_target_spin_max=4`。4887 wrapper 的 85% 来自 `XY_MEMORY_LIMIT_BYTES=SLURM_MEM*.85`，并设置 `XY_MAX_KK_L=3`。这与上述代码审核结论一致；仍应在总评中引用保存后的完整原件和完整 SHA。

