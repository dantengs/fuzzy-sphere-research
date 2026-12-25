# blind_pd_pipeline v0.3.2（2026-10-22）

本版处理外部审计 `code_physics_audit_20261022` 中与盲分析代码有关的各项。输入和配置（`config/blind_v3.json`）不变，只新增一个输入文件。结果在 `results/blind_v0.3.2_20261022`，独立复跑 `_repro` 的 20 个输出逐字节一致。

## 修复

### A1：Stage B 的截断收缩
- **新增输入** `inputs/stageB_imagenorm_20261022/imgnorm_v2.csv`。
  - 由集群脚本 `review/a1_bound_20261022/imgnorm_v2.jl` 生成（sha256 ed5ff948…），只读取原有边检查点，不做新计算。
  - 内容：每个源列的整个 Hilbert 空间像 Gram 矩阵 G = ⟨O_p x|O_q x⟩，以及限制在已保存目标模式上的 Gram 矩阵 C。
  - 运行时会用导出的 `.bin` 重新算出 C 并与文件比对，保证源列一一对应。
- **严格误差界**：|Δme| ≤ ‖(1−P_T)z‖·‖(1−P_T)O_c x‖，其中第二个因子等于 sqrt(cᵀ(G−C)c)，c 为插入算符的组合系数。换算到 λ 单位后得到 `truncation_bound_lambda`，相对界记为 `truncation_rel_bound`。
- **行状态与发布规则**：

  | 状态 | 条件 | 是否发布 |
  |---|---|---|
  | `exact_in_saved_span` | 截断残差 r² ≤ 1e-8 | 发布 |
  | `truncated_certified` | 相对界 ≤ 1%（`truncation_rel_bound_max`，默认 0.01） | 发布 |
  | `truncated_uncertified` | 其余 | 只作诊断，不发布 |

  v0.3.1 的规则是 r² ≤ 0.05 即可发布。
- 曲线新增列 `max_truncation_bound_lambda`。

### A5：输入可追溯
- 所有 KK、OPE、Stage B 的 `.bin` 在读取时都与导出器记录的 `bin_sha256` 比对（共 996 个）。
- MANIFEST 新增 `input_files_sha256`，覆盖实际读取的全部输入文件，共 1106 个：KK/OPE/Stage B 导出、physics 目录、生产行表、image norm。
- 运行开始和结束时各做一次全量哈希并比对。读取了输入根目录以外的二进制文件会报错退出。

### A6：跨副本汇总
`raw_levels_classified` 和 `primaries_per_N` 改为取一条完整的源行（`drop_duplicates`），不再用 `groupby.first()` 逐列拼接。

### 其他两项
- **能量匹配的歧义门控**（half_production 回退路径）：如果在容差内有两个不同的 phys_id 候选，标为 `ambiguous_energy_match`，不当作同一个态。同一物理态在不同扇区的副本共用一个 phys_id，不算歧义。
- **unblind**：`nonprimary_*` 类不再算作与论文 D 一致，单列为 `nonprimary_family_unresolved`。

## 与 v0.3.1 的差异
- **谱、分类、轨迹、敏感性、CG 表、归一化台账**：逐字节相同。
- **`raw_levels_classified`**：只有信息列变化，分类本身不变。
  - parent_phys_id 等 1 处：原来被别的副本串进来的 N5 35 L1 记录。
  - parent_pid 和 parent_level 各 11 处、block_index 3 处：现在都取自所选行本身。
- **Stage B 行**：

  | 扇区 | exact | 截断但已认证 | 截断未认证 |
  |---|---:|---:|---:|
  | half | 1634 | 153 | 731 |
  | 11ext | 437 | 53 | 235 |

  已发布的截断点相对界最大为 0.96%。
- **曲线**：697 条变为 696 条，丢掉 1 条：half T rank2 5→35|L2 b2。
  - 72 条 half 曲线的截距改变，中位数变化 0.009，最大 0.061。
  - 一部分曲线剩下的点数不足，无法外推。
  - 关键通道完全不变：φφT14、φφJ（10|L1 b1）、φφstress、SSS 等。
- **half_production**：发布集合不变。
