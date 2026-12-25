# harden.py 独立审查（2026-10-25）

审查对象：`analysis/blind_pd_pipeline_v0.4.0_hardening_20261025/blindpd/harden.py` 与 `config/harden_v1.json`。先读交接文档、分支 README 和强化任务清单；未读取解盲材料；未改冻结源码/配置/结果；未运行正式 pipeline。复现均使用冻结 Python `-X utf8 -B`，只读保存表或调用 SizeData/ShrunkSizeData/block_kk/primary_modes。

## 已确认的新问题

### H1 — P1：T3 把「没有选中的 primary」误当「扇区消失」，忽略真实窗口失败

- 位置：harden.py 323、329–337；结果向 mode_status/OPE 传播于 436–451、524–526。
- 冻结规则：harden_v1.json 的 T3.mode_stable 明确要求每个扇区仍存在的 variant 中，最佳向量重叠 >= gate 且能量漂移 <0.01。
- 代码用 `cand = mvv.get(...)` 查询**所选 primary 模式**，然后 `sector_present=bool(cand)`；零个所选模式不等于没有该量子数的源态。337 行只把 sector_present 为真时的失败计入 window_unstable，因此从非零 primary 秩降至零的最大子空间变化反而被忽略。
- 硬证据：N12 pid36，s0_s0，C2=14，L2，X=+1，P=+1，Delta=5.759973622843028。缩窗 dDelta=0.5 后，原量子数扇区仍有 1 个源态且该态仍受 guard 保护，但所选 primary 数为 0。保存的 T3 将 sector_present 写 False，最终模式仍是 window_stable/no_flag。
- 范围：只计 Delta<=6.25 且缩窗后仍有 guarded 同量子数源的情形，42 个 variant 事件对应 32 个模式；其中 19 个模式（18 个 phys_id）最终仍 no_flag，13 条 publishable OPE 行因而仍为 ok。另有 2 个无 guarded 源的事件没有计入这组硬证据。
- 复现：`scan_shrink_absent.py` -> `surviving_sectors_no_primary.csv`；`impact_shrink.py` -> `ope_ok_missed_window_failure.csv`。未重跑 analyse_size/main。
- 误报排除：已专门检查 N5 pid239、N6 pid92，缩窗确实删除其整个量子数扇区，这两例不作为 bug 证据。上述 42 例都保留至少 1 个 guarded 源。
- 建议：sector_present 从缩窗的量子数源域/EX 或 block_kk 扇区确定；域仍在而候选为空时将 overlap=0、stable=False。源扇区和 guard 丧失另列 coverage/absent 状态，不能与选中秩为零混为一谈。

### H2 — P2：T5 丢弃跨副本状态，轨迹取第一个副本

- 位置：harden.py 502–515；456 行已正确计算的 phys_status 没被使用。
- `modes.drop_duplicates('phys_id')` 取的是枚举顺序第一副本，不是 rep0 指定的代表副本，也不是物理 ID 的保守合并状态。其他副本的 conflict/window/kappa 标记因此消失。
- 保存结果中 118 个 phys_id 的第一副本状态与已有 phys_status 不同。只重算汇总、沿用现有优先级，7 条轨迹改变：T0093/T0095/T0098 window_sensitive -> conflict；T0102/T0105/T0146 kappa_sensitive -> window_sensitive；T0153 no_flag -> window_sensitive。
- 具体证据：T0153 在 N6 的 s0_s2 pid155 为 window_stable/no_flag，但同 phys_id 的 s1_s1 pid244 为 window_unstable/uncertain_window；N11 同样有 s0_s2 pid205 no_flag、s1_s1 pid317 uncertain_window。原汇总只保留前者。
- 复现：`inspect_saved.py` -> `t5_lost_copy_flags.csv`、`t5_changed_tracks.csv`。
- 误报排除：没有修改分类/追踪规则；变化只由同一物理 ID 的现存模式状态传播产生。原始能级冲突在部分轨迹已间接捕获，但不能覆盖这些 7 条轨迹；包括一个原 no_flag 的轨迹。
- 建议：诊断按 phys_id 聚合所有副本；数值 K2/kappa 可按 rep0 的 (N,pid) 明确选择代表，避免把首副本数值冒充代表值。

### H3 — P2：primary 回归的行数检查恒真，缺失模式可通过

- 位置：harden.py 177–181。
- `bp=...reindex(pr.pid)` 先把基线裁成重算 pid 列表，因此后面的 `len(pr)==len(bp)` 必然相同，不能检测基线中存在但重算漏掉的模式。
- 精确执行生产 AST 的对齐和 ok 表达式：N12 基线 106 个模式，从重算 pr 删除最高能 pid82（Delta=8.031799894251549），raw 行/分类/权重保持不变，其余模式的 Delta 完全相同；对齐后 bp 105 行，回归返回 True。
- 复现：`regression_missing_mode.py` -> `regression_missing_mode.json`。这是门槛敏感性测试，不宣称当前保存运行已经丢模式。
- 建议：reindex 前验证基线和重算的 (N,pid) 集合、唯一性和行数一致，再逐 pid 比较数值。

## 规则覆盖和语义限制（与上述 bug 分开）

- T1：同副本双通过、跨副本分裂、stageB 冲突读取、子空间重叠诊断均实现；stageB 本身未强化已在配置/README 声明。
- T2：逐 raw 态标量收缩、coverage 和逐模式区间已实现，未作为分类否决，与配置的信息展示角色一致。模式上界使用 `(sqrt(Pwindow)+out_bound)^2`，比窗口内外正交关系允许的上界宽，但仍是保守界，不列为错误。
- T3：存在 H1。只缩窗未扩窗已声明；原任务要求的源/目标独立变窗、近简并子空间整体比较等不完整。
- T4：局部谱隙、直方图变体、向量对应、固定绝对阈值比较已实现。未测试高于 Delta_max+0.25 的模式，保存的 robust_vector_x3 为空不能泛称通过；当前没有发现其污染本审查范围内的发布结果。
- T5：存在 H2；实际输出仅 K2_by_N/mode_status_by_N/level_by_N，原任务要求的 kappa、代数残差、范数闭合、展宽、窗口裕量随 N 完整汇总未完成。
- T6：lambda 与特殊情况单元测试通过；候选仅基于量子数/能量/实测 K2 带，未完成原任务的 NULL_SV 与弱后裔矩阵元联合研究，不能将完成候选筛查等同完成全部物理认证。
- T7：父态状态未单列传播至父后裔关联。118 个现有 descendant 的父模式已有 flag，其中 33 个父模式冲突（26 个仍 revised descendant、7 个 descendant_uncertain_window）。这些不能直接证明子态不属于联合后裔空间，但其父家族身份缺独立 caution 字段。另 219 条 publishable 且 OPE identity ok 的行涉及 any_ambiguous 轨迹；配置只承诺有限 N 模式状态，因此此处作为有限 N 身份与跨 N 轨迹身份的语义限制，不单列必然 bug。
- 溯源限制：139–153 只核查基线 outputs 和已有 KK/physics 文件清单；没有把 bcfg SHA 与基线 MANIFEST.config_sha256 比较，hc.baseline.code_manifest 未消费，也没有运行结束时再次核查输入。565–568 写入当前哈希只能留下收据，不替代开始/结束一致性门槛。本次实际 baseline config SHA 正确，未发现污染。

## 验证

- `tests/test_harden.py`：HARDEN UNIT TESTS PASS；现有测试未覆盖上述三类路径。
- `verify_receipts.py`：当前 harden.py 与运行 MANIFEST code 哈希一致；harden_v1.json 哈希一致；本审查使用的 T3/T5/T7 保存 CSV 均与 MANIFEST 输出哈希一致；当前 gate090 config 与其 MANIFEST.config_sha256 一致。
- 所有可写内容限本审查目录，冻结代码、配置、运行结果未改。
