# v0.4.1：代码复查缺陷修复（2026-10-25）

基于 v0.4.0 分支（manifest 已核对，0 处不一致），修复 `BLIND_PD_CODE_REVIEW_20261025_CODEX.md` 中的 R1–R6。R6 按用户决定采用完整 assignment 语义。判据参数、κ 阈值、分类规则和 harden_v1 的规则都没有改。冻结的代码、配置和结果（gate090、v0.4.0 run4）都没有动。

同一天另行冻结了后裔空间修订规则 `config/descendant_span_v1.json`（sha 见 `FROZEN_RULES.sha256`）。它**不在** v0.4.1 中实现，留给 v0.5.0-dev。

## 1. 改动

| 复查编号 | 文件 | 改动 |
|---|---|---|
| R1 | `harden.py`：`shrunk_sector_states`、`t3_mode_check` | T3 中，"扇区是否存活"改为看缩窗后的 KK 块：同一 (C2, X, P) 扇区里还有 guarded 源就算存活，而不再看有没有被选中的 primary。扇区存活却没有选中模式时，重叠记 0，判为失败。只剩非 guarded 源的情形另记为 `sources_unguarded`，属于覆盖损失，不计失败。新增列 `sector_state`、`n_selected_variant` |
| R2 | `harden.py` T5、`worst_window_status` | 轨迹的诊断状态改为按 phys_id 取所有副本中最差的（mode_status 用已有的 `phys_status`，window_status 取最差值）。K2 和 κ 取 `primaries_per_N.csv` 指定的代表副本 (N, pid)，不再取首副本 |
| R3 | `ope_exact.py` `recontract_stageb` | 残差改为直接计算 ‖z − T Tᵀz‖²，不再用 1 − ‖Tᵀz‖²，避免相减抵消。没有 rawtarget 的行一律保留严格界 √resid·‖(1−P_T)Ox‖，即使 resid ≤ span_tol 也不再清零。`exact_in_saved_span` 只用于严格界恰好为 0 的行；其余行按相对界 ≤ 1% 判为 certified，否则判为 uncertified |
| R4 | 同上 | 误差界缺失或为 NaN 时，相对界记为 NaN，状态记为 `truncated_uncertified`，不能再通过认证 |
| R5 | `harden.py` `primary_regression_ok` | 先比较 pid 集合：两边都不能有重复、集合必须相等，然后才对齐比较 Δ。这样重算时漏掉或多出的模式都会让门槛失败 |
| R6 | `tracking.py` `assignment_ambiguous` | 判断歧义时，用"避开所选边、只用 ≤ max_jump 的边、匹配数不少于原方案"的最小代价完整匹配作为备选方案，其总代价与原方案之差 < ambiguity_margin 才算 ambiguous。原来只比较同一行或同一列中的另一个元素 |

新增测试 `tests/test_fixes_v041.py`，覆盖 R1–R6 的失败路径，全部使用合成数据。

## 2. 验证（冻结环境 Python 3.10.12 / numpy 2.2.6 / pandas 2.3.3，均加 `-X utf8 -B`）
- `test_units.py`、`test_harden.py`、`test_fixes_v041.py`：全部通过。
- `test_regression_kk.py`（gate090 config）：通过，guarded id 不一致数为 0，N12 最大相对 K² 差为 5.3e-15。
- `run.py` 在 gate090 config 上的运行（`results/run_v041_on_gate090cfg`）：
  - 所有门槛通过；
  - OPE 回归 18497/18497，最大相对差 2.8e-11；
  - κ_thr = 0.042169650342858224；
  - 162 条轨迹。

## 3. 与旧结果的差异（逐项归因）

### 3.1 `run.py`：v0.4.1 对 gate090（同机同环境）
对比结果在 `results/compare_run_v041_vs_gate090.json`。20 个输出中 15 个逐字节相同，包括全部分类、原始能级、primary 模式、敏感性扫描和 stageB primary。其余差异如下：

| 文件 | 差异 | 原因 |
|---|---|---|
| `primary_tracks.csv` | 只有 `any_ambiguous` 变化：T0056、T0057、T0104、T0138 由 True 变为 False。Δ、拟合和命名逐项相同 | R6，与复查预测一致 |
| `tracking_sensitivity.csv` | 9 行的 ambiguous 计数变化 | R6 |
| `ope_rows_stageB_exact.csv`、`ope_rows_integer_exact.csv`（后者也包含 stageB 行） | 344 个原 `exact_in_saved_span` 行（全部是 11ext s1_s1）：306 行变为 certified，38 行变为 uncertified；另有 93 行严格界为 0，仍是 exact。可发布行由 266 变为 265，**唯一失去发布资格的是 N7 gamma2 r2 `11_KK_C2_5_P1_m2` → `N7:C6:L2:P-1:3.533989`，严格相对界 1.2963%**。me 和 λ 的数值完全不变（最大差 0）。残差列的差值 ≤ 1.5e-13，来自残差改为直接计算 | R3/R4 |
| `ope_curves.csv` | 只有 1 条曲线的 `cross_sector_abs_spread` 变了 1.3e-6，因为上面那一行不再参与跨扇区比较。各 N 的 λ、拟合和 physical_status 都不变 | R3 |
| `MANIFEST.json` | 代码 sha、时间 | — |

复查中"11 条 publishable 行的非零误差界被清零"这一条，现在的结果是：其中 10 条在给出严格界之后仍满足 ≤1%，保持可发布；1 条超过 1%，被撤下。306 行中的其余部分残差只在数值精度量级，现在都带有非零的微小严格界，所以标为 certified，不再标为 exact。

### 3.2 `harden.py`：v0.4.1 代码对 v0.4.0 run4（同一 gate090 基线）
对比结果在 `results/compare_harden_v041code_vs_v040run4.json` 和 `attribution_harden_R1_R2.json`。T1、T2、T4、T6 以及 T3 的原始能级表都逐字节相同。

- **R1**：
  - Δ≤6.25、缩窗后仍有 guarded 扇区却没有选中模式的情形，共 42 个事件、32 个模式（与复查一致）；
  - mode_status 变化的模式：Δ≤6.25 有 27 个（19 个 no_flag → uncertain_window，涉及 18 个 phys_id，与复查一致；8 个 kappa_sensitive → uncertain_window），Δ>6.25 有 157 个（在分析窗口之外，复查没有计入）；
  - 13 条原本 publishable 且身份为 ok 的 OPE 行变为 caution（与复查一致）；
  - 原始能级只有 1 个变化：primary_kappa_sensitive → primary_uncertain_window。其余受影响模式所对应的能级，原本就是 mixed（14 个）或已经判为 primary_uncertain_window（8 个）。
- **R1 + R2 对轨迹**：共 10 条变化。
  - 只由 R2 引起的 7 条（与复查一致）：T0093、T0095、T0098 由 window_sensitive 变为 conflict；T0102、T0105、T0146 由 kappa_sensitive 变为 window_sensitive；T0153 由 no_flag 变为 window_sensitive。
  - 由 R1 新增的 3 条：T0082、T0084 由 kappa_sensitive 变为 window_sensitive；T0149 由 no_flag 变为 window_sensitive。
  - T5 汇总：no_flag 47→45，window_sensitive 29→33，conflict 26→29，kappa_sensitive 13→8。

### 3.3 `harden.py`：基线换成 v0.4.1 run 后的增量（R6 和 R3 经由基线传入）
对比结果在 `results/compare_harden_v041run_vs_gate090.json`：
- T0056 由 identity_ambiguous 变为 kappa_sensitive；T0057、T0138 由 identity_ambiguous 变为 window_sensitive。T0104 只有 2 个点，状态仍是 insufficient_points。
- OPE：失去发布资格的就是那 1 行；身份状态没有其他变化。
- 其余输出全部逐字节相同。

## 4. 结果目录
| 目录 | 内容 |
|---|---|
| `results/run_v041_on_gate090cfg/` | v0.4.1 的 `run.py`，gate090 config（开发回归，不替代 gate090 正式基线） |
| `results/harden_v1_on_gate090_v041code/` | v0.4.1 的 `harden.py`，基线为 gate090，用来单独看 R1/R2/R5 的效果 |
| `results/harden_v1_on_v041run/` | v0.4.1 的 `harden.py`，基线为 v0.4.1 run，即完整的 v0.4.1 结果；config 为 `config/harden_v1_on_v041run.json`，与 harden_v1 相比只改了基线路径 |
| `results/compare_*.json`、`attribution_harden_R1_R2.json` | 差异与归因 |

## 5. 未做 / 限制
- 复查报告第四节列出的其他风险没有处理：`L_max` 和 `null_singular_value` 没有接入 config，`bin_width_log10` 没有传入；harden 没有比较基线 config 的 sha 与 MANIFEST，也没有在运行结束时复核输入。
- stageB 的强化、扩窗、分量级代数检验都还没做，与 v0.4.0 时相同。
- v0.4.1 是开发分支。是否把它作为新的正式基线，以及正式运行由哪个会话负责，由用户决定。
