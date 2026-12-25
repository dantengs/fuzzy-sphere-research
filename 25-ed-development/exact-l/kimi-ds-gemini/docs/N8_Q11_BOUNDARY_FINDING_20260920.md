# N=8 q11：40/41 边界簇失败记录

**时间：** 2026-09-20 08:53:59 UTC  
**范围：** 记录 cluster-example 作业 2592 的新 q11 参考导出失败及最小科学修正要求。此处只读复核，没有改 exporter、consumer、阈值或固定状态数契约，也没有本机运行 Julia。

## 观测与判定

作业 2592 在第 7 个全局扇区 `q11_P-_X-_Ry+` 求得 48 个态后，`LegacyQ11JointRefinement._window_evidence` 拒绝参考窗：

```text
gap(E[40], E[41]) = 1.3500311979441904e-13
energy_cluster_tol = 1e-8
```

依现行容差，态 40 与 41 属于同一个未闭合的边界能量簇。此次失败是**目标窗截断了简并簇**，不是此前讨论的旧 Gram 缺陷；拒绝符合当前 fail-closed 规则。该差值证明了当前聚类判据下的边界未闭合，不单独证明代数上的精确简并，也不确定这个簇的最终大小或其 `(ell,C2)` 组成。此记录只说明第 7 扇区出现该阻断，不推断其余扇区通过。

固定发布前 40 态同时又声称 40 态窗完整，在这个观测下不能兼得。态 41 不是有效的窗外 guard，而是按既定 `1e-8` 判据属于态 40 的簇。把它只作为 guard 保存、仍只发布前 40 态，会漏掉目标簇成员；放宽能量容差也会改变物理判据。因此若“恰好 40 态/扇区”是不可变目标，q11 门必须继续 blocked。若目标允许完整覆盖“至少 40 态”，就必须显式扩展该扇区的发布窗到边界簇末端。

## 最小科学修正

保留 `energy_cluster_tol=1e-8`、H/L²/C² 残差、向量范数、数值秩和完整 Gram 阈值。把 40 改为每扇区的**最低目标数**：先找到含第 40 态的能量簇末端 `k`，发布 `1:k`；只在存在 `E[k+1]-E[k] > 1e-8` 且至少有两条经完整动作和 Gram 复核的后续 guard 时，才认定参考窗闭合。若簇延伸到当前 48 态尾部，或簇后不足两条 guard，则继续增加旧源求解态数，直到闭合且 guard 足够；若不能做到，就 fail closed。不得静默截簇或报告固定 40 态 PASS。

例如，**只有在新数据证实**簇恰在态 41 结束、且 42 与 43 等至少两条 guard 有效时，第 7 扇区才可发布 41 态；此时总参考行数至少为 321。当前日志没有给出 `E[41]-E[42]`，所以不能断言 41 是簇末端。其余扇区仍可各发布 40 态。

## 需同步调整的契约与验证

- **Exporter/schema：** v5 固定 `target_states=40`、求解 48、发布 40 的接口不足以表达此结果。新契约应将 40 标成 `minimum_states_per_sector`，记录每扇区实际 `published_states`、实际 `solver_requested_states`、簇起止/大小、闭合 gap、guard 数与诊断；总发布行数取各扇区实际数之和。若目标数语义改变，应升 schema（例如 v6），让旧 v5 consumer 明确拒绝。求解请求需可扩展，以便簇或 guard 延伸到 48 后继续取态。
- **CSV/payload/manifest reader：** 当前 consumer 把 `N8_Q11_REQUIRED_ROWS=320`、每扇区 `spec.target=40`、连续索引 `1:40`、`requested-spec.target` 个 guard 和 `request.total_state_count=320` 写成硬契约。应从 manifest 与实际 CSV/payload 逐扇区核对可变计数；guard 必须从该扇区完整簇末端之后连续编号，且至少两条。CSV 总行数、payload state 数、manifest 各 sector 计数和总数必须互相吻合。
- **谱比较与流水线记录：** `q11_compare_global_sector` 的旧态匹配窗和 computed cutoff 目前源自固定 `spec.target=40`。两侧都应比较到同一完整簇末端，并分别证明参考窗与计算窗闭合、保留所需 guard。`n8_legacy_regression.jl`、`n8_pipeline.jl` 中的 `q11_global_reference_state_count_required=320` / `0/320` 记录，以及 `docs/n8-q11-cluster-example-submit.md` 的 320 行说明，也须改成实际总数或“最低 320”语义；不能继续把 320 作为唯一有效行数。
- **必须保留的负例与新增正例：** helper/consumer 测试继续断言“只发布 40、但 40/41 间隔不超过 `1e-8`”必须拒绝；新增正例显式把目标扩到完整边界簇末端（例如 41，仅当 41/42 gap 已闭合且至少有两条后续 guard），并通过真实 CSV、向量 payload、manifest 与谱匹配入口。另测簇触及 solver 当前末尾、guard 不足、漏掉跨界成员、各处计数不一致时均拒绝。更新 `test/test_legacy_q11_joint_refinement.jl`、`test/test_n8_acceptance_match.jl` 与 `test/test_n8_q11_eight_sector_contract.jl` 的固定 40/320 断言；保留其它确实仍是 40 态的扇区案例。

这些修改只扩展被边界简并实际要求的目标窗，不构成放宽阈值或重定义简并规则。L² 工作流按既定优先级继续；本记录没有派生新的部署或代码任务。
