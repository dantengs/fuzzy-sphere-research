# blind_pd_pipeline v0.3.5（2026-10-25）

本版让流程能接入 N12 的 shadow run，并把代表副本的选取改为确定性的。新配置 `config/blind_v6.json`：整数扇区 N5–12，stageB half 仍为 N5–11，11ext 仍为 N5–7。**N12 是初步结果**：(0,0) L3 没有 KK 守护源（缺 L3→L4 边），3889 完成后要按正式数据重跑替换。

**本轮只有开发环境的运行**（本机 Python 3.14.6 / numpy 2.4.6 / pandas 3.1.0，不是冻结的 3.10.12 / 2.2.6 / 2.3.3），结果在 `results/dev_v0.3.5_20261025/`，不能当作正式结果。正式运行要在冻结环境里重做。

## 输入（N12）
- 导出脚本：集群 `/nfs/work/researcher/blind_pd_20261021/review_v035/export_n12.sh`（登录节点运行，生产目录只读），日志在同目录的 `export_n12.log`。
- `kk`：`cluster/export_kk.jl` v0.3.5 作用于 `results/N12_shadow_20261024`，得到 12 个扇区、29 条边、188 个投影通道。
- `ope`：`export_ope_edges.jl` 作用于 `results/fullQ_20261024/N12`（作业 5537，`JOB_ALL_PASS`，共 758 行、13 条边）。(0,1) 没有边，原因是 L0 中没有 Δ≤5 的标量 KK 源（N11 的已接受导出同样如此）；(0,0) 没有 r3 边，原因是 L3 没有 KK 候选。
- `physics`：parity 来自 `parity_20261024/N12`（作业 5441），ope3 来自 `ope3_20261012/N12`，run 文件来自 shadow run。
- 包 `export_N12_20261025.tgz`（sha256 efae744d…）解开后放在 `inputs/export_N12_20261025/`，63 个文件按 SHA256SUMS 校验。之后复制到：
  - `inputs/kk_export_20261021/export/N12`、`inputs/ope_export_20261021/export/N12`（与当初加入 N11 的做法相同；旧 config 只哈希它列出的 N，不受影响）；
  - `inputs/physics_Nle12_20261025/`（复制 N5–11，再加入 N12；`physics_Nle11_20261023` 不动）。

## 代码改动
- **`cluster/export_kk.jl`（v0.1.0 → v0.3.5）**
  - 某个 (pair, L) 如果没有 `blocks/<key>`，但它是边的源，就从该边的源窗口生成一个 block 条目：`source_window = "target"`，`x = null`，带逐列 sha 和 source_status。同一窗口的所有出边，其能量、C2 和列 sha 必须完全一致，否则报错。
  - 每条边加导出 `source_colsha`、`target_colsha`。
  - **回归**：在已接受的 N10 run 上重新导出，除新增字段以及 `eig_ckpt_sha` 外，meta 完全一致，78 个边二进制逐字节相同。`eig_ckpt_sha` 不同的原因是 N10 的 `eig.ckpt` 在 10-22 已被清理，现在为 null；这个字段只用于溯源，流程从不读取。
- **`io.SizeData`**
  - `source_window == "target"` 的条目，P 和 X 取自 parity.csv 中 `window == "target"` 的行，能量（≤1e-9）和 C2（≤1e-5）必须对上；缺这些行就报错。
  - 新增 gauge 门槛：凡是在源窗口 gauge 下读取 target 的边（`reused_run_window`、`block_top_frontier`，以及所有指入 target 源窗口的边），它的 `target_colsha` 必须与该窗口的源列 sha 完全相同。结果写入 `gates.window_gauge_check`。N12 检查了 27 条边，全部通过；旧导出没有列 sha，计数为 0。
- **`spectrum.Basis`**
  - `block_top_frontier`（N12 的 (0,0) L1→L0）按 block 窗口处理，与 `reused_run_window` 相同。v0.3.4 会把它当作扩展窗口，然后去找并不存在的 target parity 行而报错。
  - target 源窗口就是它自己的扩展窗口：同一次本征求解，符号恒为 +1，状态为 `same_eigensolve_gauge`，不做共轭定号。
- **`run.py:108`**：代表副本用 `sort_values("sigma_Delta", kind="stable")` 选取。`sigma_Delta` 打平时（大多为 0），保持 (N, C2, L, P, Delta) 的顺序，不再依赖 quicksort 的顺序。
- `gates` 新增 `window_gauge_check` 和 `target_source_windows` 两项。
- **判据没有任何改动**。kappa 池仍为 N6–10；Δ_max、权重门槛、跟踪参数都不变。拟合窗口按 v1/v5 的规律机械延伸：主拟合 N6 到 N_max，参考窗口 N5–9 和 N7 到 N_max。

## 回归：同一环境下 v0.3.4 与 v0.3.5 代码，均用 v5 配置
v0.3.4 代码取自 `results/weight_gate_085_20261025/source_snapshot`，各文件已逐个与 `CODE_MANIFEST_v0.3.4.sha256` 核对一致。
- 以下文件逐字节相同：全部 OPE 输出（`ope_rows_*`、`ope_curves`）、raw 分类、family、敏感性扫描、跨扇区分类、归一化。
- `gates.json` 只多出上面两个新键，原有键全部相同。
- 稳定排序带来的唯一变化：28 个物理 primary 在 `sigma_Delta` 打平时换了代表副本（换到另一个 block）。这些行的 Δ 差 ≤5e-14；逐副本的诊断列随副本改变，`Pnorm_ratio` 最多差 0.80，`level1_deviation` 最多差 0.003。轨迹拟合的差 ≤4e-13，stageB 的映射内容不变。
- 注意：第一次开发运行时，`python -m` 把 cwd（live 代码）放在了 sys.path 最前面，标为 v0.3.4 的那次实际用的是 v0.3.5 代码。该目录已改名为 `INVALID_v034label_ran_live_v035_code`，正确的基线是用 cwd = 代码目录重跑的。

## v6（N5–12）开发运行要点
- K² 回归：N12 共 40 个通道，最大相对差 5.3e-15，guarded id 全部一致。OPE 回归：18497 行全部匹配（N12 占 758 行），最大相对差 2.8e-11。
- N12：106 个 primary 模式、264 个原始能级；扇区泄漏 5.2e-17。4 个 target 源窗口（(0,0) L1、L3，(0,1) L0、L2）均为 `same_eigensolve_gauge`。
- 锚点（N12）：J 的 Δ=2；stress 的 Δ=2.999996；φ 0.5899、T 1.4695。三者的 κ 都为 0，Pnorm 闭合在 1.01–1.06 之间。
- (0,0) L3：17 个 descendant，18 个 `unclassifiable_unguarded`（没有守护源，符合预期）。(0,x) 扇区中 Δ≤6 的能级分类比例与 N10、N11 相近。
- 轨迹：162 条（与 v5 相同）。80 个 Δ≤6.5 的 N12 primary 全部接上已有轨迹。23 条低能轨迹的外推值变化是 v5 误差的 0.07–0.46 倍，中位数 0.27。
- OPE：180 条曲线含 N12。截距变化与 v5 误差之比，中位数 0.27，90% 分位 0.73。超过 1σ 的有 7 条，其中 3 条是平凡值（λ≈0 或恒为 1），其余 4 条在 1.0–1.34σ 之间。
- N12 的盲重收缩值与生产 ope3 一致：φφS 0.2007、φφT 1.1940、SSS 0.3605。SSS 从 N9 到 N12 依次为 0.168、0.248、0.310、0.361，是单调增长，不是 N12 单独跳变；它的 1/N 外推值 1.06±0.26，受模型主导，不可靠。
