# 盲 P/D 分析代码（blind_pd_pipeline）交接文档（截至 2026-10-25 晚）

本文讲清盲分析代码的结构、数据流、每一步的判据、版本与目录分布、运行方法、门槛、输出和已知问题，供接手的会话直接上手。项目整体进度另见 `analysis/handoff_20261025.md`（含第 4b、4c 节）。

---

## 0. 阅读顺序
1. 第 1 节的边界约定。**必须遵守**。
2. 第 2 节的目录地图：搞清楚哪份代码是冻结版、哪份是分支、哪份是共享工作区。
3. 第 3 节怎么运行：有两个坑（`-X utf8` 和 cwd）。
4. 第 4–6 节的数据流和模块细节，改代码前一定要读。
5. 第 10 节的已知问题、第 12 节的待办。

---

## 1. 边界与工作约定
- **盲分析边界**：不读 arXiv:2306.16435 的 P/D 标签或数值。只有在盲结果冻结之后，才能用 `blindpd.unblind` 单独做比较。以下内容一律跳过：解盲目录（`*_unblind`）、`docs/CHANGES_v0.3.4.md`（里面有解盲后的 Table III 对比）、`docs/REPORT_blind_v0.2.1_20261021.md` 中带“论文 P/D”字样的段落、`results/weight_gate_085_20261025/` 的报告，以及 `DQCP_vstmixing/tableVI_*` 目录。
- **已经看过部分标签**：本会话的 grep 曾误看到几条论文的 P/D 标签，其他会话也看过一些。所以之后的修订只能称为“保留盲规则的独立强化检验”或“冻结后的方法修订”，**不能**宣称是严格独立的盲分析。
- **冻结的东西不改**：旧 config、旧结果目录、旧代码快照都不动。判据只能通过新建 config 修改；新版本放进新目录。程序拒绝写入非空的输出目录。
- **新规则先冻结再运行**：要先写进 config 或文档，再拿数据跑。看到结果后才做的修正，必须如实记录（参见 v0.4.0 的 run1–run4）。
- **集群**：提交作业前，先把 sbatch 给用户看；提交后不轮询。集群上删除任何东西之前，要先备份到 NAS 并读回校验。SO5G44R2*、SO5G44R200_*、SimBootJob 属于其他项目，不要动。
- **同一时间只让一个会话做正式运行和改代码**。10-25 出现过两个会话重复做同一件事的情况（v0.3.5 正式运行、冻结环境）。

---

## 2. 目录与版本地图

| 位置 | 内容 | 状态 |
|---|---|---|
| `analysis/blind_pd_pipeline/` | 共享工作区：live 代码 v0.3.5、所有输入（`inputs/`）、历史结果（`results/`）、文档（`docs/`）、各版本代码清单（`CODE_MANIFEST_v*.sha256`） | live 代码与 `CODE_MANIFEST_v0.3.5.sha256` 一致。其他会话可能会改，用之前先核对 manifest |
| `fuzzy sphere计算事务/N12_blind_dual_gate_20261025/` | 另一个会话建的：**冻结环境 `.venv`**（Python 3.10.12 / numpy 2.2.6 / pandas 2.3.3，Windows）、v0.3.5 源码快照 `source_snapshot/`（与 manifest 逐字节一致）、**正式运行** `runs/gate090`（N5–12，w=0.90）和 `runs/gate085`（w=0.85，属于解盲之后的敏感性分析）、配置 `config/gate090.json` 和 `gate085.json`、`environment_receipt.json` | gate090 是目前 N5–12 的**正式基线** |
| `analysis/blind_pd_pipeline_v0.4.0_hardening_20261025/` | **v0.4.0 分支**：强化层 `blindpd/harden.py`（T1–T7），规则 `config/harden_v1.json`，结果 `results/harden_v1_on_gate090/`（最终版 run4），回归 `results/regress_run_on_gate090/`，修正提案 `docs/PROPOSAL_descendant_span_v1.md`，`README.md`，`CODE_MANIFEST_v0.4.0.sha256` | 分支，基线是 gate090 |
| `analysis/blind_pd_pipeline_v0.4.1_fixes_20261025/` | **v0.4.1 分支**（从 v0.4.0 复制）：修复代码复查的 R1–R6（`docs/CHANGES_v0.4.1.md`）；**已冻结**的后裔空间规则 `config/descendant_span_v1.json` + `docs/RULES_descendant_span_v1.md`（sha 见 `FROZEN_RULES.sha256`，留给 v0.5.0-dev 实现）；`CODE_MANIFEST_v0.4.1.sha256`；回归结果 `results/` | 开发分支，未定为正式基线 |
| **`analysis/blind_pd_pipeline_v0.5.0_20261025/`** | **v0.5.0 正式冻结版**（10-25 用户决定）：正式分类为 v0.4.1 加 descendant_span_v1 选项 B；正式 config 为 `config/blind_v7.json`；入口为 `python -X utf8 -B -m blindpd.formal <config> <新目录>`，依次执行 run、harden、resolve。代码只读，见 `docs/RELEASE_v0.5.0.md` 和 `FROZEN_CODE_v0.5.0.json` | **当前正式代码**。用它做的正式运行还没开始 |
| `analysis/blind_pd_pipeline_v0.5.0-dev_descspan_20261025/` | **v0.5.0-dev**：实现 descendant_span_v1（`blindpd/descspan.py`、`resolve_s3.py`），干跑 B / A / S1′（`docs/DRYRUN_descendant_span_v1.md`）；不启用规则时与 v0.4.1 逐字节等价 | 开发版本，干跑不是正式结果 |
| `analysis/blind_pd_review_20261025_codex/` + `BLIND_PD_CODE_REVIEW_20261025_CODEX.md` | Codex 代码复查（R1–R6）的证据和复现脚本 | 只读 |
| `analysis/blind_pd_pipeline/results/dev_v0.3.5_20261025/` | v0.3.5 在本机 Python 3.14 上的开发运行（v5 回归，以及 v6 的 N5–12） | 开发结果，不正式 |
| `analysis/blind_pd_pipeline/results/blind_v0.3.4_20261023/` | 上一个正式版（N5–11，Python 3.10.12，Linux/Cowork VM） | 冻结 |
| `analysis/blind_pd_pipeline/results/weight_gate_085_20261025/` | 另一个会话的 w=0.85 分支，**含解盲内容** | 不要读报告。它的 `source_snapshot` 与 v0.3.4 manifest 一致，可以当 v0.3.4 代码基线使用 |
| `analysis/N12_Lle3_preliminary_20261025/`（及同名 zip） | N12（L≤3）初步数据包：集群记录、盲分析输入、N12 开发结果、汇总表 | 141 个文件，SHA256SUMS 已校验 |
| `E:\CodeXFiles\DQCP_vstmixing\BLIND_PD_ENHANCEMENT_HANDOFF_20261025.md` | 外部提出的强化检验清单（T1–T7） | v0.4.0 已按它实现 |
| 集群 `/nfs/work/researcher/blind_pd_20261021/` | 集群端导出器 `code/`（含 `export_kk_v035.jl`），各次导出（`export/N5..10`、`export_N11_20261023`、`export_N12_20261025`），`review_v035/`（N12 导出脚本和日志） | 只读导出 |

**版本历史**（同一套代码，按 config 区分输入范围）：

| 代码 | config | 内容 |
|---|---|---|
| v0.1.0 | blind_v1 | 首版，N5–10。OPE 只按能量匹配（有 bug，已归档） |
| v0.2.0 / 0.2.1 | blind_v2 | 整数扇区精确重收缩（fullQ 边）；nonprimary 拆成两类；完整的敏感性扫描 |
| v0.3.0 | blind_v3 | stageB 扇区：half（半整数 (½,½)）、11ext（(1,1) 扩窗 N5–7） |
| v0.3.1 | blind_v3 | 只改 OPE：S 用带号的 Z_S_raw；奇数 ℓ 张量用 me₁+(−1)^ℓ me₂；半整数行的带号值；曲线取模规则 |
| v0.3.2 | blind_v3 | 外部审计修复：A1 stageB 截断严格误差界（imagenorm）、A5 全部输入 sha 的首尾校验、A6 代表行取完整行、能量匹配歧义 |
| v0.3.3 | blind_v4 | half 扇区接入原始窗口补算边（rawtarget），收缩变为精确的 `exact_raw_window` |
| v0.3.4 | blind_v5 | 加入 N11：Z 改从 ope3.toml 读，`ope_fullq_rows_extra` |
| v0.3.5 | blind_v6 / gate090 | 加入 N12（shadow run）：target 窗口作源的扇区、`block_top_frontier`、gauge 检查、稳定排序 |
| v0.4.0（分支） | harden_v1 | 冻结后的强化层 T1–T7，不改基线 |
| v0.4.1（分支） | gate090 / harden_v1_on_v041run | 修复复查 R1–R6：T3 扇区存活判定、T5 跨副本汇总、stageB 截断界不再清零、NaN 界不放行、回归先比 pid 集合、追踪歧义改为完整 assignment |

---

## 3. 运行

### 3.1 环境
- **正式运行**必须用冻结环境：`E:\CodeXFiles\fuzzy sphere计算事务\N12_blind_dual_gate_20261025\.venv\Scripts\python.exe`。本机的 Python 3.14 只能做开发运行。集群上的 python3 没有 numpy。
- **一定要加 `-X utf8`**：`run.py` 用 `open(cfg_path)` 读配置时没有指定编码，Windows 上默认按 GBK 解码，配置里的中文路径会变成乱码，然后报 FileNotFoundError。gate090 的配置文件本身是正确的 UTF-8。
- **cwd 必须是要运行的那份代码的根目录**：`python -m blindpd.run` 会把 cwd 放在 sys.path 最前面，设 PYTHONPATH 不管用。如果在共享目录下运行别处的代码副本，实际导入的是共享目录里的 live 代码。config 一律用绝对路径。
- PowerShell 5.1 执行 .ps1 时，含中文路径的脚本必须存成带 BOM 的 UTF-8，否则路径会乱码，还可能误建出乱码目录。

### 3.2 命令
```
cd <代码根目录>
<venv>\python.exe -B tests\test_units.py
<venv>\python.exe -B tests\test_regression_kk.py <config>      # 相对路径以 cwd 为基准
<venv>\python.exe -X utf8 -B -m blindpd.run <config.json> <新输出目录>
<venv>\python.exe -X utf8 -B -m blindpd.harden <harden_config.json> <新输出目录>   # 仅 v0.4.0 分支
python -m blindpd.unblind <冻结的盲结果目录> <论文清单 csv> <输出目录>              # 只在冻结之后，单独进行
```
- `run_blind.sh` 是 Linux 下的包装脚本，依次跑 units → regression_kk → run。
- config 里的相对路径以 **config 所在目录的上一级** 为基准（`base = dirname(dirname(cfg))`）。
- 运行时间：在 N5–12 上，`run.py` 约 1 分钟（本机），`harden` 约 3–5 分钟。

---

## 4. 数据流

```
集群 Tcc run 目录（blocks/, kk/, targets/）                fullQ 目录（edges/fullQ_*.ckpt）       parity / ope3 目录
        │ cluster/export_kk.jl（只读）                            │ cluster/export_ope_edges.jl             │ 复制
        ▼                                                         ▼                                         ▼
inputs/kk_export_20261021/export/N{N}/meta.json + edges/*.f64   inputs/ope_export_20261021/export/N{N}/   inputs/physics_Nle12_20261025/N{N}/
                                                                 ope_meta.json + ope_edges/*.f64          parity.csv, ope3.toml, coverage_run.toml …
                                                                 + xy_blocks_raw.csv（N11、N12 的回归行）
stageB：inputs/stageB_export_20261021/exportB/{half,11}/N{N}/stageB_meta.json（cluster/export_stageB.jl）
         inputs/stageB_rawtarget_20261023/half/N{N}/export、inputs/stageB_imagenorm_20261022/imgnorm_v2.csv、stageB_production_rows_*
release 行：analysis/Nle10_corrected_release_20261019/results/current/ope/per_N_rows.csv（N≤10；只取群论常数和回归行，含 "paper" 的列一律丢弃）
        │
        ▼  blindpd/run.py
 κ 阈值 → 逐 N 谱分析（primary 模式 / 后裔家族 / 原始能级分类）→ 物理副本合并 → 跨 N 轨迹 → 1/N 拟合
 → 整数扇区 OPE 精确重收缩 + 回归门槛 → stageB 扇区 → OPE 曲线 → 敏感性扫描 → gates.json + MANIFEST.json
        │
        ▼  （v0.4.0 分支）blindpd/harden.py：读取冻结运行，重算内部量，输出 T1–T7
```
- 正式基线 gate090 的输入根目录：`blind_pd_pipeline/inputs/kk_export_20261021/export`（N5–12）、`inputs/physics_Nle12_20261025`（N5–12）、`inputs/ope_export_20261021/export`（N5–12）。
- N12 的输入来自 shadow run `results/N12_shadow_20261024`：3888 的 8 个 block，加上 kkext 的 4 个以 target 窗口为源的扇区。fullQ 来自作业 5537，parity 来自作业 5441。

---

## 5. 模块详解（`blindpd/`）

### 5.1 `io.py`：读入
- **`SizeData(export_dir, physics_dir, N)`**：读取一个 N 的 KK 导出。
  - 定标：`calibration.coefficients`（c₁, c₂）、`alpha`、`E0`；Δ = α(E − E0)。
  - `blocks[key]`（key 形如 `s{a}_s{b}_L{L}`）含 energy、c2、x、dim 等字段。v0.3.5 起，没有 block 的扇区（N12 的 kkext 扇区）由导出器用边的源窗口补出一个条目，标记 `source_window = "target"`，其 X 和 P 从 parity.csv 中 `window == "target"` 的行读取。
  - `parity[key]`：物理宇称 P，来自 parity.csv（普通 block 读 `window == "block"` 的行），要求能量一致到 1e-9。
  - `edges[(a,b,li,lf)]`：边的元数据，包括 source_E/target_E、target_frontier、target_status、列 sha。
  - **`edge_arrays`**：读 `.f64`，布局是 `O1[nt,ns]`、`O2[nt,ns]`、`G[2,2,ns]`，列主序，读入时校验 bin 的 sha。由此得到约化生成元 **M = c₁O₁ + c₂O₂**，以及每个源态的**全空间像范数** `full = cᵀ G c`。
  - **`gauge_check`**（v0.3.5）：凡是目标落在源窗口 gauge 下的边（状态为 `reused_run_window` 或 `block_top_frontier`，或指向 target 源窗口的边），其 target 列 sha 必须等于该窗口的源列 sha。
- **`BLOCK_TARGET_STATUS`** = (`reused_run_window`, `block_top_frontier`)：表示边的目标就是 block 窗口本身。
- **`tree_hashes` / `READ_LOG`**：运行开始和结束时，对全部输入算 sha；读过的每个二进制文件也登记 sha。运行期间输入若有变化就报错退出。

### 5.2 `kk.py`：KK 判据
- `required_lf(L)`：L=0 时为 [1]，否则为 [L−1, L, L+1]。
- **K²** = Σ_lf (2lf+1)/(2L+1) · KᵀK，其中 K = M·[E_t < E_s − atol]，即只取降能部分。
- **守护源**：E_s < 每条所需边的 target_frontier − atol。只要缺一条必需的边，该扇区就**没有守护源**（N12 的 (0,0) L3 就是这种情况）。
- 按 C2 通道分开，再按 (X, P) 分扇区；记录扇区间耦合 `sector_coupling_max`。
- 每个扇区对 K² 对角化，得到本征值 w，以及 **κ = w/(2Δ̄)**，其中 Δ̄ 是本征向量的能量期望。
- **`primary_modes(sd, blk, sec, thr)`**：取 κ ≤ thr 的子空间，在其中对角化 H，得到投影 Δ、σ_Δ = α‖(H−E)q‖、主导态及其权重。
- 生产代码（Tcc kk_classify）用的是固定阈值 K² ≤ 0.25。盲分析用 κ 阈值，两者不能混为一谈。

### 5.3 `thresholds.py`：κ 阈值（预先写定的规则）
- 在 N6–10 的汇总池中（`kappa_rule.pool_sizes`，L ≤ L_max，Δ̄ ≤ Δ_max，K² 为 0 的模式不计），对 log10 κ 做直方图（bin 宽 0.25，网格从 −12 起），在 [1e-3, 10^−0.5] 范围内取计数最少的 bin 的中心。
- 结果 **κ_thr = 0.042169650342858224**。从 v0.2 起一直不变，加入 N11、N12 后池子仍然是 N6–10。
- 注意：谷底 bin 不是空的（v0.4.0 T4 中谷底计数为 5–17）；只改 bin 宽或起点，阈值就会在 0.028–0.045 之间变动。所以这不是“物理谱隙”的证明，见第 10 节。

### 5.4 `spectrum.py`：逐 N 谱分析（`analyse_size`）
- **分类基 `Basis`**：每个 (pair, L) 用 block 窗口，或者 KK 阶段解出的扩展目标窗口（`guarded_lowest_window`）。
  - 扩展窗口的符号，由约化厄米共轭关系 M_revᵀ = (−1)^(L'−L)·√((2L'+1)/(2L+1))·M_fwd 确定，可以链式传递。符号不一致时报错。
  - stageB 扇区和 target 源窗口属于同一次本征求解，记为 `same_eigensolve_gauge`，符号恒为 +1。
  - `block_top_frontier` 按 block 窗口处理（v0.3.5）。
- **primary 模式**：在 κ_thr、κ_thr/3、3κ_thr 三个阈值下分别求。`stable_kappa_x3` 的含义是：在 ÷3 和 ×3 两个阈值下，都存在 |ΔΔ| < 0.01 的对应模式。
- **后裔家族**：P 是 Λ 的升能部分。第 n 级由第 n−1 级作用 P 得到，在每个自旋 L' 上保留奇异值最大的 m(n, l, L') 个方向（3 维、一般 Δ 下 P^n 的重数）。奇异值 ≤ `NULL_SV = 0.3` 的方向视为零像（真空、守恒流的散度）。级数 ≤ 7，并要求 Δ_父 + n ≤ Δ_max + 0.5。恒等算符没有家族。
- **宇称规则**：每作用一次 P_μ，η = P(−1)^L 变号，所以 P' = P₀(−1)^(L₀+n+L')。
- **诊断量**：
  - `Pnorm_ratio` = Σ_L' (2L'+1)/(2L+1)·‖P q‖²_窗口 / (6Δ)：只算窗口内的部分，用于检查 primary 的范数闭合；
  - `level1_deviation`；
  - `family_spans`：秩、最小奇异值、`rank_ambiguous`、扇区泄漏、能级偏差。
- **原始能级分类**（门槛 w = `raw_class_weight` = 0.90）：
  - **w_P** = 在 primary 子空间（κ_thr）上的投影权重；
  - **w_D** = 在后裔空间 `allD = _orth(hstack(所有家族方向))` 上的投影权重。
  - 判定顺序为 **`if 守护 and w_P≥w → primary; elif w_D≥w → descendant; elif 非守护 → unclassifiable_*; elif w_P≤1−w → nonprimary_{no|partial}_family_coverage（以 w_D 是否 ≤0.3 区分）; else mixed_primary_descendant`**。
  - **这个顺序是 P 优先**。双通过的能级会被静默判成 P，这是已知缺陷，见第 10 节。
- v0.4.0 分支新增可选参数 `extra`：把每个 (a,b,L) 的 basis、KK 通道、三个阈值下的 Q、allD 和家族交给 `harden.py`，返回值不变。

### 5.5 `run.py`：主流程（按代码顺序）
1. **读入与校验**：读 config；拒绝写入非空目录；对全部输入根目录做 sha 校验（开始和结束各一次）。
2. **κ 阈值**：见 5.3。
3. **逐 N 调用 `analyse_size`**，得到 primary 模式、原始能级、家族、gates、模式向量。
4. **物理副本合并**：同一个 SO(5) 多重态在不同 (sA,sB) block 里的副本，在每个 (N, C2, L, P) 内用匈牙利算法匹配，容差 `copy_match_tol = 0.02`，合并成一个 `phys_id`。代表行取 σ_Δ 最小的那一行（v0.3.5 起用 `kind="stable"`）。原始能级按 `phys_level_key = N{N}:C{C2}:L{L}:P{±}:{E:.7f}` 合并，取 CLS_ORDER 最优的类，并记录各副本的类是否一致。
5. **跨 N 轨迹**（`tracking.py`）：输入 Δ ≤ Δ_max+0.25 的代表 primary。在每个 (C2, L, P) 扇区内，对相邻 N 做匈牙利匹配，代价为 |Δ − 预测值|，预测值由轨迹最后两点作 1/N 线性外推得到。代价 > `max_jump = 0.3` 时拒绝匹配；有其他方案与最优代价相差 < `ambiguity_margin = 0.05` 时，标为 ambiguous。
   - **命名**：`blind_name = {rep}|L{L}|P{±1}|b{k}`，k 按 Delta_N10 排序。
   - **插入算符**：φ 取 C2=2 L0 P− 的最低轨迹，T 取 C2=5 L0 的最低轨迹，S 取 C2=0 L0 中最低的非真空轨迹，三者都要求覆盖全部 N。
6. **拟合**（`fits.py`）：主拟合为 a + b/N，用 `main_fit_sizes`（v6 是 N6–12）。err_main = hypot(SE, 换窗最大差)，参考窗口为 N5–9 和 N7–12。另外列出二次拟合的差 `model_diff`、`err_with_model` 和 `model_dominated`。窗口规则是：主拟合取 N6 到 N_max，参考窗口取 N5–9 和 N7 到 N_max。
7. **整数扇区 OPE**（`ope_exact.py`）：用 fullQ 边 ⟨t‖O_p^(ℓ)‖x⟩ 与盲 primary 向量 z 做精确收缩。
   - 回归门槛：重建生产 KK 模式（K² ≤ 0.25）做收缩，必须逐行复现 release 行（N≤10）以及 `ope_fullq_rows_extra`（N11、N12）的 |me|，相对差 ≤ 1e-8，否则停止运行。
   - Z：N≤10 取自 release 行，并与 ope3.toml 核对；没有 release 行的 N（N11、N12）直接从 ope3.toml 读。
8. **半整数扇区**：先用生产向量按 (N, C2, L, P, Δ) 匹配（`ope.py`，exact < 1e-6，approx < 2e-3，有歧义时不认身份）。stageB 结果出来后，曲线改用 stageB 的精确收缩。
9. **stageB**（`stageb.py`）：
   - half 用 N5–11，11ext 用 N5–7。用 `StageBData` 模拟 SizeData，扇区编码为 s9_s9（half）和 s8_s8（11ext）。
   - 宇称：P = pseg·(−1)^(N+L)，必须与整数扇区同能量的副本逐个一致。
   - 门槛：gauge 共轭残差 ≤ 1e-10；KK 回归 1−overlap ≤ 1e-9；OPE 回归 ≤ 1e-10。
   - stageB primary 用匈牙利算法映射到整数扇区的 phys_id（容差 0.02）。
   - 收缩状态：`exact_raw_window`（有 rawtarget 时）、`exact_in_saved_span`，或 `truncated_certified`（严格界 ≤ 1%）。
10. **OPE 曲线**：每个 (route, rank, X_track, Z_track) 一条。
    - 整数扇区优先取 zonal 的 s0_s0 分量来定相位；如果某个 N 上只有非 zonal 扇区，则所有 N 一律取模。
    - 同时记录跨扇区的 |λ| 差和符号是否一致。
    - 如果按模长的拟合截距为负，标为 `negative_magnitude_intercept_diagnostic_only`。
11. **敏感性**（`sensitivity.py`）：逐项变动下列参数并重新分类，记录类别改变数和 P↔D 直接翻转。
    - 生成元改用 φ 或 T 定标；
    - 系数比例 ×0.99、×1.01；
    - κ 阈值 ÷3、×3；
    - 权重门槛 0.8、0.95；
    - 零像判据 0.1、0.6；
    - 跟踪参数网格。
12. **写出**：全部表格、gates.json、MANIFEST.json（config、代码、输入、输出的 sha，环境，`blind: true`）。

### 5.6 `ope_exact.py`：OPE 约定（不要随意改）
- **矩阵元**：
  - φ（Γ²）：me = me₁；
  - T（Q_G）：me = me₁ + (−1)^ℓ me₂；
  - S：me = β₁me₁ + β₂me₂ − ⟨O_S⟩_vac⟨Z|X⟩，并且只在 P_X·P_Z = +1 时保留。
- **λ_iso** = c_ℓ · me / (Z_O · CG_iso)，其中 c_ℓ = √((2ℓ+1)!!/ℓ!)。φ 和 T 用 |Z|；S 用带号的 Z_S_raw（取值 −1）。
- **源向量的符号**由单态插入定出：β·⟨x|O_S|x⟩ ≈ ⟨O_S⟩_vac > 0。同一态的对角通道，先令 z → sign(z·x)·z。
- **选择规则**：φ 插入要求 P_X·P_Z = −1，S 和 T 要求 +1；还有 Bose 规则：X 就是插入算符本身时，偶 ℓ 只允许对称表示、奇 ℓ 只允许反对称表示，即 5⊗5 中的 {10}、14⊗14 中的 {10, 81}。
- 奇数 ℓ 的张量通道标为 `odd_tensor_unverified`，不进入发布。
- **发布条件**：CG 受支持、宇称允许、不违反 Bose、不属于奇数 ℓ 张量，且 X 和 Z 都有轨迹。stageB 还要求收缩状态是精确的或已认证。
- CG 和自旋因子取自 release 行（属于群论常数）；所有含 "paper" 的列一律丢弃。

### 5.7 其他模块
- **`so5.py`**：由二次 Casimir 反推 B₂ 不可约表示（归一化为 C2(5)=2、C2(10)=3、C2(14)=5）。[0;4] 的 35 记作 `35p`；Casimir 对应多个表示时记作 `C2=c{…}`。
- **`normalization.py`**：每个 N 的常数台账（g、E0、α、c₁、c₂、Z_φ、Z_T、Z_S_raw、β、⟨O_S⟩，以及 κ_thr），CG 表，约定因子（c_ℓ，以及解盲时才用的换算因子）。
- **`unblind.py`**：解盲专用，只在冻结之后单独运行。它先按 MANIFEST 校验盲结果目录未被改动。**日常工作不要运行它，也不要读它的输出。**
- **`harden.py`**（只在 v0.4.0 分支）：见第 11 节。

---

## 6. 输入格式要点
- **`meta.json`**（`export_kk.jl`，v0.3.5）：
  - `calibration{coefficients, alpha, E0, ...}`；
  - `blocks{key: energy, c2, x, rh, dim, parity, ...}`，其中 target 源窗口的条目带 `source_window = "target"`、`source_colsha`、`x = null`；
  - `edges[{key, a, b, li, lf, ns, nt, source_E, target_E, source_C2, target_C2, target_frontier, target_status, energy_atol, bin, bin_sha256, source_colsha, target_colsha, ...}]`；
  - `production_projections`：生产 KK 在各阈值下的通道，供回归门槛使用。
- **target_status 的取值**：
  - `reused_run_window`：目标就是 block 窗口；
  - `block_top_frontier`：同样是 block 窗口，前沿取在 block 顶端（N12 的 (0,0) L1→L0）；
  - `guarded_lowest_window`：KK 阶段另外解出的、最低若干态完整的目标窗口；
  - `stageB_full_window`（只出现在 stageB）。
- **`parity.csv`** 的列：`sA, sB, L, window(block|target), index, X, energy, Delta, C2, P_raw, P, residual`。
- **`ope_meta.json`**（`export_ope_edges.jl`）：每条边含 `identity{sector, insertion, rank, source_labels, ...}`、`scols`、`parts`、`nt`、`ns`、`bin`。target 是原始窗口里的态（nt 等于窗口维数）。
- **`xy_blocks_raw.csv`**：fullQ 在集群端算出的 me₁ 和 me₂，作为 N11、N12 的 OPE 回归参照。
- **`ope3.toml`**：`phi_normalization`、`Z_T`、`Z_S_raw`、`beta`、`vacuum_expectation_Os`。**`coverage_run.toml`**：`g`。

---

## 7. 配置字段（以 blind_v6 / gate090 为例）
| 字段 | 值 | 含义 |
|---|---|---|
| `sizes` | 5–12 | 整数扇区参与的 N |
| `main_fit_sizes` / `window_fit_sizes` | N6–12 / [N5–9, N7–12] | 1/N 拟合的主窗口和参考窗口 |
| `Delta_max` / `L_max` | 6.25 / 4 | 分析窗口 |
| `kk_export`、`physics`、`ope_export`、`ope_per_N_rows` | 路径 | 输入 |
| `kappa_rule` | 汇总池 N6–10，搜索范围 [1e-3, 10^−0.5]，bin 宽 0.25 | κ 阈值规则 |
| `raw_class_weight` | 0.90 | 权重门槛（gate085 为 0.85，属于解盲后的敏感性分析） |
| `family_max_level` / `family_Delta_margin` | 7 / 0.5 | 家族构造范围 |
| `tracking_rule` | max_jump 0.3，ambiguity_margin 0.05 | 跨 N 匹配 |
| `copy_match_tol` | 0.02 | 物理副本合并 |
| `stageB` | half N5–11（含 rawtarget）；11ext N5–7 | stageB 扇区 |
| `ope_fullq_rows_extra` | N11、N12 的 xy_blocks_raw.csv | 没有 release 行的 N 的 OPE 回归参照 |
| `window_policy_N11/N12` | 文字说明 | N11 的覆盖到 Δ≈6.0；N12 只有 (0,x) 扇区，(0,0) L3 没有守护源 |

---

## 8. 门槛与回归（任一不满足即停止运行）
- **K² 回归**（`tests/test_regression_kk.py`）：重算的通道 K² 本征值与生产 projections 的相对差 < 1e-9，guarded id 完全一致。N12 共 40 个通道，最大差 5.3e-15。
- **OPE 回归**：v6 下 18497 行全部匹配（N12 占 758 行），最大相对差 2.8e-11。
- **stageB**：gauge、KK 回归、宇称与整数扇区一致、OPE 回归。
- **gauge 列 sha**（v0.3.5）：N12 共检查 27 条边。
- **输入 sha 首尾一致**，读过的二进制都在已哈希的输入根目录内。
- **导出器回归**：`export_kk_v035.jl` 重新导出 N10，除新增字段和已被清理的 `eig_ckpt_sha` 外，meta 完全一致，78 个 bin 逐字节相同。
- **代码回归惯例**：新版本代码在旧 config 上跑出的结果，必须与旧结果逐字节相同，或者把差异逐项解释清楚。例如 v0.3.5 对 v0.3.4，只有 28 个打平的代表副本换了副本，Δ 差 ≤5e-14；v0.4.0 在 gate090 上 20 个输出逐字节相同。

---

## 9. 输出文件（每个运行目录）
| 文件 | 内容 |
|---|---|
| `primary_modes_all_copies.csv` | 每个 block 副本的 primary 模式（Δ、σ_Δ、K²、κ、Pnorm_ratio、level1_deviation、stable_kappa_x3、phys_id） |
| `primaries_per_N.csv` | 每个物理 primary 一行（代表副本、n_copies、副本间 Δ 差、track_id、blind_name） |
| `raw_levels_all_copies.csv` / `raw_levels_classified.csv` | 原始能级逐副本的分类和权重 / 物理能级（各副本的类别、类别是否一致、父 primary 及其轨迹） |
| `family_spans.csv` | 家族各级的秩、奇异值、泄漏、能级偏差 |
| `primary_tracks.csv` | 轨迹：各 N 的 Δ、拟合结果、ambiguous 标记 |
| `ope_rows_integer_exact.csv`、`ope_rows_stageB_exact.csv`、`ope_rows_half_production.csv`、`ope_curves.csv` | OPE 行和曲线 |
| `cross_sector_classification.csv` | stageB 与整数扇区同一能级的分类对比 |
| `sensitivity_scan.csv`、`borderline_levels.csv`、`tracking_sensitivity.csv` | 敏感性扫描 |
| `normalization_constants.csv`、`cg_table.csv`、`convention_factors.csv` | 台账 |
| `gates.json`、`MANIFEST.json` | 门槛记录 / 溯源 |

---

## 10. 已知问题与陷阱
1. **双通过被判成 P（T1）**：分类采用 P 优先的 if/elif。gate090 中同副本双通过有 24 个（N5 15、N6 4、N7 1、N12 4），合并成 17 个物理能级；另有 1 个跨副本分裂。v0.4.0 只在强化层里把它们改为 ambiguous，基线没动。
2. **后裔空间被近重复方向撑满（overcomplete）**：`allD = _orth(hstack)` 的截断只有 rtol = 1e-6。不同家族之间几乎重合的方向（奇异值 0.002–0.03）也被当成新方向保留。overcomplete 扇区共 26 个。按复查更正后的数字：24 个双通过中，20 个落在 overcomplete 扇区，3 个是 near_overlap，1 个两者都不是（原写的"23 个"不再使用）。非 overcomplete 的扇区中，有 84 个扇区共 99 个弱方向（原写"76 个扇区 / 91 个方向"，口径不一致）。修正规则**已于 10-25 冻结**：`v0.4.1/config/descendant_span_v1.json`，选项 B，SVD 截断 σ² ≥ 1−g，对称处理冲突。**尚未实现**，实现放在 v0.5.0-dev。
3. **κ 阈值不是谱隙**：汇总直方图的谷底不是空 bin，改动 bin 设置时阈值在 0.028–0.045 之间变化。按扇区看，gap_x3 有 814 个，no_clear_gap 有 123 个。
4. **`Pnorm_ratio` 不是完整的代数检验**：它只算窗口内的 P 部分。完整的逐态标量对易子见 v0.4.0 的 T2。S 参与了生成元定标，J（能标）和 stress（耦合 g）参与了定标条件，都不能当作独立证据。
5. **N12 的覆盖限制**：
   - 只有 (0,x) 扇区；
   - (0,0) L3 缺 L3→L4 边，没有守护源，18 个能级为 `unclassifiable_unguarded`；
   - (0,1) 在 L0 没有 Δ≤5 的标量 KK 源，所以没有 fullQ 边（N11 也是这样）；
   - N12 不在 stageB half 中；
   - 正式版要等 3889 完成后，重做 parity、fullQ 和导出。
6. **N5、N6 的小扇区**：态数很少，后裔和 primary 在有限窗口里抢同一批态。N5 已不在主拟合窗口内。
7. **数值环境**：冻结环境的版本号相同，但 Windows 的 BLAS 与原来 Linux 的二进制并不一样，所以不能宣称与 v0.3.4 的 Linux 运行逐字节等价。实测 gate090（冻结环境）与本机 3.14 的开发运行 `dev_v0.3.5_20261025/v035code_v6cfg`：原始能级分类和 w_P 完全相同，162 条轨迹及其命名一致，20 个输出中 15 个逐字节相同。OPE 主值的差异在数值精度量级，但并非全都只差在浮点末位：有一个近零通道的 `iso_model_dominated` 标记翻转了，近零矩阵元的相对截断界也有较大的绝对差，这些行都不可发布（据复查）。
8. 编码和 cwd 的坑见 3.1。导出器中的 `eig_ckpt_sha`，在 eig.ckpt 已被清理的 run 上为 null，这个字段只用于溯源。
9. **SSS（S 插入、X=Z=S）的 N 依赖很强**：N9→N12 依次为 0.168、0.248、0.310、0.361，单调增长，1/N 外推受模型主导，不可靠。

---

## 11. v0.4.0 强化层（`harden.py`）速览
- **读入**：基线 config 加基线运行目录。先校验基线的输出和 KK/physics 输入 sha，再重算 `analyse_size`，要求每个副本的分类与基线逐个相同（回归门槛）。
- **T1**：分开判定 pass_P 和 pass_D；记录跨副本、跨扇区冲突；对扇区重叠做原因分类（overcomplete 或 near_overlap）；判断模式本身是否落在后裔空间中。
- **T2**：Σ_A‖P_Aψ‖² − ‖K_Aψ‖² − 6Δ，其中 P 部分用全空间像 Gram 算出，是精确值。这一项只作展示，不改分类。
- **T3**：每个窗口去掉顶部 ΔΔ = 0.25 和 0.5（`ShrunkSizeData`），比较分类和模式。
- **T4**：逐扇区局部谱隙、直方图规则变体、÷3/×3 下的向量级对应、绝对 K² 截断对比。
- **T5**：轨迹状态。
- **T6**：按 FFK 2602.04958 式 (3.2) 找近短化后裔候选；用后裔能级检验 K² 归一化（level 1 和 2 的比值中位数为 1.00）。
- **T7**：`revised_class` 和 `revised_reason`、模式状态、OPE 身份状态。原有 457 个 primary 能级中，393 个保持不变，64 个改为待定。
- 规则在 `config/harden_v1.json` 中预先冻结。运行历史 run1–run4 及每次修正的原因见分支 README。

---

## 11b. v0.4.1（10-25 晚）：复查缺陷已修复
- 修复内容与逐项差异归因见 `blind_pd_pipeline_v0.4.1_fixes_20261025/docs/CHANGES_v0.4.1.md`。所有变化都能归到某一项修复，与复查给出的数字一致。
- `run.py` 的结果中，分类、原始能级、primary、Δ、拟合和命名都没有变。变化有三处：4 条轨迹的 `any_ambiguous` 由 True 变为 False（R6）；stageB 的 344 个"exact"行改为带严格界（R3），其中只有 N7 那一行（界 1.2963%）被撤下发布；OPE 数值不变。
- harden 层：13 条可发布 OPE 行的身份由 ok 变为 caution（R1）；10 条轨迹的状态改变，其中 7 条由 R2 引起、3 条由 R1 引起；R6 又让 3 条轨迹不再是 identity_ambiguous。
- 测试 `tests/test_fixes_v041.py` 覆盖了 R1–R6 的失败路径。

## 11c. v0.5.0-dev 干跑（10-25 晚）
详见 `blind_pd_pipeline_v0.5.0-dev_descspan_20261025/docs/DRYRUN_descendant_span_v1.md`。
- 验收检查全部通过：不该变的量逐字节不变；没被改动的扇区 \|Δw_D\| ≤ 7.8e-16；每个类别变化都能归到 S1、S2 或 S3。
- **24 个双通过（17 个物理能级），选项 B 的结果**：10 个能级为 P（由 S1 截去近重复方向得到）；3 个为 P_resolved（N6 一个，N12 的 35 L1 两个），**全部只靠 S3(b)**；4 个待定，全在 N5。N12 的 4 个案例：2 个为 P，2 个为 P_resolved。
- 全局：descendant 中有 37 个改变，其中 28 个降为 mixed；primary 457 个变为 448 个 P、3 个 P_resolved、6 个待定；可发布 OPE 行 3645 变为 3643；OPE 数值不变。
- **必须披露**：S3(b) 一次也没有给出 supports_D。冲突方向与小 K² 的 primary 方向重叠 ≥90%，所以 (b) 和 KK 判据高度相关，P_resolved 不能与干净的 P 合并。
- 选项 A 与 B 有 2 个副本不同（N5 81 L2，同一能级的副本走了不同规则）；S1′ 与 B 在 24 个案例中有 2 个不同。

## 12. 待办
1. **后裔空间修正：已完成。**10-25 用户决定采用 B 作为正式分类，并冻结为 v0.5.0。v1 规则保留，`primary_resolved` 作为单独标签，在表格和附录中单独标出。gate090（v0.3.5）今后只作为对照。
1a. **还需用户决定**：
   - 4 个 N5 待定能级，是否接受为待定；
   - 是否做 descendant 逐 multiplet 对号表（只作展示）；
   - 用 v0.5.0 做正式运行的会话由谁负责；
   - N12 等 3889 完成后，另建 blind_v8 config，代码不改。
1b. v0.4.1 是否作为新的正式基线，由用户决定。复查报告第四节列出的参数接口风险（`L_max`、`null_singular_value`、`bin_width_log10` 没有接入 config；harden 的基线 config sha 和输入没有在运行结束时复核）仍未处理。
2. **3889 完成后**：用 12 个 block 的统一 KK 重做 parity、fullQ 和导出，替换 N12 初步版；补上 (0,0) L3→L4；交叉检查 target 窗口与新 block 的能量和 parity。
3. **扩窗比较**（T3 的扩窗部分）：需要在集群上补算更大的窗口。作业要先给用户看。
4. **分量级的共形代数检验** [K_μ,P_ν] 与 [D,K]，以及 stageB 扇区的强化：都还没做。
5. 正式结果的所有权：目前 gate090 是另一个会话做的。今后的正式运行和发布只由一个会话负责，开始前先确认。
