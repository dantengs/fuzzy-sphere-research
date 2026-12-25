# 代码与分支交接：fuzzy sphere SO(5) DQCP（截至 2026-10-23）

> 给接手的新对话。本文只讲**代码在哪里、哪个是最新、各分支是什么**。作业、物理结果与当前任务见项目文档 `claude/handoff_20261023b.md`（它是总交接，先读它）。
> 本机 = 用户的 Windows 电脑 `xueyuejie-2026`。新对话要先用 `device_request_folder_access` 申请下面两个根目录，之后在 device_bash 里分别是 `$HOME/mnt/fuzzy sphere计算优化` 和 `$HOME/mnt/worktrees`（或 `$HOME/mnt/_tcc_bridge`，取决于申请的层级）。

## 0. 两个本机根目录

| 本机路径 | 用途 |
|---|---|
| `E:\CodeXFiles\fuzzy sphere计算优化` | **主 git 仓库**（`.git` 在这里，没有 remote，所有分支只存在于本机）。当前检出分支是 `Zhou_v0.0.1`（历史原因，不要在这里改代码）。各版本的工作树在 `.agent-worktrees\` 下，分析与盲分析在 `analysis\` 下。 |
| `C:\Users\researcher\.codex\worktrees` | 早期 Codex 会话的工作树（`n10-ope`、`zhou-v004` 等，见 §4），以及**集群中转目录** `_tcc_bridge`（relay 的 inbox/outbox/upload/download/xfer/work）。 |

启动集群中转：双击 `E:\CodeXFiles\fuzzy sphere计算优化\_tcc_relay2_start.cmd`（运行 `C:\Users\researcher\.codex\worktrees\_tcc_bridge\relay2.ps1`，窗口保持打开）。用法见 `claude/clusterseu_mcp_relay_20261016.md`。

---

## 1. 最新生产代码：Tcc v0.2.7（SO(5) DQCP ED 主线）

| 项 | 值 |
|---|---|
| 分支 / 标签 | `Tcc_v0.0.1` / `Tcc_v0.2.7`，commit **232da36**（完整 232da369…） |
| 本机工作树 | **`E:\CodeXFiles\fuzzy sphere计算优化\.agent-worktrees\Tcc_v021`** |
| 代码目录 | `…\.agent-worktrees\Tcc_v021\Tcc_v0.0.1\`（`src\` `bench\` `bin\` `configs\` `test\` `tools\` `kk\` `ope\`，`README.md`、`RESULTS.md`） |
| 版本号 | `src\version.jl`：`TCC_VERSION = v"0.2.7"` |
| 工作区状态 | 干净（10-23 检查，无未提交改动） |
| 集群部署 | `/nfs/work/researcher/Tcc_v0.0.1_20261011/code_v027/v027/Tcc_v0.0.1`，与本机工作树逐字节相同（handoff_20261023b §1） |
| Julia 环境 | 集群 `source /nfs/work/researcher/Tcc_v0.0.1_20261011/env.sh`（`TCC_PROJECT=/nfs/work/researcher/Zhou_v005_ParallelTune_20261006/env`，Julia 1.11.7，FuzzifiED 673810c1，KrylovKit 0.10.4）；本机测试脚本 `C:\Users\researcher\.codex\worktrees\_tcc_bridge\work\run.ps1`、`regress.ps1`（Julia 在 `E:\CodeXFiles\O5 vector model fuzzy sphere\.runtime\julia-1.11.7`） |

入口：`bin/tcc.jl run.toml [stages…]`（basis → tune → spectrum → targets → kk → ope → summary）；覆盖复算驱动 `bench/coverage_run.jl run.toml DCUT KMAX`；OPE 扩展 `bench/ope3_run.jl`；宇称 `bench/parity_run.jl`；单独算 targets `bench/targets_run.jl`。

### 1.1 Tcc 版本谱系（全部在 `Tcc_v0.0.1` 分支，标签 `Tcc_v0.1.0` … `Tcc_v0.2.7`）
| 标签 | commit | 内容摘要 |
|---|---|---|
| Tcc_v0.1.0–v0.1.15 | — | 统一段算符库、驻留模式、统一入口、调 g、KK/OPE、窗口扩展、C2 抛光等（逐项见代码目录 `README.md` 表格、项目文档 `tcc_overview_vs_original_20261012.md`） |
| Tcc_v0.1.16 | e772bab | 内建验收门槛（gates.jl、列 SHA、提交标记式检查点替换） |
| Tcc_v0.1.17 | 1a50b33 | target 从头扩窗口、按块维数选作用核（2×10⁷）、补空间复核、段内粒子–空穴半量构建（N≥10 默认） |
| Tcc_v0.2.0 | a0c93c0 | 生产冻结：+ target 首次 k 估计（`targets.first_k`）+ basis 阶段 BLAS 16 |
| Tcc_v0.2.1 | 779cec3 | 合入 `src/ope3.jl`、`bench/ope3_run.jl`（SSS/STT/TTT 等） |
| Tcc_v0.2.2 | 346f40b | `source_lmax`（扩到 L4） |
| Tcc_v0.2.3 | a373565 | 物理宇称 P：`src/parity.jl`、`bench/parity_run.jl` |
| Tcc_v0.2.4 | 7ea0c6a | KK 模式宇称、`tools/ope3_parity_join.py` |
| Tcc_v0.2.5 | 4f024a1 | KK 后扩窗口时源态按能量映射 |
| Tcc_v0.2.6 | a78af3b | ope3 `half_only` |
| **Tcc_v0.2.7** | **232da36** | `targets.source_delta_max`（Δ 上限）、`bench/targets_run.jl` |

集群上每个版本都有部署目录 `/nfs/work/researcher/Tcc_v0.0.1_20261011/code_v0115 … code_v020, code_v021 … code_v027`（各含 `COMMIT` 文件）。生产数据：N5–10 `results/supp_v027_20261016/N*`，N11 `results/supp_v0116_20261012/N11`，N12 `results/supp_v0116_20261012/N12`。

已知未修（建议另开 v0.2.8）：外部审计 A2–A4（Stage B 不能重启、half OPE 缓存身份不含 g、流水线不检查上游变化），生产数据中未触发（`claude/external_audit_check_20261022.md`）。
**11-01 更新**：已在 **Tcc v0.2.8** 修复（commit 3e2eba2，标签 `Tcc_v0.2.8`，同一工作树；Stage B 脚本收进 `bench/xy_half_extend.jl`；测试 `test/t14_v028.jl`、`test/t15_stageb_restart.jl`；说明见代码目录 README 的 v0.2.8 行与台账批次 B-v028）。**尚未部署到集群**（`code_v028` 未建），生产数据仍是 v0.2.7。

### 1.2 Tcc 相关的旁支
| 分支 | commit | 本机工作树 | 说明 |
|---|---|---|---|
| `Tcc_research_v0117` | a0c93c0 | 无（未检出） | v0.1.17 研究分支，已快进进 `Tcc_v0.0.1`（=v0.2.0），只读保留 |
| `Tcc_ph` | 4ad2e3a | 无 | 段内粒子–空穴映射原型，已移植进 v0.1.17 的 `src/ph.jl` |
| `test/t4-operator-derivation` | 408b1a6（362a523、a6a33fd） | `E:\CodeXFiles\fuzzy sphere计算优化\.agent-worktrees\Tcc_t4_operator` | 基于 v0.2.7：rank-4 张量 t4 插入算符推导与 N4–N7 验证、FS→bootstrap 换算；`review\` 下有阶段 1/1b/1c 结果。未合入主线 |

---

## 2. 不在 git 里的生产代码（重要）

### 2.1 盲分析流水线（当前正式版 v0.3.4）
- 本机：**`E:\CodeXFiles\fuzzy sphere计算优化\analysis\blind_pd_pipeline`**（**未纳入 git**，只靠 `CODE_MANIFEST_v0.x.x.sha256` 记录代码身份；改动前先备份/对照 manifest）。
- `VERSION` = 0.3.4；包 `blindpd\`（run.py、kk.py、ope.py、stageb.py、unblind.py…）；配置 `config\blind_v5.json`；工具 `tools\`（make_tables_v2.py、compare_v033_v034.py）；结果 `results\blind_v0.3.4_20261023\`、`_repro\`、`_compare\`、`_unblind\`、`_tables\blind_v0.3.4_results.xlsx`；说明 `docs\CHANGES_v0.3.4.md`、`results\INDEX.md`。
- 运行：Cowork VM 的 device_bash **前台**（Python 3.10.12 / numpy 2.2.6 / pandas 2.3.3），单次约 144 s；本机 WSL 不能用。
- 已知小问题：`blindpd/run.py:108` 非稳定排序（只影响诊断列）。

### 2.2 XY（缺失通道补算）代码
- 本机：`E:\CodeXFiles\fuzzy sphere计算优化\analysis\xy_missing_submit_20261017\code\`（`xy_full_sources.jl`、`xy_half_extend.jl`、`submit_stageA/B.py`、`verify_*.py`）；发布 `analysis\xy_ope_final_20261017\`。
- 集群：`/nfs/work/researcher/Tcc_XY_Missing_20261017/code`（fullQ `xy_full_sources.jl` 7d131f7d；Stage B `xy_half_extend.jl` 53d551e2；`xy_half_resume.jl` 3729d7ad）；原始窗口补算 `rawtarget_20261022/code/xy_half_rawtarget.jl`（e425fea1，v2 5b25091a）——rawtarget 代码**只在集群**，输入快照在本机 `analysis\blind_pd_pipeline\inputs\stageB_rawtarget_20261023\`。

### 2.3 N12 KK helper（集群脚本，依赖 code_v027）
- `/nfs/work/researcher/Tcc_v0.0.1_20261011/review/kkhelper_20261021/kk_edges_helper.jl`（da30ce4e）、`kk_ext_helper.jl`（2748ae6f）、`kk_ext_helper_v2.jl`（88f2171c）。本机副本：`C:\Users\researcher\.codex\worktrees\_tcc_bridge\upload\kk_ext_helper_v2.jl`。

### 2.4 中转目录里的代码包
`C:\Users\researcher\.codex\worktrees\_tcc_bridge\upload\`：历次上传的 Tcc 包（`tcc_code_v0111…v0116.tgz`、`tcc_v0117*.tgz`、`tcc_v020.tgz`）、`ope_ext\`（ope3 冻结副本）、`dqcp_dmrg_v010\`、`dqcp_v020\`、`O5cc_v007_*`、`O5cc_v0011_*`、`t4b\` 等。只作传输用，权威版本以 git 分支/集群部署为准。本机测试用的解压副本在 `…\_tcc_bridge\work\code\<版本>\`。

---

## 3. 其他项目线（git 分支 + 工作树）

### 3.1 DMRG（dqcp_dmrg）
| 版本 | 位置 | 说明 |
|---|---|---|
| v0.1.0（最新已提交） | 分支 `dqcp_dmrg_v0.1.0`，commit 4845309；工作树 `E:\CodeXFiles\fuzzy sphere计算优化\.agent-worktrees\dqcp_dmrg_v0.1.0`（代码在 `dqcp_dmrg\v0.1.0\`） | block2 SU(2)+Lz DMRG，OPE 用 Tcc ope3 约定（10 个通道）。记录 `dqcp_dmrg\v0.1.0\docs\v010_build_record_zh.md`；项目文档 `dqcp_dmrg_v010_block2_build_20261016.md` |
| v0.0.1 / v0.0.2 / v0.1.0 副本 | 本机 `E:\CodeXFiles\fuzzy sphere计算优化\dqcp_dmrg\`（未纳入 git；v0.0.x 是 ITensor 版，已放弃） | `dqcp_dmrg_v0.1.0_src.tar.gz`、`depot\` |
| v0.2.0 | 集群 `/nfs/work/researcher/dqcp_dmrg/v0.2.0`（本机只有上传包 `_tcc_bridge\upload\dqcp_v020\`，未见 git 分支） | 10-23 有作业 5312–5320 在跑（handoff） |
集群 v0.1.0：`/nfs/work/researcher/dqcp_dmrg/v0.1.0`，venv `/nfs/work/researcher/dqcp_dmrg/venv_block2`。

### 3.2 O(5) 矢量模型（另一个物理模型，另有会话负责）
| 分支 | commit | 本机工作树 |
|---|---|---|
| `o5cc_v0.0.11`（最新） | e0ebaec | `E:\CodeXFiles\fuzzy sphere计算优化\.agent-worktrees\o5cc_v0.0.11` |
| `o5cc_v0.0.10` | db60ee2 | `…\.agent-worktrees\o5cc_v0.0.10` |
| `o5cc_v0.0.9` | a245812 | `…\.agent-worktrees\o5cc_v0.0.9` |
| `o5cc_v0.0.1`（承载 0.0.1–0.0.8，标签 o5cc_v0.0.1–0.0.8） | 84f0837 | `…\.agent-worktrees\o5cc_v0.0.1`（与标签同名，git 里要写 `heads/o5cc_v0.0.1`） |
| `o5_v0.0.7`（o5 主线最新） | 87d9e2e | `C:\Users\researcher\.codex\worktrees\o5-direct-basis\fuzzy sphere计算优化` |
| `o5_v0.0.1`–`o5_v0.0.6` | 6ebe36d…a91c323 | 无工作树；主仓库根下有同名目录 `o5_v0.0.x\`（快照） |
项目文档：`o5cc_v001_results`、`o5cc_v002_v008_results`、`o5cc_v009_v011_results`、`o5_tcc_migration_study_20261012.md`。

### 3.3 Zhou 旧路线（Tcc 之前的 SO(5) DQCP 代码，只读参照）
| 分支 | commit | 本机工作树 | 说明 |
|---|---|---|---|
| `Zhou_v0.0.1` | 5c4ee8f | 主仓库根 `E:\CodeXFiles\fuzzy sphere计算优化`（当前检出） | 原始 N10 论文耦合作业 |
| `Zhou_v0.0.2` | bb7670b | `…\.agent-worktrees\Zhou_v0.0.2` | |
| `Zhou_v0.0.3`（标签 `Zhou_v0.0.3-freeze`） | 5415431 | `…\.agent-worktrees\Zhou_v0.0.3` | 偶数 N C2 相位修正的冻结基线；Tcc N11 基底来自它的集群检查点 |
| `zhou_v0.0.4` | d5ca16c | 无（主仓库根有 `zhou_v0.0.4\` 目录） | |
| `codex/zhou-v0.0.5` | 645864c | `C:\Users\researcher\.codex\worktrees\zhou-v004\fuzzy sphere计算优化` | Zhou 最新生产（N12 k40 谱，作业 3285） |
| `codex/zhou-n11-cpu-opt` | 8bc8af3 | `C:\Users\researcher\.codex\worktrees\n11-complete-kk-ope\fuzzy sphere计算优化` | N11 CPU 优化 + 完整 KK/OPE 验证（3270 参考） |
| `codex/n11-complete-kk-ope` | 3d594c8 | 无 | |
| `ZhouSegMem_v0.0.1` / `ZhouStageCap_v0.0.1` | fedbb9d / 429b74b | `…\.agent-worktrees\ZhouSegMem_v0.0.1`、`…\ZhouStageCap_v0.0.1` | |
| `codex/zhou-*`（seg-cache、terms-mapreduce、n10-resume、g-scan、kk-pilot-audit、kk-backend、l3、n10-epyc、n11-start、n11-epyc、n11-full-density-atlas） | 见 `git branch -v` | `…\.agent-worktrees\` 下 ZhouSegCache_v0.0.1、ZhouTermsMapReduce、ZhouN10Resume_v0.0.1、ZhouGScan_v0.0.1、ZhouKKAudit、ZhouKKBackend、ZhouL3_v0.0.1、ZhouN10EPYC_v0.0.1、ZhouN11Start_v0.0.1、ZhouN11EPYC_v0.0.1、ZhouN11FullDensityAtlas_v0.0.1 | 9 月下旬的单项实验 |
| OPE 系列 `codex/n10-ope-all-channels`、`codex/n10-singlet-insertion`、`codex/n11-singlet-insertion`、`codex/n11-phi-ope`、`codex/zhou-n10-tensor-ope`、`codex/zhou-n11-tensor-ope` | b137ee3、082eb3d、b4e3556、c469f4b、734e429、d7fb142 | `C:\Users\researcher\.codex\worktrees\` 下 `n10-ope`、`n10-singlet-ope`、`n11-singlet-ope`、`n11-phi-ope`、`zhou-tensor-ope`、`zhou-n11-tensor-ope`（各自内含 `fuzzy sphere计算优化\`） | ope3 的张量插入（Q_G）即移植自 tensor-ope |
| 资源/外推/报告 `codex/n11-phase-memory`、`codex/n12-resource-preflight`、`codex/n12-original-capacity-audit`、`codex/zhou-v003-report`、`codex/so5-spectrum-extrapolation-20260925`、`codex/ope-extrapolation-20260925` | ec4b55a、97ffe09、77ab8c2、2778579、aca1e06、6ce7cf6 | `C:\…\worktrees\n11-phase-memory`、`n12-resource-preflight`、`n12-original-capacity-audit`、`zhou-v003-report`；`E:\…\.agent-worktrees\So5SpectrumExtrapolation_20260925`、`ope-extrapolation-20260925` | |
| `C:\…\worktrees\zhou-g-scan`、`zhou-n10-resume` | 5c4ee8f（detached） | — | 空壳，无独立分支 |
全面审阅：项目文档 `zhou_branch_review_20261010.md`；10-10 的分支-路径清单 `E:\CodeXFiles\fuzzy sphere计算优化\analysis\project_branch_locations_20261010.txt`。

### 3.4 更早的原型
`SO5Fock_v0.0.1`（64c02a0，工作树 `…\.agent-worktrees\SO5Fock_v0.0.1`，直接 SO(5) 单态 Fock 构造，小 N 对照）；`codex/fuzzy-sphere-physics-core` / `ising_v0.0.1` / `ising_v0.0.2`（同为 86a32c1，无工作树）。主仓库根下的 `alpha_*`、`beta_v0.3.*`、`gamma_v0.0.1`、`zw_v0.0.*`、`xnode_v0.0.*`、`o5_v0.0.*` 等目录是 9 月的未纳入 git 的快照/实验，与当前生产无关。

---

## 4. 注意事项

1. **工作树登记路径混乱**：`git worktree list` 把几乎所有工作树显示为 `prunable`，因为 `.git\worktrees\*\gitdir` 里混用了 `E:/…`、`C:/…`、`/mnt/e/…`、`/sessions/…`（Cowork VM）几种写法，在任一环境下都有一部分找不到。目录本身都在。**不要运行 `git worktree prune`**（会删掉登记）。需要在 Windows 上用 git 时，先在主仓库运行 `git worktree repair <各工作树路径>`。
2. 仓库没有 remote；Cowork VM 里做 git 写操作会留下 `.lock`/`tmp_pack_*`（VM 无删除权限），按惯例移到 `.git\stale-<时间戳>\`。
3. 不要在主仓库根（`Zhou_v0.0.1` 检出）上改 Tcc；Tcc 的改动在 `.agent-worktrees\Tcc_v021` 上做，新版本打 `Tcc_v0.2.8` 起的标签，再打包上传集群 `code_v028`（附 `COMMIT` 和 `tools/canonical_hash.py tree` 哈希）。
4. 盲分析与 rawtarget/XY 代码不在 git：修改前对照 manifest 的 sha256，改完写新的 manifest。
5. 物理/作业约定（不轮询作业、盲分析边界、删前先备份 NAS 等）见 `claude/handoff_20261023b.md` §0。
