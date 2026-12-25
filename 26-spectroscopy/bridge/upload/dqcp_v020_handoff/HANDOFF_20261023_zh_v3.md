# dqcp_dmrg 移交文档（2026-10-23）

目标（用户原话）：“我还是希望使用 DMRG 来计算更大 N 的低阶谱结果和对应 OPE 系数。”
模型：4 味 SO(5) DQCP fuzzy sphere。要求小 N 与 Tcc（ED）结果对齐，再推到更大 N。

## 1 当前结论

- **v0.1.0**（block2，U(1)×对角 SU(2)×U(1)_Lz）：
  - N4–N8 的谱与 Tcc 对齐；
  - 实现了 OPE 的全部十个 Tcc ope3 命名通道；
  - N6 与 Tcc 一致到 ≤3e-6，N8 一致到 ≤5e-4；
  - 投影目标非常慢：N8 的 S 要 55 min，N10 的 S 要几个小时。
- **v0.2.0**（新方案）：把 SU(2)_A×SU(2)_B 同时作为非阿贝尔量子数。
  - 在 N4（与 ED 差 ≤3e-11）、N6、N8 上全部验证通过；
  - N8 精度更高，投影目标快 25–57 倍，其他目标快 2.6–6.5 倍；
  - N8 OPE 误差：Γ²/Q_G ≤1.5e-6，O_S ≤6.4e-5；v0.1.0 分别是 3e-5 和 5e-4；
  - N10（M=6000）：
    - OPE：Γ²/Q_G ≤1.1e-4，O_S ≤1.5e-3，都比 v0.1.0 好 2–5 倍；
    - 真空能量误差 3.8e-5，用时 517 s。
  - N12：只有 vacuum（M=6000，误差 1.25e-3）和 stress 完成；phi00、S、V、T14、current 都 OOM。
- **新瓶颈是内存**：作业在新一档开始的 Sweep 0（双站点 Davidson）被 OOM 杀掉。对策（`dav_max_size`、`lowmem_noise`、`reinject_rand_dim`）已写进代码，10-23 22:45 同步到集群，但还没有在大 N 上测过，见第 5 节。
- **ED 与 DMRG 的交叉点估计**：
  - 只算 OPE 需要的 (0,0) L0/L2 块时，ED 的块维数为：N12 1.1e7/5.3e7，N13 9.6e7/4.7e8，N14 8.9e8/4.4e9。
  - v0.1.0 估计要到 N≈14 才胜过 ED。v0.2.0 把耗时降了一个量级以上，交叉点应提前到 N≈12–13，但 N12 先得解决内存问题。

## 2 代码与数据位置

| 内容 | 位置 |
|---|---|
| 本地 git worktree（v0.1.0 分支） | `E:\CodeXFiles\fuzzy sphere计算优化\.agent-worktrees\dqcp_dmrg_v0.1.0`，代码在 `dqcp_dmrg/v0.1.0`。分支 `dqcp_dmrg_v0.1.0`，提交 24b3cba → a02d5c4 → 4845309（OPE） |
| 本地 git worktree（v0.2.0 分支） | `E:\CodeXFiles\fuzzy sphere计算优化\.agent-worktrees\dqcp_dmrg_v0.2.0`，代码在 `dqcp_dmrg/v0.2.0`。分支 `dqcp_dmrg_v0.2.0`，提交 e12b7f2（本次移交新建，基于 4845309） |
| 本地源码包备份 | `E:\CodeXFiles\fuzzy sphere计算优化\dqcp_dmrg\v0.2.0_handoff_20261023\`（源码 tar + 本文档） |
| 集群代码 | `/nfs/work/researcher/dqcp_dmrg/v0.1.0`、`/nfs/work/researcher/dqcp_dmrg/v0.2.0`（10-23 22:45 已与 e12b7f2 同步，configs 保留集群版本） |
| 集群 venv | `/nfs/work/researcher/dqcp_dmrg/venv_block2`（python3.9，block2 0.5.4，离线 wheelhouse 在 `wheels_cp39`） |
| 集群结果 | `v0.2.0/results/{N8_ab,N10_ab,N12_ab}`、`v0.1.0/results/{N8_gstar,N10_gstar}`。每个目标一个子目录，内有 `results.json` 和 `mps_final/`；OPE 结果在 `ope/ope.json` |
| 结果快照（不含 MPS） | 集群 `/nfs/work/researcher/dqcp_dmrg/results_handoff_20261023.tar.gz`；git 分支里的 `results_cluster/` |
| Tcc 算符导出 | 集群 `/nfs/work/researcher/dqcp_dmrg/ops_export`（N4–N12），已复制到各版本的 `ops/` |
| 导出脚本 | `export_qg.jl`（Q_G）、`export_ope2.jl`（singlet r0/r2、gamma2 r0/r2），用 `source /nfs/work/researcher/Tcc_v0.0.1_20261011/env.sh; $JULIA --project=$TCC_PROJECT ...` 运行 |
| Tcc 参考值 | `references/tcc_ope3_N{6,8,10,11}_named.csv`（ope3 十个通道）、`references/tcc_spectrum_gstar.toml`（N8/N10/N12 谱和 g*） |

**集群访问方式。** 通过本地 relay 中转：

- 启动：`E:\CodeXFiles\fuzzy sphere计算优化\_tcc_relay2_start.cmd`。
- 中转目录：`C:\Users\researcher\.codex\worktrees\_tcc_bridge`。
- 任务文件：`inbox/*.sh` 在集群上执行（命令要加 `< /dev/null`），`*.wsl` 在本地 WSL 执行，`*.up` 上传（每行“本地相对 upload/ 路径⇥远端路径”），`*.down` 下载（每行“远端路径⇥本地相对 download/ 路径”）。
- 结果写到 `outbox/<name>.{out,err,rc}`。

**踩过的坑。**

- 往 bridge 里写同名文件时，`device_commit_files` 可能复用缓存，导致远端拿到旧内容。每次用新文件名。
- heredoc 后面再加 `< /dev/null`，会覆盖掉 heredoc 的输入。
- 提交作业一律加 `--exclude=example-node-384-[0-4],xeon8488c-1536-0`（这些节点留给 Tcc），可用的节点是 epyc7j13-256-[0-2]（每台 256 核、253 GB）。
- 不要在 `--dependency` 之外的额外参数里再写 `--dependency`。
- scratch 必须放节点本地 /tmp；NFS 慢 12 倍。

## 3 代码结构（v0.2.0，`fsdmrg/`）

- `model.py`：与 FuzzifiED 一致的四味算符 H、L²、C2(Sp4)、S_A²/S_B²，以及 `Op` 类型。轨道编号 o = 4m + f。
- `spinfree.py` + `block2_ham.py`：v0.1.0 方案。
  - 映射：p = 2m + seg，A=(1,3)，B=(2,4)；spin ↑={1,2}，↓={3,4}。
  - 用 block2 自定义 Hamiltonian，组 ("U1Fermi","SU2","SU2","U1")，Lz 通过钩子作为可加量子数。
- **`ab.py`：v0.2.0 方案**。
  - 组 ("U1Fermi","SU2","SU2","SU2","SU2","U1")；A 站点用算符字母 C/D，B 站点用 c/d。
  - `build_mpo(d, op)`：把任意四味正规序算符逐项按站点稳定排序，写成右嵌套耦合树，节点带标签 [2jA,2jB]，系数为 CG_A·CG_B，然后做最小二乘投影。残差就是对称性检查。
  - 不用 block2 的 `adjust_order`，因为它遇到多 SU2 标签会段错误。
- `targets.py`：`TARGETS` 给 v0.1.0 用，`TARGETS_AB` 给 v0.2.0 用（V=(½,½)，T14=(1,1)，current=(1,0) Lz=1，其余都在 (0,0)）。
- `run.py`：`python -m fsdmrg.run CONFIG TARGET`，每个进程算一个目标。
  - 配置 `scheme="su2xsu2"` 选 v0.2.0 方案。
  - 键维数分档上升，每档之间重新注入随机分量，保证量子数扇区不丢。
  - 投影态每次都从 `<out>/<t>/mps_final` 重新导入。
  - 可选配置：`final_sweeps`、`twosite_to_onesite`、`dav_max_size`、`lowmem_noise`、`reinject_rand_dim`、`lambda_*`、`proj_weight`。
- `ope.py`：`python -m fsdmrg.ope CONFIG [OPS_DIR] [REF_CSV]`，在 (0,0) Lz=0 扇区计算 24 个矩阵元，得到十个通道。
- `ope_defs.py`：OPE 约定，与 Tcc ope3.jl 逐行对应，包括冻结的 N11 O_S 标定。
- `opio.py`：读入导出的 Terms 文件。
- 测试：
  - `tests/ope_ed_check.py`：ED 与 Tcc 的十个通道，N6 上差 ≤3e-13。
  - `tests/test_ab_small.py`：N4 上 v0.2.0 方案与 ED 比较。
  - `tests/schmidt_symmetry_gain.py`：用 Schmidt 谱估计多重态数的节省。
- 集群脚本：
  - `scripts/submit_all.sh CONFIG CPUS MEM MEM1 --exclude=...`：提交整条作业链，环境变量 `OPE_MEM`、`OPE_CPUS` 控制 OPE 作业的资源。
  - `scripts/compare_tcc.py RESULTS_DIR N`：与 Tcc 谱对照。
  - `/nfs/work/researcher/dqcp_dmrg/st.sh <结果目录名>`：查看作业状态。
- 配置文件：`configs/N8_ab_cluster.toml`、`N10_ab_cluster.toml`、`N12_ab_cluster.toml`（集群上的 N10 版本为 stack_mem_gb=100）；v0.1.0 用的是 `N8_gstar_cluster.toml`、`N10_gstar_cluster.toml`。
- 文档：`docs/v010_build_record_zh.md`（v0.1.0 全过程，含 OPE 第 4.8 节）、`docs/v020_build_record_zh.md`（v0.2.0）。

## 4 物理约定要点

- OPE 的五个态都在 (s_A,s_B)=(0,0)、L=0 扇区：vacuum、S（第二个 C2=0 态）、φ(C2=2)、T(C2=5)，以及 stress 的 Lz=0 分量 stress00。
- 符号锚点：⟨φ|n0|0⟩>0，⟨φ|n0|S⟩>0，Z_T=⟨T|Q_G|0⟩>0。
- O_S = β_d B_d + β_p B_p，β 由 ⟨stress|O_S^(2)|0⟩=0 和 ⟨S|O_S|0⟩=±1 两个条件确定。
- O_S 路线的通道要算 (⟨X|O_S|X⟩ − ⟨0|O_S|0⟩)，是两个约 70–86 的数相减，对态的精度最敏感。
- 耦合常数用 Tcc 调好的值：
  - g(6) = 0.8614354464649371
  - g(8) = 0.8903705662882018
  - g(10) = 0.9437
  - g(12) = 1.0092383457693275
- S、phi00、T00 不需要 L² 惩罚。原因不是 MPO 变大（加不加惩罚，MPO 键维数都不变），而是惩罚项让收敛变慢。

## 5 下一步（按优先级）

1. **用低内存选项重交。** 低内存版 `run.py` 已于 10-23 22:45 同步到集群的 `v0.2.0/fsdmrg`；集群上的 N10/N12 配置里还没有这两项，需要先追加 `dav_max_size = 16`、`lowmem_noise = true`（本地 configs 已追加）。接下来：
   - N10 的 V、T14、current 用 `dav_max_size=16`、`lowmem_noise=true`、150 GB 重交；
   - N12 先只算 OPE 需要的 vacuum、S、phi00、T00、stress00，每个作业给整节点内存，threads 用 128，键维数阶梯可以试 [1000,2000,4000,6000,8000]。
2. **加快 N12 投影目标的收敛。** S 到 M=4500 就用了 6.3 h。可以考虑：
   - 用更好的初态，比如从较小 M 的结果，或从 N10 的态出发；
   - 减少中间档的扫描次数，只在最后一档多扫（`final_sweeps`）；
   - stress00 收敛最慢，可以考虑直接从 Lz=2 的 stress 降 Lz 得到 Lz=0 分量（需要 L⁻ 的 MPO），代替现在的投影法。
3. **N10、N12 的 OPE 外推。** 与 Tcc N10/N11 对照之后，给出 N12 的 DMRG 预测值。Tcc 的 N12 ope3 作业 5227 还在等 3888 完成，届时可以直接比较。
4. **v0.1.0 收尾。** v0.1.0 的 N10 ope 最终结果（作业 5270）已经出来，Γ² 通道差 ≤4.3e-4，O_S 通道差 ≤1.8e-3，还没有写进 `v010_build_record_zh.md` 4.8.3 节的占位处。
5. **可选。** 单站点 DMRG + CBE；用 MPI 跨 NUMA 分 rank；完整 Sp(4) 对称性（需要 QSpace）。

## 6 关键数值备查

**N8**，v0.2.0，M=3000，与 Tcc 谱的能量差：

| 目标 | 差 |
|---|---|
| vacuum | 9.2e-7 |
| phi00 | 5.6e-7 |
| T00 | 8.0e-7 |
| S | 1.3e-5 |
| stress00 | 2.8e-5 |
| V | 1.3e-5 |
| T14 | 7.8e-6 |
| current | 9.6e-6 |
| stress | 6.0e-6 |

**N10**，v0.2.0 OPE（M=6000）与 Tcc 的差：

| 通道 | 差 |
|---|---|
| φφS_Γ² | 1.6e-5 |
| φφT14 | 2.2e-5 |
| TTT | 9.5e-5 |
| STT_tensor | 3.3e-5 |
| φφS_Os | 2.7e-4 |
| SSS | 9.9e-4 |
| STT_singlet | 6.6e-4 |
| stress_S_stress | 1.5e-3 |
| φφstress | 2.6e-5 |

**Tcc 谱参考值**（N12，g=1.00924）：

| 态 | E |
|---|---|
| vacuum | 14.249922893 |
| φ | 15.177001810 |
| T | 16.559325843 |
| J | 17.393037595 |
| S | 18.675178038 |
| stress | 18.964588654 |

## 7 当前作业状态（10-23 22:41）

集群上已经没有 fs_* 作业在运行或排队。所有结果都在第 2 节列出的位置。
