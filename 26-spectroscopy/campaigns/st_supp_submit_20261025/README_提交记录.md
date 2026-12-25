# S/T 补算：runner 与提交准备（2026-10-25 晚）

> **2026-10-25 22:00 更新：本文以下 S/T/J 版（st_runner.jl / st_supp_N5_10.sbatch）已被合并清单版取代，从未提交。** 现行版本见文末的 “合并清单 v2：stfig5”。

依据：`DQCP_vstmixing/ST_point_plan_20261025/05_main_N5_N10_compute_96_points.csv`，去掉 N5_g0p5 后为 95 点。N5_g0p5 已有能量，来自 j5_v0115 的 regress_N5，见 `fuzzy sphere计算优化/analysis/st_supplement_precheck_20261025.md`。

**状态：尚未提交**，sbatch 等用户审阅。

## 文件
- `st_runner.jl`（sha256 e8c7da5e…）：由 fig3_m2_runner_v3 扩展而来，集群副本在 `review/st_supp_20261025/`。
  - 块 A 为 (0,0) L0、X=+1，取 E0、S（下一个 C2=0 且 P_phys=+）、T（最低的 C2=5 且 P_phys=+）。
  - 块 B 为 (0,1) L1，取 J（最低的 C2=3 且 P_phys=+）。
  - 两个块的窗口内每个态都算物理宇称：P_phys = P_seg·P_seg(vac)·(−1)^L。
  - 窗口逐步扩大（块 A 取 16/32/64/128 个态，块 B 取 8/16/32/64 个），直到满足：目标态都找到；目标及其下方的所有态 C2 已分辨、宇称纯；目标所在的简并簇完整；求解器在该范围内收敛。
  - 另外记录同 C2 但不限宇称的最低态，用来发现宇称跳过的情况。
  - 输出：每点 `result.ckpt`（E0/S/T/J 向量、两个窗口及其 E/C2/残差/P）、`results.csv`、`run.toml`。已存在的点自动跳过。
- `st_supp_N5_10.sbatch`（sha256 5cf54419…）：一个作业依次跑 N=5、7、8、9、10，16 CPU、32G、2 h，输出到 `results/st_supp_20261025/N*`。
- `glists.json`：每个 N 的 g 列表，格式为“十进制=十六进制”。已核对两种写法得到的 float 完全相同，并与 sbatch 中的列表逐项一致。
- `regress/`：回归测试的 results.csv。

## 回归（登录节点，4–8 线程）
| 点 | 对照 | 最大能量差 | 备注 |
|---|---|---|---|
| N5 g=0.5 | j5_v0115 regress_N5 的 tune 检查点 | 3.6e-15 | 块 A 基底指纹与 Fig3 相同（bc0b0f1e） |
| N5、7、8、9 g=0.9 | cov_v0114 的 tune 检查点（existing_tuning_windows_g090.json） | 7.8e-14 | |
| N10 g=0.9 | Fig3 的 E0 | 2.3e-14 | |

- 所有点都是 status=ok。S、T、J 的物理宇称都是 +，宇称残差 ≤4e-14，H 残差 ≤1e-13，没有简并目标。
- 不限宇称的最低态序号与选中态相同（S 为 3、T 为 2、J 为 1），说明在这些点上没有因宇称而跳过的态，旧 X+ 窗口排序给出的 S/T 与按物理宇称选出的一致。
- N≥7 的基底指纹与 Fig3 部分批次不同。这是新建基底时多重态规范随构建方式变化造成的，Fig3 自己的两批之间也是这样，能量不受影响。
- 实测耗时：N5–9 每个 N 约 30 s，主要是 Julia 启动。N10 的 setup 约 30 s；每点块 A 约 8 s、块 B 约 21 s（8 线程），峰值 3 GiB。由此估计整个作业约 15–25 min。
- g=3、10 的强配对点没有回归参考；如果 128 个态以内找不到 S 或 T，该点记 `ST_POINT_FAIL`，作业继续算下一个点。

## 合并清单 v2：stfig5（2026-10-25 22:00，**尚未提交**）
依据 `DQCP_vstmixing/merged_compute_plan_20261025_v2/03_MAIN_reduced_sector_requests.csv`：100 个点，425 次分区求解；其中 95 点有 S/T。

- `stfig5_runner.jl`（sha256 95958eae…）：在 st_runner 的基础上扩成逐点分区表驱动，每个 N 的构造只做一次，并且只建这个 N 用得到的块。
  - 分区代码：A=(0,0) L0 X+，取 E0/S/T；A0=只取 E0；B=(0,1) L1，取 J；BC=B 加 curlJ（C2=3，P=−1）；L1m=(0,0) L1 X−，取 ∂φ（C2=2，P=−1）；L2p=(0,0) L2 X+，取 stress（C2=0，P=+1）；L2m=(0,0) L2 X−，取 ∂²φ（C2=2，P=−1）。L2p 和 L2m 共用一次 L2 构造，分别求谱。
  - 每个点先求 A 或 A0，得到这个 g 下真空的 P_seg，再给所有分区定物理宇称。只补 X− 分区的 5 个点（N5 g=0.5；N5/7/8/9 g=0.9）用 A0 求一次 E0 作为辅助参考，不作为新目标；CSV 中的 `E0_role` 记为 auxiliary_vacuum_reference。
  - 每个目标取对应 (C2, P_phys) 的最低态，并另外记录同 C2 不限宇称的最低态。不判定 primary 或后裔身份。窗口门槛与 st_runner 相同。
- `stfig5_plan_main_v2.tsv`（sha256 6f476eaa…）：从 v2 生成，已核对 100 点、425 次求解，以及每次求解的 g 十六进制与十进制一致。分区分布：A 95、B 20、BC 75、L1m 80、L2p 75、L2m 80，另有 A0 5。
- `stfig5_N5_10.sbatch`（sha256 b4b04875…）：一个作业依次跑 N5、7、8、9、10，16 CPU、32G、3 h，输出到 `results/stfig5_20261025/N*`（目前不存在）。
- 回归（`regress_stfig5/`，`regress_plan*.tsv`）：
  - N5 g=0.5/0.9、N7/8/9 g=0.9 跑全套分区：E0/S/T/J/curlJ/stress 与 v2 复用台账（调参检查点）和 Fig3 E0 的最大差为 1e-13。物理宇称选出的 curlJ 正是台账里“第二个 C2=3”的候选，stress 与调参 stress 窗口一致。
  - 用 Fig3 的 E_φ 算合理性（g=0.9，N5→N10）：Δ∂φ−Δφ 在 1.08–1.10，Δ∂²φ−Δφ 在 1.87–2.05，Δstress 在 2.98–3.01，ΔcurlJ 在 3.02–3.06。
  - N5 g=2（全套）、g=10（A+B）都能正常覆盖。A0 路径（N5 g=0.5）与全套结果一致。
  - 所有目标的 H 残差 ≤3e-13，宇称残差 ≤3e-13，没有简并目标。
- 耗时实测：N10 全套分区每点约 116 s（8 线程），峰值 3.5 GiB；N9 每点约 30 s；N5–8 每点不到 15 s。估计整个作业 30–50 min。

## 并行方案 v2：runner v2 与探针 / 正式 sbatch（2026-10-25 22:50，**尚未提交**）
- `stfig5_runner_v2.jl`（sha256 e4e9da68…）：在 v1 的基础上增加：
  - 一个作业可依次处理多张“分区表 = 输出根”；
  - `STF_SEGCKPT` 指定段检查点时，载入并做 SHA 校验；
  - `STF_CLAIM` 指定领取目录时启用共享队列，领取方式是在 NFS 上原子地 mkdir；
  - `STF_TAG` 用于结果文件命名，生成 results_<tag>.csv 和 run_<tag>.toml；
  - 没有 B 分区时释放 s=1 段空间；
  - 结果中 basis_sha 改为固定 4 列，另加 segment_source、host、tag、maxrss。物理定义、目标、门槛和随机种子都与 v1 相同。
- 分区表：`stfig5_plan_main_v2.tsv`（425）、`stfig5_plan_opt_N11_v2.tsv`（84，sha 1e254345…）、`stfig5_plan_opt_N12_B_v2.tsv`（40，sha de595cf1…）、`stfig5_plan_opt_N12_L_v2.tsv`（48，sha c0683106…）。合计 **597 次求解**，另有 22 次 A0 辅助求解。
- 回归（登录节点）：
  - (a) N5 载入 j5 的段检查点：4 个点的能量与新建基底完全相同，基底指纹也相同。
  - (b) 两个进程同时按 N12-B/N12-L 结构的 N5 表领取：共算 36 个点（25+11），恰好覆盖 20+16 个点，没有重复，也没有失败。能量与 rf5 回归的最大差为 3.6e-14，B 组与 L 组的 E0 完全一致（`regress_v2_queue/`）。
- sbatch：
  - `stf_probe.sbatch`（探针，每台 epyc 交两个）：测两种 srun 绑定写法，报告 CPU 列表和 NUMA 节点，并实际写入 2 GiB 内存、统计页面落在哪个节点。
  - `stf_N12L.sbatch`：E1a、E1b、E3a 共用。
  - `stf_E3b.sbatch`：第一阶段主清单与 N11 并行，第二阶段转入 N12-L。
  - `stf_N12X.sbatch`：X0、X1 共用，先 B 后 L。
  - `numa_guard.sh`：NUMA 守卫与报告。
  - `submit_commands.sh`：按顺序列出的提交命令，不会自动执行。
- 未验证项：
  - 登录节点只有一个 NUMA 节点，守卫“跨节点即退出”的分支只能靠探针在 epyc 上验证；
  - srun 用 `-c128 --cpu-bind=cores` 时，作业步拿到的是 128 个物理核还是 64 核×2 个超线程，也要看探针结果。如果只拿到一半，就改用探针里的第二种写法（`--hint=nomultithread`），E3b 第一阶段的两个作业步同样处理。

## 绑定探针结果（作业 5573–5576，2026-10-25 22:43–22:45，均正常结束）
| 探针 | 节点 | 作业分到的 CPU | NUMA 节点 | 写法 (i) `-c128 --cpu-bind=cores` | 写法 (ii) `-c128 --hint=nomultithread` | 2 GiB 内存落在本地节点的页面比例 |
|---|---|---|---|---|---|---|
| 5573 | epyc-1 | 0-127, 256-383 | 0 | 128 核含超线程，共 256 个硬件线程 | 0-127，每核一个线程 | 99.95%（bind:0） |
| 5574 | epyc-1 | 128-255, 384-511 | 1 | 同上 | 128-255 | 99.83%（bind:1） |
| 5575 | epyc-3 | 0-127, 256-383 | 0 | 同上 | 0-127 | 100%（bind:0） |
| 5576 | epyc-3 | 128-255, 384-511 | 1 | 同上 | 128-255 | 99.78%（bind:1） |
- block:block 分配有效：每个作业拿到一个完整的 socket，同一台节点上的两个作业落在不同的 socket 上，守卫检查全部通过。
- `--mem-bind=local` 有效：内存策略是 bind 到本地节点，写入的页面几乎全在本地。少量远端页面来自已经常驻在另一节点的共享库。cgroup 的 Mems_allowed 仍是 0-1，限制靠的是 mempolicy。
- 写法 (i) 没有把核数减半，但 Julia 的 128 个线程可能落到同一个物理核的两个超线程上。写法 (ii) 每个物理核只开一个硬件线程，128 个计算线程各占一个物理核，更合适。**正式 sbatch 已改用写法 (ii)**：stf_N12L.sbatch（sha dd1af7a9…）和 stf_E3b.sbatch 的 BIND（sha c2524677…）。
- 注意：bind 策略下，如果本地 NUMA 节点内存用尽，进程会直接 OOM，不会溢出到远端节点。175G 小于单节点的约 188 GB，但余量不大。
- 没有直接测到的一点：E3b 第一阶段两个 `--exact` 作业步（32 核和 96 核）同时运行时的核分配。

## 正式提交（2026-10-25 23:02，北京时间）
| 作业号 | 名称 | 节点 / 位置 | sbatch | 内容 |
|---|---|---|---|---|
| 5577 | stf_X0 | xeon8474c-512-0 整机 | stf_N12X.sbatch | N12-B 队列 → N12-L 队列 |
| 5578 | stf_X1 | xeon8474c-512-1 整机 | stf_N12X.sbatch | 同上 |
| 5579 | stf_E1a | example-node-384-1（先交，应在 socket0） | stf_N12L.sbatch | N12-L 队列 |
| 5580 | stf_E1b | example-node-384-1（应在 socket1） | stf_N12L.sbatch | N12-L 队列 |
| 5581 | stf_E3a | example-node-384-3（先交，应在 socket0） | stf_N12L.sbatch | N12-L 队列 |
| 5582 | stf_E3b | example-node-384-3（应在 socket1） | stf_E3b.sbatch | N5–10 主清单 ∥ N11 → N12-L 队列 |
- 23:03 的一次队列确认中，6 个作业都是 RUNNING（已运行 18–24 s，说明都通过了启动时的 NUMA 守卫）。之后按约定不轮询。
- 集群收据：`review/st_supp_20261025/SUBMIT_RECEIPT.txt`；日志：`review/st_supp_20261025/logs/<名称>-<作业号>.out`；输出：`results/stfig5_20261025/{N5,N7,N8,N9,N10,N11,N12_B,N12_L}`；领取目录：`results/stfig5_20261025/claims/round1`。
- 提交时的文件 sha：runner_v2 e4e9da68…，stf_N12L dd1af7a9…，stf_E3b c2524677…，stf_N12X afe17d46…，numa_guard b9950d94…；分区表 main 6f476eaa…，N11 1e254345…，N12_B de595cf1…，N12_L c0683106…。
- 完成标志：每个日志末尾为 `STF_JOB_DONE`；失败时为 `STF_JOB_FAIL` 或 `STF_POINT_FAIL`。
  - 估计主清单约 1 h、N11 约 3.5 h 完成；N12 约 11–13 h，最坏约 1 天。
  - 查进度时，先看每个作业第一个点的 `STF_POINT … maxrss_gib=`，检查耗时和内存是否与估计相符。
- 如果某个作业失败要重交：已完成的点有检查点，会自动跳过；被失败作业领取但没算完的点，要换一个新的领取目录（例如 round2）才能重新进入队列。

## 10-26 00:17 调整：排除 xeon8474c-512-0，重新安排 N12-B
- xeon8474c-512-0 于 10-25 23:57 意外重启，Slurm 标记为 DOWN（Node unexpectedly rebooted）。这台节点此前就报过 CATERR。X0（5577）已跑完约 50 min 的准备阶段，正在算 N12-B g=0.4，重启后被打回排队。
- 已执行：
  - `scancel 5577`，本次计算不再使用 xeon-0；
  - 确认 5577 不在队列、g=0.4 也没有检查点后，把它的领取标记移到 `claims/released/`。X1 算完 g=0.3 后会接着领 g=0.4。
- 00:08 的进展：
  - N5–10 主清单 100/100 已完成，全部 ok；
  - N11 已完成 5/20 点，全套点每个 12–14 min，峰值 43 GiB；
  - N12 准备阶段在 epyc 上约 44 min、xeon 上 37–50 min，比估计的 15 min 长得多；
  - 23:39 X1 开始算 B g=0.3；23:47 起 E1a、E1b、E3a 开始算 L g=0.5、0.6、0.7；
  - 常驻内存：epyc 上的 N12-L 进程约 57 GiB，X1 约 150 GiB。
- 新的安排：
  - X1 单独继续算 B 队列，每点约 1–1.5 h。在 L 队列结束前（约 10-26 11:00–13:00），预计能完成 8–11 个 B 点。
  - N12-L 不变：E1a、E1b、E3a，加上 N11 完成后转入的 E3b，共 4 条，约 11–13 h 完成。
  - **补位作业**：`stf_N12B_epyc.sbatch`（sha 见下），每台 epyc 一个：
    - EB1 在 epyc-1 上，依赖 `afterany:5579:5580`；EB3 在 epyc-3 上，依赖 `afterany:5581:5582`。
    - 两个 L 作业都结束后才启动；独占整机、全部内存；128 线程跑在 socket0，每核一个线程；内存优先用本地，不够时允许用另一 socket 的内存，避免 OOM。
    - 只建 A 和 B 两个块，与 X1 一起领 B 队列中剩下的点。
  - 预计：每个补位作业先要约 40 min 准备，之后每点约 0.7–1 h。剩下的约 9–12 个 B 点由 3 路分担，约 3–4 h。**N12 全部完成预计在 10-26 16:00–18:00**；如果只靠 X1，要到 10-26 晚上甚至 10-27。
- 补位作业每台节点只用一个 socket 的核：B 点内存约 130–180 GB，放在单 socket 的 175G 里绑本地有 OOM 风险。如果 X1 的实测显示 B 点不到约 150 GB，可以改成每个 socket 一个、严格绑本地的 B 作业，吞吐翻倍。
- **10-26 00:20 已提交补位作业**：5583 stf_EB1（example-node-384-1，afterany:5579:5580）和 5584 stf_EB3（example-node-384-3，afterany:5581:5582）。一次队列确认显示两者都是 PENDING (Dependency)。原有的 5578–5582 仍在运行。收据已追加到 `SUBMIT_RECEIPT.txt`。
- 10-26 20:00 更新：**stfig5 全部完成**（作业 5578–5584 在 10-26 18:31 前全部 STF_JOB_DONE）。N5–10 共 100 点、N11 20 点、N12-B 20 点、N12-L 16 点，结果 156 行全部 ok，没有失败点和简并目标；N12 两组的 E0 最大差 8.9e-14。实测 N12-B 每点：xeon 约 1.8–2.7 h，epyc 约 1.1 h；只建 A、B 块时峰值约 182 GiB。下一步是待办 T05：合并、拼接已有能量、算 Δ，再另做物理宇称和态身份验收。
