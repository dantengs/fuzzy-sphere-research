# N12 半整数扇区低 L 正式 KK/OPE（2026-11-11）

- **目的：** 用 v2.0.0 窗口（5821 的 L0、L1，5824 的 L2 183 态）做正式 stageB：KK 源 L0–L1、target L0–L2，fullQ OPE 到 L1。结果进入与 N≤11 同法的半整数序列。
- **代码：** 不改，直接用 `Tcc_XY_Lean_20261028/code/xy_half_lean.jl`（v2.0.0，`lean.sha256` 校验）。冻结 Tcc v0.2.7（232da369）。
- **作业脚本：** `jobs/N12_half_lowL_kkope_xeon96.sbatch`，与原草案 `Tcc_XY_Lean_20261028/jobs/N12_half_lowL_kkope.sbatch` 相比只改了三处：
  1. 线程 128 → 96（Xeon 只有 96 个物理核）；
  2. 启动前核对 L2 payload 的 sha（0018b79d…）；
  3. verify_stageB 之后单独读出 L2 的 `independent_min_margin` 并打印（v2.0 从不打印，5824 的补空间检验是否收敛也没有记录），读失败不影响通过标记。
- **节点：** xeon8474c-512-1，`--mem=500G`，独占，时限 3 天（用户 11-11 确认）。
- **内存估计：** 峰值约 380–390 GB，最坏约 420 GB，出现在 L1→L2 这一步。组成：固定开销约 67 GB、L1 窗口 83.2 GB、L2 窗口 205.6 GB，加约 24 GB 的 image 缓冲。按 6436 实测（L2 为 81 态时峰值 264 GB）换算。
- **输出：** `Tcc_XY_Lean_20261028/stageB/half/N12`，日志在 `logs/N12_half_kkope-<作业号>.out` 和 `.mem.tsv`。通过标记 `LEAN_N12_KKOPE_PASS`。
- **之后：**
  1. 用 `xy_half_prelim81_20261104/code/prelim_regress_check.py` 拿正式结果（REF）对照 6436（PRE）。补空间检验一项会因 6436 已取消而缺失，不算失败。
  2. 按 C₂ 分组数 L2 窗口的简并度。
  3. 导出到盲分析（blind_v9）。
  4. 通过后把 6194 的 `L2_k081.ckpt` 先备份到 NAS、读回校验，再删除。
