# stageB-v2.1-lean：在 v2.0.0 上加扩窗中途检查点（2026-11-02）

## 为什么要改

v2.0.0 沿用冻结版 53d551 的做法：一个 L 的原始窗口只有在 frontier 超过 need、并通过补空间检验和宇称分解后才写盘，扩窗途中的 24/36/54/81/122 态窗口都只在内存里。N12 L2（作业 5824，D=1.40×10⁸）每步要 1–4 天，作业一旦被杀或节点出故障，已经算过的步数全部丢失。v2.1 只加检查点读写，求解部分不动。

## 改动（求解部分一行未改）

1. **中途存盘**：每一步如果还没达标（frontier ≤ need），就把这一步结束时循环带进下一步的 `(energy, vectors)` 存到 `windows/partial/L<L>_k<k>.ckpt`。同时存下这一步的 k、下一步的 k、frontier、C₂、残差和 binding。新文件写完以后才删掉这个 L 的旧检查点。默认开启，`XY_PARTIAL_CKPT=0` 关闭。
2. **续算**：`solve_window` 开始时如果找到这个 L 的检查点，就取 k 最大的那个，校验身份（L、维数、g、basis_sha、raw_dmax、binding、形状、能量有序、next_k>k），把它作为循环状态、从保存的 next_k 接着算，并跳过 3663 先验窗口的加载和检验。种子仍是 `88000+100L+k`，只取决于 k，所以续算走的是与不中断时完全相同的步骤序列。
3. **主动停止**：`XY_STOP_AFTER_K=k`（只能用于 `XY_STAGE=windows`）在保存了态数 ≥k 的检查点后抛出 `PartialStop`。外层循环释放 `.solving_L` 锁，打印 `LEAN_PARTIAL_STOP` 后以退出码 0 结束。
4. **窗口达标写盘后**删除这个 L 的所有检查点；补空间检验失败要从头重求时（`retry_fresh`）也删除。
5. **与 v2.0.0 兼容**：`binding_ok` 认可两种 binding：与当前完全相同；或者只有 `script_sha`、`variant` 不同，且 `script_sha` 在 `EQUIVALENT_SCRIPTS` 里（目前只有 v2.0.0 的 e1ed38…）。这个判断用在 `input_binding.toml`、已存窗口和 KK 投影的三处身份检查上。这样 5821 的 v2.0 L0/L1 窗口可以和 v2.1 算出的 L2 窗口放进同一个目录做 KK/OPE。
6. `LEAN_VERSION="stageB-v2.1-lean"`，`lean_jobs/` 记录里多了 `partial_ckpt`、`stop_after_k`。

## 代价

- 磁盘：每个 L 同一时刻最多两份检查点（新的写完前旧的还在）。N12 L2 81 态约 91 GB，122 态约 137 GB。
- 时间：每步多一次序列化和 sha256。N12 L2 大约几分钟，相对每步 1–4 天可以忽略。
- 内存：序列化直接写原数组，不复制。

## 回归 R2（`jobs/regress_N8_v21.sbatch`）

从 v2.0.0 的 R1 输出（5815，`Tcc_XY_Lean_20261028/regress/N8/lean`）出发，把 binding、段基和 L0/L1 窗口复制到新目录，然后依次运行：

- A：v2.1 求 L2–L4，`XY_STOP_AFTER_K=54`。必须在 L2 存下 k=54 检查点后干净停止，不留锁，不存 L2 窗口。
- B：去掉停止开关重跑。L2 必须从 k=54 续算，第一步就是 81 态，不走先验路径；L2–L4 正常完成，检查点清空。
- C：在 v2.0 L0/L1 加 v2.1 L2–L4 的窗口上跑 KK/OPE。
- D：`verify_stageB.py` 通过，再用 R1 的容差门槛 `lean_compare.jl` 与 v2.0 输出比较。

另外把 A、B 的 `STAGEB_WINDOW` 行与 5815 的逐行比较，只记录、不作为门槛（同节点型号、同线程数下预计逐行相同）。

## 部署

集群目录 `/nfs/work/researcher/Tcc_XY_Lean_v21_20261102`（code、jobs 只读，清单 `lean.sha256`）。v2.0.0 目录不动，5824 继续用 v2.0.0。
