# SO(5) DQCP 分支迁移校验

校验日期：2026-09-14  
目标根目录：`X:\research\SO5 DQCP fuzzy sphere\SO5DQCP_branches`

## 1. 源工作区和下载产物逐文件校验

比较方法：按相对路径建立文件表，再逐文件计算 SHA-256。`missing`、`hash mismatch` 和 `extra` 均为 0 才算通过。

| 内容 | 源文件数 | 目标文件数 | missing | hash mismatch | extra | 结果 |
|---|---:|---:|---:|---:|---:|---|
| legacy `dqcp_k_projection` | 113 | 113 | 0 | 0 | 0 | PASS |
| legacy `dqcp_analysis` | 692 | 692 | 0 | 0 | 0 | PASS |
| N=10 cached projected OPE v3 | 20 | 20 | 0 | 0 | 0 | PASS |
| N=9 projected OPE | 16 | 16 | 0 | 0 | 0 | PASS |
| full-spectrum plans v6 | 32 | 32 | 0 | 0 | 0 | PASS |
| full-spectrum atlas v6 | 27 | 27 | 0 | 0 | 0 | PASS |

legacy 两个目录合计 805 个源文件；remote-results 四个目录合计 95 个源文件。归档目录中的说明 Markdown 是迁移后新增文件，不计入上述源/目标一一比较。

## 2. Git 提交快照

每个提交通过 `git archive` 固化，同时保留解包目录与原始 tar。解包目录只包含 SO(5) DQCP 相关路径。

| 快照 | 提交 | 解包文件数 | Julia | Python | tar SHA-256 |
|---|---|---:|---:|---:|---|
| K projection | `6cf69dcfa098160a646ac9f014f343f737becc12` | 66 | 4 | 4 | `0D8EABA3C42DD56ABDD95D114E682ABC48732FECED4E9960C18E5229A38650ED` |
| N11/external-OPE main line | `a25da0f2a41330713360c52ea9252797512ee5e2` | 164 | 24 | 51 | `6090F9052C4A7A95883441D85C2ABC91E76F66B672CB75C64370D108C0320691` |
| RBM/EC initial milestone | `92f52fb8e74b56994288bf3a69cf76693aff55b1` | 70 | 8 | 4 | `CE97677E1C9A475295430E89378012D36344B9FDFB9BFB73D60808A0C3BBE9E3` |
| exact-L N=9 branch tip | `aa4c77de2c14baedab292136149c17bab5582105` | 129 | 22 | 9 | `6CB0E0B2906E7FB95F17C181495CF54A232EA97C0A3343574618CA19A8166EC5` |
| current N=9 memory/scaling tip | `e55410cbbdba62135a0b056b956e15738d80ad1e` | 303 | 30 | 10 | `FFCA937C91CF35C3F4724956DF4EDC3B81AB5D56230EBEC2E24A9FBA52BCAC1D` |

## 3. SO(5)/O(5) 边界检查

- 五个 `git_snapshot` 中没有 `dqcp_reproduction/o5_run`；
- 未复制六味 O(5) vector-model 的 `protected_tuning_a168450` 和 `nm9_edf2e09`；
- 源仓库 `codex/fuzzy-sphere-extensions@7e0a637` 虽含通用 exact-L package，但其实际主线是六味 O(5) KK/native backend，本次未作为 SO(5) DQCP 计算分支迁入；
- 当前 SO(5) DQCP exact-L 可复用 core 采用外层分支 `e55410c` 中的 `ExactLKKCore` 与 `DQCPExactLAdapter`。

## 4. 迁移策略

本次采取复制归档，不删除源文件：

- 保留原 Git 仓库、branch refs 和 worktree；
- 避免破坏脚本中的绝对 cluster-example/NFS 路径和既有 cache provenance；
- `git_snapshot` 用于提交级追踪；
- `legacy_worktree_snapshot` 用于恢复未提交历史；
- `shared_artifacts` 用于结果核对；
- 全部归档文件的逐文件大小与 SHA-256 另见 `TRANSFER_MANIFEST.csv`。

