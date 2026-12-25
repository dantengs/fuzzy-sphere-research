# O(5) row-owner / SpMV 深入优化暂停断点（2026-09-08）

## 暂停状态

- 用户指令：暂停计算，取消已经提交的任务，保存断点并等待后续指令。
- 当前分支：`codex/o5-row-owner-spmv-optimization`。
- 基线提交：`ddc7ea61226eb64b5bacf1536cefff6947728f98`。
- 当前工作保持未提交；恢复前不要 commit，也不要启动 MPI/IB 测试。
- 本轮在任何 `sbatch` 之前，node0、node1、node2 均发生 SSH 22 端口超时，因此没有产生新的 Slurm job ID。
- 已知的既往 job 1152、1153、1158--1161、1163、1168、1170 均已结束；本轮最后一次 `squeue --me` 查询也因 node1 超时失败，所以不能对集群上未知的现存队列作远程确认或取消。
- 用户随后确认 ResearchCluster 已经关机；从此处起停止全部远程连接、队列查询和取消尝试，只保留本地断点。
- 同一 O(5) 项目下仍显示 active 的任务“`O5 vector model 计算 3 优化`”已收到暂停、取消自身可确认作业并保存断点的消息；本任务不再等待其远程操作。

## 已完成且通过的工作

热行分析器已经修正为 `whole-column-group-aware-v2`：

1. writer 归属与真实 `grouped_reuse` 内核一致，使用完整 CSC 列边界，而不是切分扁平 `jj` 区间。
2. 冲突分数只在同一 group 内累计，排除了跨 group、不同 forward buffer 之间的伪冲突。
3. 对角元旁路不计入 atomic 冲突；`group_size` 对线程数作有效截断；64 线程 writer mask 不发生位移溢出。
4. 主 matvec 算术路径未改变；分析器仍为显式 opt-in，尚未实现或启用热行私有化。

本机 WSL 验证结果：

- `g++ -std=c++17 -O3 -fPIC -fopenmp -Wall -Wextra -Werror` 严格构建通过。
- 聚焦边界测试通过，最终标志为
  `aligned=1 no_capacity=0 long_column=0 cross_group=0 bit64=1 diagonal=0 empty=0`。
- 完整合成 matvec 测试通过；相对 L2 误差处于浮点舍入量级，普通测试约
  `0--2.16e-16`，并发 fallback 用例为 `1.49e-15`。
- ASan + UBSan 聚焦测试通过，没有 sanitizer 报错。
- 成功测试产生的 `.hotprofile-v2-local` 临时 DSO 和可执行文件已经删除。

## 未完成门禁与保留物

集群恢复后仍需完成：

1. 在远程 staging 中重建正式共享库，并运行集群严格合成测试和已有 Valgrind 门禁。
2. 用 Julia 1.11.7 解析 `benchmark_fuzzified_vecprod.jl`。
3. 冻结新的不可变 v2 版本并生成 manifest / `SOURCE_ID`；当前 staging **不是可部署版本**。
4. 仅提交一个 N=9、48 核、one-socket/close 的 opt-in profiler 作业，使用
   `240206792` bytes scratch cap 和 `0.6` coverage threshold。
5. 重新进行独立代码复核，确认 v1 的两个 P1 问题均已关闭。
6. 根据校正后的 N=9 结果决定是否进入热行私有化：coverage 小于 60% 时正式 no-go；达到 60% 时也必须先过独立设计复核，不能直接改主内核。
7. 更新计划、结果和 native README 中仍引用 v1 `28.927%` 的段落；v1 数值无效，不能作为最终决策依据。

远程保留：

- staging：`/scratch/researcher/fuzzy_sphere_o5_paper_scale_20260829/versions/.staging-hotprofile-v2-20260908`。
- staging 中源码已是 v2，但其中现有 `.so` 仍可能来自 v1，恢复时必须覆盖重建，禁止直接提交。
- v1 无效 profiling 结果目录已在完成诊断凭据后删除；v1 的直接数值验证结果仍有效，因为当时 profiler 未启用。

本地保留：

- `.full-test-tmp-v2`：完整 Python 回归在 Windows managed sandbox 中因中文路径被错误解码并触发 `PermissionError`，共显示 112 tests、6 skipped，但大量环境错误，不能视为代码失败或通过。该目录当前含 58 个无访问权限的 `tmp*` 子目录，连 `git status` 都会对它们报告 `Permission denied`。
- 同一次失败回归还在 `dqcp_reproduction/o5_run` 下留下 5 个零字节临时目录：
  `tmp0kqs2syf`、`tmp5go1gwjo`、`tmpf712cwvs`、`tmpk4ixb_i0`、`tmpx8ppttwc`。
- 按清理规则，此失败目录现在保留；下一次修正运行开始前先删除，再在能正确处理中文路径的环境中重跑完整 112-test 门禁。
- 用户原有未跟踪文件 `O5_VECTOR_MODEL_COMPUTATION_NOTES.md` 不得修改或删除。

## 精确恢复顺序

1. 只有用户明确通知 ResearchCluster 已恢复并要求继续后，才恢复 SSH；先运行 `squeue --me`，只处理本优化波次可确认的遗留 job。
2. 在开始修正回归前，以已批准的本地权限精确删除 `.full-test-tmp-v2`（含 58 个权限异常子目录）和上列 5 个 `tmp*` 目录，随后用 WSL Python 或已批准的非 sandbox Windows Python 重跑完整测试。
3. 重建远程 staging 的 v2 `.so`，完成严格合成、Valgrind 和 Julia parse。
4. 生成并只读冻结不可变 v2 snapshot。
5. 检查指定节点确有空闲资源后，仅提交一个 N=9 profiler 作业。
6. 解析 coverage、完成独立复核，再决定 go/no-go；未通过前不实现私有化、不提交代码。

## 2026-09-09 恢复记录（当前断点）

### 本地已完成

1. 已删除上节记录的失败回归目录 `.full-test-tmp-v2` 和 5 个零字节 `tmp*`，
   随后以修正后的 TEMP/TMP 路径完整重跑：112 tests 全部通过，6 skipped。
2. 已把 NUMA runner 改为读取 `/proc/self/status` 的 `Cpus_allowed_list`，
   与 `lscpu` 在线拓扑取交集，按 `(socket, core)` 去重为物理核，并只从一个
   足够容纳 48 个物理核的允许 socket 生成 places；不再假设 CPU `0-47`。
3. 热行分析器新增生产内核实际 OpenMP team provenance：`grouped_reuse`
   记录实际 `omp_get_num_threads()`；profile 请求线程数不一致时输出
   `team_match=false` 并立即拒绝，分析器本身不创建 OpenMP team。
4. 新增并通过 `group_size > threads`、部分末组覆盖 writer bit 63、
   `group_size > INT_MAX`、实际 team 不足等边界测试；同时捕获
   `std::length_error`。
5. 目标分支严格 Bash/C++ 语法通过；focused、完整 synthetic、ASan/UBSan
   均通过。完整 synthetic 相对 L2 误差约 `0--2.16e-16`，并发 fallback
   为 `1.49e-15`，仍处于原长双精度参考的浮点舍入量级。
6. 成功测试的本地 `.build`、`.asan`、Python TEMP/TMP 与一次性状态码脚本
   已删除；失败构建均在诊断后、修正重跑前删除。未 commit。

### 远端状态与失败诊断

- 旧 job 1184 在任何数值计算前失败：Slurm cgroup 实际允许
  `128-175,384-431`，旧 runner 却强制 `0-47`，`taskset` 返回 Invalid argument。
  诊断证据保存在远端 `hotprofile-v2-job1184-affinity-diagnosis`；失败结果根已删除。
- 2026-09-09 19:07 CST 查询：job 1177 仍在 `example-node-384-0`，N10 job 1182
  在 `xeon8488c-1536-0`；`example-node-384-1` 至 `-4` 全部 idle。本波次不触碰
  1177、1182，也不使用 `-0`。
- 待更新 staging：
  `/scratch/researcher/fuzzy_sphere_o5_paper_scale_20260829/versions/.staging-hotprofilev2-affinity-20260909`。
- 本轮尝试把 6 个已验证文件同步到该 staging 时，被本地权限审查以“向外部
  主机传输项目文件需显式授权”拒绝。因此没有更新远端源码、没有提交新作业，
  更没有使用旧 staging 结果冒充新验证。

## 2026-09-09 最终断点（取代上方未完成清单）

### 已完成门禁

1. 用户授权后完成远端 staging 更新。作业 1197 证明 cpuset-aware runner 在 Slurm
   允许集 `0-47,256-303` 中选择 48 个唯一物理核、单 socket，并成功执行 taskset。
2. 作业 1211 完成严格 synthetic/focused/team-mismatch/huge-group/Valgrind/Julia parse
   门；Valgrind 为 0 errors、0 definite/possible loss。随后冻结只读快照
   `/scratch/researcher/fuzzy_sphere_o5_paper_scale_20260829/versions/fitz_vecopt_hotprofilev3-f876aa12e43a44af`。
   `SOURCE_ID=f876aa12e43a44af106bcd8b74effbde811d9a54675b19d9feabb4bae0594cc9`，
   manifest 复验通过且没有 `*.tmp`/测试二进制。
3. 作业 1215 完成唯一有决策价值的 N=9/00m profile：
   `dim=4,289,407`、`nel=344,268,370`、实际 team 48/48、group=8；
   `diagonal_entries=4,289,407`、`atomic_updates=339,978,963`，二者之和等于 `nel`。
   上限 `240,206,792` bytes 下选中 580,857 行，score coverage `26.1425348%`、
   update coverage `17.2609162%`，低于 60%，因此 hot-row privatization 正式 no-go。
   没有实现或分配 hot-row private buffer。
4. 作业 1217 对同一最终 DSO 完成真实 N=9 baseline/candidate direct validation：
   relative L2 `2.2785572647070622e-16`，symmetry defect
   `2.8785376664073294e-18`，分别远低于 `1e-12`/`1e-11` 门；stderr 0 bytes，
   exit status 0。
5. 最终 library SHA-256 为
   `67f8c51dc4e331d5266958f538332ecb66f730f2b13069adf6d2753ae4a1d6e8`；当前分支仍
   未 commit，MPI/IB 继续延期。
6. 最终独立只读复核 **APPROVE**，无 P0/P1；确认 1215 的计数、百分比和 cap 算术
   可复算，并确认 1217 只支持该 N=9/00m direct matvec 的机器精度实现等价，不外推为
   逐位一致、任意输入一致或新的物理接受。

### 失败记录与清理

- 作业 1187/1188/1196 的 runtime-path、executable-bit、OpenMP TLS Valgrind 诊断均已
  独立留存；对应失败结果根在诊断后删除。
- 作业 1213 因 `example-node-384-3` 缺少 `julia/1.11.7` modulefile，在数值阶段前失败。
  最小证据和散列保存在 `hotprofile-v3-job1213-module-diagnosis`，失败结果根在 1215
  修正重跑前删除。
- 成功作业 1197、1211、1215、1217 的证据目录和只读快照属于复现链，不按缓存删除。
  本地一次性上传脚本和补丁已在文档落盘、差异检查通过后删除。
- 远端 `.staging-hotprofilev2-affinity-20260909` 已被只读快照替代，但删除整个目录的
  安全审查要求用户给出精确授权；当前未绕过审查，因此 staging 仍保留，等待后续
  明确删除指令。

### 后续允许的方向

1. 不实现 hot-row privatization，除非未来矩阵分区或压缩映射把校正 score coverage
   提高到至少 60%，且再次通过独立设计复核。
2. 当前发布配置保持 `grouped-reuse`、48 物理核、one-socket close、socket-local
   first touch；热 matvec 已有 N=9 `2.714x` baseline speedup 与 `87.44%` 利用率证据。
3. 真正降低渐近峰值内存需把 canonical row/block 格式的所有权提升到 operator 层，
   并允许构建后释放 CSC；当前 ABI 下复制完整 CSR 会净增内存，不实施。
4. MPI/IB 就绪后再测 distributed row ownership、halo/allgather 与
   communication-avoiding Krylov；现在不提交 MPI 作业。

## 2026-09-12 E 盘恢复与状态存储优化断点

### 工作流约束

- 科学计算与物理正确性优先；本轮不改变 Hamiltonian、对称性扇区、FuzzifiED
  原生 ARPACK、稀疏格式或浮点累加次序，也不添加与本优化无关的防御逻辑。
- 当前工作树迁移到
  `E:/research\fuzzy sphere技术学习\.fitzpatrick-worktree`，分支仍为
  `codex/o5-row-owner-spmv-optimization`，基线提交仍为
  `ddc7ea61226eb64b5bacf1536cefff6947728f98`，未 commit。
- 六个关联 worktree 已经 `git worktree repair`；所有分支/HEAD 可解析，
  `git ls-files --deleted` 均为 0，`git fsck --full --no-reflogs` 无缺失或损坏对象。
  六个关键 O(5) 文件的 SHA-256 与迁移前记录逐一一致。
- ResearchCluster 后续固定使用
  `/cluster/releases/current/software/julia/1.11.7/bin/julia`（Julia 1.11.7）、
  已核验哈希的 `Project.toml`/`Manifest.toml` 和共享 depot；`module load
  julia/1.11.7` 只作为环境初始化。MPI/IB 测试继续延期。

### 数值架构决策

- 不实施项目内 CSC 释放/求解器拦截。即使 N=9 理论上可省约 1.283 GiB，
  当前方案要求拦截所有 ARPACK matvec、restart 与异常路径，且可能改变锁定的
  求解器环境；在完整调用所有权和物理等价证据建立前为 no-go。
- 实施了算术中性的 eigensystem 状态生命周期原型：
  原生 `*neupd` 调用期间仍保留所需的额外 scratch 列；返回后只复制一次
  `dim × nstates` 精确尺寸矩阵；各能级保存该矩阵的列 view。仅在 FuzzifiED
  `Operator` 边界按需物化为 `Vector`。
- 旧路径在每个能级执行 `copy(view(states,:,i))`；新路径共享同一精确尺寸矩阵。
  因此旧、新长期保存的状态元素逐项相同，减少的是标签/缓存阶段的重复所有权，
  理论避免重复常驻量为每扇区 `8 * dim * nstates` bytes。Windows 本机不能提供
  Linux `VmHWM`，所以这仍是生命周期上界，不宣称已经实测降低峰值内存。

### 本地物理与回归门禁

- `validate_o5.jl`：Casimir 1/1、最高权/零权 11/11，通过。
- `validate_o5_fitzpatrick_state_storage.jl`：9/9，通过；真实 N=4、6 态计算，
  最大 H 残差 `3.122e-10`；所有长期状态共享一个 `78 × 6` 矩阵，按需物化后与
  原列逐元素完全相等。
- `validate_o5_fitzpatrick_eigencache.jl`：787/787，通过；dense 校验最大 H 残差
  `3.137e-16`。原生 ARPACK 退化子空间仍按既有 dense fallback 判据检查。
- `validate_o5_fitzpatrick_continuation.jl`：独立矩阵审查 65/65，通过。第一次运行
  暴露测试模块未抽取 `fitz_native_state`；修正只补齐该真实依赖，没有修改生产算术。
- 完整 N=4、stress、单线程生成器烟测成功完成六个物理扇区，最大 H 残差
  `7.570e-12`，生成元、投影和输出路径均运行完成。N=4 锚点不完整/秩不足的既有
  诊断仍在，故物理/外推接受保持 false；不把该烟测解释为新的 CFT 物理结果。
- 原生向量积优化测试 22/22 通过；N=6/N=7 基准契约 11 项通过、3 项按环境跳过；
  `git diff --check` 通过。
- 成功 N=4 烟测目录
  `C:/Users/researcher\AppData\Local\Temp\codex-o5-state-storage-smoke` 已精确删除。
  当前临时审阅 staging 只在本轮全部收口后删除。

### 下一门禁

1. 在 ResearchCluster 固定 Julia 1.11.7 环境中先做非 MPI 的 N=6/N=7 baseline/candidate
   同工作量比较：能谱、简并子空间主角、H/L2/C2 残差和 CFT 标签必须复现既有高精度门。
2. 使用相同 Slurm 资源和输入分别记录 phase timing、`VmHWM` 与 CPU 利用率；随后按
   空闲资源决定是否扩展到 N=8/N=9。只有同工作量 `VmHWM` 实测下降后才报告峰值内存收益。
3. 保持当前 `grouped-reuse` 发布路径；不实现 hot-row privatization，不启动 MPI/IB，
   不更换 Krylov/ARPACK 求解器。
