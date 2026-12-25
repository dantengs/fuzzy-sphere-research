# fuzzy sphere GPU 开发分支、优化与迁移记录

日期：2026-09-14  
目标目录：`X:/research/fuzzy sphere × GPU`  
状态：分支与产物已汇总到目标目录；源目录保留，未做删除

## 1. 结论

目标仓库目前有 4 条 GPU 开发分支和 13 条从旧 O(5) 仓库导入的只读归档分支。
GPU 主线的真实拓扑不是 4 条彼此独立的实现线：

```text
9c8a1a9  Phase 0 / 上游 CUDA 基线
   |
   +-- ... Phase 1、Phase 1b、全 N=6 重复验收
   |
60cd9af  codex/local-single-gpu-cuda-phase0
   |
   +-- 13 commits：half-CSC PoC、正式 F0/F1 证据、N=4 quick runner
   |
9c94a8a  codex/phase2-half-csc-cuda
         codex/exact-l-minimal-o5-pilot
         codex/exact-l-julia111-gpu-benchmark
```

后三个分支当前都指向同一个提交 `9c94a8a`。因此，Exact-L、完整六塔 recoupling、
N=6...9 GPU benchmark 和 Julia 1.11 运行时适配虽然已经存在于当前工作树并有计算产物，
但尚未形成彼此可区分的 Git 提交。迁移时没有把这些工作误写成已提交历史，而是同时保存：

- 当前 4 条分支的完整 Git bundle；
- 已跟踪文件相对 `9c94a8a` 的 binary patch；
- 所有未跟踪源码、测试、文档和 Julia 1.11 环境的逐文件快照；
- 原始结果目录和 SHA-256 清单。

## 2. GPU 分支总览

| 分支 | tip | 相对根提交数 | 实际内容 | 当前判断 |
|---|---:|---:|---|---|
| `codex/local-single-gpu-cuda-phase0` | `60cd9af` | 22 | Phase 0、上游 scalar-CUDA 诊断、项目自有 BlockLanczos、全 N=6 验收 | 已提交、可重放的正确性基线 |
| `codex/phase2-half-csc-cuda` | `9c94a8a` | 35 | resident lower-half CSC PoC、F0/F1 正式证据、真实 O(5) N=4 quick runner | 已提交；half-CSC 仍是 matvec PoC |
| `codex/exact-l-minimal-o5-pilot` | `9c94a8a` | 35 | 分支指针与 Phase 2 相同；Exact-L 实现位于未提交工作树 | 逻辑阶段已完成大量实现，需后续整理提交 |
| `codex/exact-l-julia111-gpu-benchmark` | `9c94a8a` | 35 | 当前检出分支；Julia 1.11 适配及 benchmark 位于未提交工作树 | 逻辑阶段有完整结果，Git 身份尚未冻结 |

根提交为 `9c8a1a9b60cfa8bd5ff2d69d80eb1baeba8cc2c0`。目标仓库没有 remote；
所有分支均为本地分支。

## 3. 各 GPU 分支的详细优化

### 3.1 `codex/local-single-gpu-cuda-phase0@60cd9af`

该分支建立了后续工作的数值正确性和证据链基线，而不是单纯追求 kernel 速度。

#### Phase 0：环境、上游接口和显存门

- 固定 Julia 1.10.12、CUDA.jl 5.11.3、FuzzifiED 1.3.0、KrylovKit 0.10.4、
  CUDA runtime 12.9 和 FP64 路径。
- 使用项目本地 depot，验证 `CUDA.functional()`、FuzzifiED CUDA extension、
  未修改的上游 Ising CUDA 示例以及 CPU/GPU/dense 三方对照。
- 增加 7.2 GiB fail-closed 总显存门、PID-bound `nvidia-smi` 采样、日志、JSON schema、
  source manifest 和 SHA-256 证据绑定。
- 使用 Julia `-g0` 绕开 Windows 非 ASCII 路径写入 PTX 调试信息的问题，不改变 FP64
  数值代码。

已接受的 Phase 0 结果位于 `results/20260907T164354424Z/`。

#### Phase 1：定位上游 scalar Krylov 的简并态缺陷

- 对普通六味 O(5) 的七个 sector 重建 basis、Hamiltonian 和 CPU oracle。
- 证明未修改的上游 CUDA 路径在 N=6 的 14 个 sector/初始化组合中有 7 个失败；
  失败表现为 labelled-projector rank、Gram 正交性或 complete-prefix 不一致。
- 将根因收敛到单向量 Krylov 无法稳定恢复重复本征值的完整简并子空间，而不是 basis、
  Hamiltonian、CUDA matvec 或显存不足。
- 保留两个有界正结果：N=4 七 sector operator/matvec；N=7 `00m` 的完整 95-state
  prefix。上游 Phase 1 aggregate 仍明确为 fail。

#### Phase 1b：项目自有 FP64 BlockLanczos 适配器

- 直接在 FuzzifiED 生成的 `CuSparseMatrixCSC` 上调用公开
  `KrylovKit.BlockLanczos`，block size 固定为 8。
- 保留完整 `ConvergenceInfo`；禁止 scalar indexing、unified-memory fallback、
  host-compute fallback 和 cache I/O。
- 以 complete-prefix 规则处理 cutoff 简并簇，使用 H/L2/C2 residual、Gram、
  labelled projector 和独立进程重复性验收。
- 修复聚合阶段的“双重 refinement”缺陷：从持久化 raw/oversolve 数据只重放一次
  refinement，并要求 published payload 的 SHA-256 完全一致。
- 建立 7 sector × 2 初始化 × 3 独立进程 = 42 个 child 的正式全 N=6 证据集，
  共 105 个 GPU 子空间比较。

正式结果 `results/phase1b-full-n6-repeats/20260909T104508831Z-e4674f31/`：

- 42/42 child、7/7 sector aggregate、105/105 GPU comparisons 通过；
- 最大 refined H/L2/C2 residual 分别为 `3.68e-9`、`5.97e-7`、`5.99e-7`；
- 最大 CPU/GPU 能量相对误差 `8.88e-16`；
- 最大 repeat labelled-projector sine `5.37e-8`；
- 最大总 device use `6092 MiB`，距 7.2 GiB 门仍有 `1280.8 MiB` 余量。

边界：这个分支证明了可靠恢复简并子空间，不证明 GPU 加速。正式批次中最长 GPU
eigensolve 约 41.3 s，而最长 CPU eigensolve 约 3.27 s；两者也不是公平性能协议。

### 3.2 `codex/phase2-half-csc-cuda@9c94a8a`

该分支在 Phase 1b 的可靠性基线上增加 13 个提交，主要解决对称稀疏矩阵显存表示和
可审计 matvec PoC。

#### resident mixed-index lower-half CSC

- 只存对称矩阵下三角：`colptr::UInt64`、`rowid::UInt32`、`values::Float64`。
- diagonal 只累加一次；off-diagonal 同时 scatter 到两个输出分量，不物化 `A+A'`。
- 对维度、指针、行号、排序、重复项、显式零、非有限值和所有 narrowing 做 fail-closed
  检查。
- 第一版用 FP64 atomic scatter 建立正确性基线；它不是最终高性能 kernel。
- 保留 `cpu`、`upstream_cuda`、`half_csc_cuda` 三个互不混淆的 backend identity；
  尚未实现的 streamed/matrix-free selector 必须失败而不是静默回退。

#### 合同、负例和正式证据

- 五个确定性矩阵 fixture、八类向量、三组 bilinear pair、三次重复。
- `H*x` 相对误差、Hermiticity defect、重复 spread 均要求 `<=1e-12`。
- 152/152 focused tests 和 21/21 正式证据对抗测试通过。
- P2-F0 CPU、P2-F1 upstream full-CSC CUDA、P2-F1 half-CSC CUDA 三份正式 wrapper
  在 clean HEAD `83ad653` 上通过独立重放。
- 独立重放覆盖 120 个比较；最大 matvec 误差 `1.55e-16`，最大 Hermiticity defect
  `1.45e-16`，重复 spread 为 0。
- upstream/half-CSC 外部显存峰值分别为 4844/4860 MiB，均低于 7.2 GiB 门。

#### 快速真实 O(5) 计算入口

- 增加 `scripts/o5_quick_compute.jl` 和 `scripts/run_o5_quick.ps1`。
- 支持七个真实 O(5) sector、CPU dense 小尺寸参考和 fail-closed CUDA 后端。
- 已验证 N=4 七 sector × 8 states = 56 行结果；最大相对 residual
  `3.15e-9`，与独立 dense 能量最大差约 `1.3e-14`。

边界：P2-F0/F1 只接受了 fixture 级 half-CSC 正确性。分支尚未形成被接受的 P2-N4/N6
half-CSC O(5) 正式收据，也没有 streamed tiling、eigensolver 集成或 half-CSC 性能优势。

### 3.3 `codex/exact-l-minimal-o5-pilot` 的工作树阶段

Git tip 仍是 `9c94a8a`，因此本节描述的是已迁移的工作树代码与结果，而不是该 tip 中的
提交内容。

#### full-m-scheme exact-L penalty oracle 优化

- 构造 `H + mu*L2`，Rayleigh--Ritz 修复后用原始 H 和 L2 对每个发布态独立验收。
- 物理 fast path 只构造 H/L2，不再构造 C2；用稀疏加法形成 penalty operator。
- 矩阵只 H2D 一次并驻留 GPU；直接调用 KrylovKit，保留 convergence/iteration/op count。
- 将通过验证的 N>=7 配置从 32 states/Ncv 96 缩到 16 states/Ncv 80；低于该配置会
  漏掉低能简并 triplet，故明确拒绝。
- N=8 相对此前路径：operator build 61.76 -> 45.92 s，GPU solve 69.12 -> 48.73 s，
  外部整轮 235.99 -> 111.82 s，显存峰值下降 332 MiB。

#### paper-native 六塔 exact-L 基底

- 从 arXiv:2609.11675 / `FuzzySphereLDiag.jl@b40b0a8` 的 J-scheme 思想出发，
  直接把六个 single-flavour highest-weight tower 耦合到固定总 L，不构造旧 M-scheme
  向量。
- N=4、6、7、8 的 native multiplicity 与独立 `dim(M=L)-dim(M=L+1)` oracle 一致。
- 最初 field component 的基底缩减为：N=6 `4450 -> 284`、N=7
  `39751 -> 1456`、N=8 `411905 -> 10442`，即 15.67x、27.30x、39.45x。
- 补齐 density、gradient、field 的六塔 reduced matrix element、6j/递归 9j
  recoupling 和完整 Hamiltonian；生产 assembly 不再构造旧 M-scheme 或 L2。
- N=4 complete spectrum 对独立旧基底 oracle 最大误差 `3.11e-15`；N=6 递归矩阵
  与直接 CG Gate B 逐项最大误差 `5.7e-15`。

#### 完整 full-H GPU 结果

Hamiltonian 为 `density - 0.197*gradient - 0.0985*field`，sector 为 `00p,L=0`，
FP64，发布最低八态。

| N | 旧维数 -> native 维数 | 旧 nnz -> native nnz | GPU solve 旧 -> 新 | total compute 旧 -> 新 | CUDA pool used 旧 -> 新 |
|---:|---:|---:|---:|---:|---:|
| 6 | 4,450 -> 284 | 206,820 -> 3,736 | 15.40 -> 6.06 s | 18.20 -> 9.48 s | 37.79 -> 0.819 MiB |
| 7 | 39,751 -> 1,456 | 3,009,993 -> 91,218 | 22.90 -> 6.37 s | 28.83 -> 10.56 s | 794.79 -> 6.038 MiB |
| 8 | 411,905 -> 10,442 | 46,944,553 -> 1,671,376 | 46.78 -> 7.42 s | 96.95 -> 20.75 s | 5,621.83 -> 89.99 MiB |

最低八个 N=6/7/8 能量与旧方法分别在 `3.55e-15`、`4.16e-15`、`5.77e-15`
以内一致。N=9 也在本机完成：native dim 75,622，nnz 74,956,648，build 272.93 s，
GPU solve 8.165 s，总 compute 287.06 s，CPU 峰值 26.67 GiB，CUDA pool 峰值
1.216 GiB，最大 residual `2.92e-9`。

#### 性能解释边界

- native exact-L 相对旧 M-scheme 的收益是可靠的，尤其是维度、nnz 和显存缩减。
- N=6...8 的 reduced matrix 仍偏小；在可比 solver phase 中，CPU eigensolver 分别比
  GPU 快 2.44x、2.54x、2.68x。
- 旧/new GPU 总时间不能直接解释为“CUDA kernel 加速”，因为最大收益来自基底与
  operator 表示改变。
- 第 8/9 态以及某些 16-state solve boundary 穿过简并簇；现有 benchmark 支持能量和
  性能比较，不声称截断向量集合是完整不变子空间。

### 3.4 `codex/exact-l-julia111-gpu-benchmark` 的工作树阶段

当前检出分支名属于这一阶段，但 Git tip 与前两条分支相同。已迁移工作树包含：

- `scripts/Julia111WindowsCompilecache.jl`：只修复 Julia 1.11 Windows compilecache 的
  pipe transport 和 cache-only chmod 问题，不改变物理算子或 GPU 数值代码；
- dependency-ordered bootstrap 和独立 `environments/julia-1.11-gpu/`；
- Julia 1.10.12/1.11.7 双版本、双重复、逆序运行的系统 benchmark；
- same-process warm profile 和 CPU/GPU phase attribution。

固定 CUDA.jl、KrylovKit、FuzzifiED、CUDA runtime、Hamiltonian 和 solver 参数后：

| N | fresh total compute 1.10 / 1.11 | fresh GPU solve 1.10 / 1.11 | CUDA used high 1.10 / 1.11 |
|---:|---:|---:|---:|
| 6 | 13.664 / 19.048 s | 8.554 / 13.472 s | 0.819 / 0.906 MiB |
| 7 | 14.954 / 20.920 s | 9.039 / 14.238 s | 6.038 / 6.044 MiB |
| 8 | 26.732 / 33.206 s | 9.707 / 15.215 s | 90.19 / 80.22 MiB |

N=8 同进程第二遍的 GPU solve 为 2.670 s（Julia 1.10）和 2.288 s（Julia 1.11），
Julia 1.11 warmed solve 快 1.167x、warmed full calculation 快 1.040x。fresh 变慢的主因是
第一次 GPU/Krylov 编译多约 5.55 s，而不是 Krylov iteration 增多。

工程结论：单次 fresh job 继续使用 Julia 1.10.12；持久 worker 或多点扫描可使用
Julia 1.11.7。正式声明 steady-state GPU 优势前，仍需用相同 timer boundary 同时测量
persistent CPU 和 GPU session。

## 4. 当前未提交代码的归属

以下内容已在目标工作树和迁移快照中，但尚未被上述 Git tip 保护：

- Exact-L oracle：`ExactLProjectionPilot.jl`、`ExactLPenaltyPilot.jl`、
  `OldMSchemeExactLOracle.jl`；
- native exact-L：`O5NativeExactLMinimal.jl`、`O5NativeExactLRecoupled.jl`、
  `O5NativeExactLFullCPU.jl`、`O5NativeExactLFullGPU.jl`；
- benchmark/runner：`benchmark_exact_l_gpu_fastpath.jl`、
  `benchmark_o5_exact_l_field_component.jl`、`run_o5_native_exact_l*.{jl,ps1}`、
  `run_o5_julia110_vs_111_systematic.ps1`；
- Julia 1.11 适配：`Julia111WindowsCompilecache.jl`、
  `bootstrap_julia111_windows_precompile.jl` 和 `environments/julia-1.11-gpu/`；
- 对应的 7 个测试文件和 6 份核心状态/benchmark 文档。

迁移快照保留了 462 个未跟踪文件。已跟踪文件的工作树变更另存为 binary patch，
因此没有把当前混合 WIP 强行切成虚假的分支提交。

## 5. 导入的旧 O(5) 归档分支

旧仓库的 13 条分支以 `archive/o5/*` 导入，只作为 provenance、CPU 优化、KK/Exact-L
oracle 和历史运行合同来源，不作为 GPU 主线父分支。

| 归档分支 | tip | 主要优化/用途 |
|---|---:|---|
| `archive/o5/o5-published-scale` | `ac27cbe` | 六味 O(5) Hamiltonian、sector convention、小 N 谱与 OPE 基线 |
| `archive/o5/o5-paper-scale` | `f662663` | 分 sector 流式计算、warm start、N=9 可恢复 pipeline、跨尺寸稳定性评分 |
| `archive/o5/o5-rbm-pilot` | `6cf69dc` | 名称失真，后段转为 DQCP K/OPE；不作为 O5 RBM 来源 |
| `archive/o5/o5-fitzpatrick-improvement` | `84e4050` | Fitzpatrick 生成元、`3Kz†Kz`、eigencache/warm start、holdout 与 fail-closed gate |
| `archive/o5/o5-n10-coarse-point-fix` | `66be72f` | N=10 coarse/fine 调度、cache merge receipt、Slurm 单节点范围修复 |
| `archive/o5/o5-n67-numerical-optimization` | `ddc7ea6` | balanced-private、atomic-split、grouped-atomic SpMV、dynamic Confs、CPU/内存 telemetry |
| `archive/o5/o5-row-owner-spmv-optimization` | `ddc7ea6` | 上一分支的同 tip 别名，不是独立实现线 |
| `archive/o5/o5-n10-optimized-continuation` | `c8f83d4` | N=10 fine 00p recovery、retry/export probe、暂停 checkpoint |
| `archive/o5/o5-n10-cluster-example-resume` | `fd11b62` | cluster-example N=10 恢复、并行 robustness、portable telemetry |
| `archive/o5/o5-rbm-common-coupling` | `64e817c` | O(5) affine pieces、snapshot+SVD reduced basis、独立 holdout；N=6 online 13.927x |
| `archive/o5/o5-2d-common-coupling-test` | `469eb7e` | 3x3 exact grid、41x41 RB surface、N<=8/N=9 joint bridge criterion |
| `archive/o5/o5-kk-exactl-integration` | `6a43364` | 首版 O(5) KK + exact-L hybrid、N=4 direct-CG oracle、N=6 完整谱 source block |
| `archive/o5/fuzzy-sphere-extensions` | `7e0a637` | direct K、4.5 KK gate、105/105 + 368/368 + 172/172 测试、grouped DSO 资格化 |

旧分支的逐分支完整审计保存在
`migration/o5_legacy_20260914/O5_VECTOR_BRANCH_AUDIT_AND_TARGET.md`。

其中最直接的 CPU 数值优化证据来自 `ddc7ea6`：N=8/24 balanced matvec 1.51x，
N=9/24 约 1.73...1.76x，N=10/48 约 1.80x；dynamic Confs 在 N=8/8、N=9/8
分别约 7.76x、9.09x；grouped N=8/48、N=9/48 matvec 分别约 2.93x、2.06x。
这些是 GPU 方案的重要 CPU baseline，不能当作 CUDA 结果。

## 6. 产物清单

### 6.1 目标目录原有 GPU 产物

`results/` 在迁移前已有 2,250 个文件、1,027,307,831 bytes。主要体量：

| 目录 | 文件数 | bytes | 内容 |
|---|---:|---:|---|
| `results/phase1b-full-n6-repeats/` | 990 | 775,549,852 | 全 N=6 child binary、aggregate、receipt、review |
| `results/phase1b-p8-repeats/` | 435 | 239,752,342 | N=6 `00p` block-size-8 重复证据 |
| `results/phase1/` | 55 | 2,847,456 | 上游 scalar-CUDA 诊断 |
| `results/end-to-end-comparison/` | 91 | 2,292,224 | old M-scheme / native exact-L N=6...9 比较 |
| `results/exact-l-penalty/` | 57 | 1,869,018 | full-m-scheme penalty oracle 与 fast-path |
| `results/julia-runtime-comparison/` | 146 | 1,712,610 | Julia 1.10/1.11 正式与 warm profile |
| `results/phase2-half-csc/` | 77 | 414,191 | P2-F0/F1 wrapper、receipt、telemetry、review |
| `results/quick/` | 254 | 1,315,150 | 真实 O(5) N=4 quick runs |

这些产物已经位于用户指定目标目录，因此没有再复制一份 1 GB 副本。

### 6.2 本次新增迁移内容

- `migration/gpu_development_20260914/`：468 个文件，2,945,675 bytes；包含 GPU branch
  bundle、工作树 patch、462 个未跟踪文件快照和 SHA-256 CSV。
- `migration/o5_legacy_20260914/`：2,016 个文件，172,495,064 bytes；包含旧 O(5)
  分支 bundle、1,184 个正式/历史产物、3 份 WIP patch、824 个 WIP snapshot 文件、
  完整分支审计、上游迁移总清单以及两套 SHA-256 清单。
- `results/imported/cpu_exact_l_comparison_20260914/`：153 个文件，1,497,665 bytes；
  包含 CPU old/native Exact-L 正式比较、N=9 记录和迁移清单。

未迁移 `.julia-depot/`、`.runtime/` 以及临时目录；这些属于可再生缓存或机器绑定运行时，
不是代码分支或科学产物。Julia 1.11 的可复现实验环境文件已作为工作树快照保留。

## 7. 迁移校验与恢复入口

### GPU 分支 bundle

- 路径：`migration/gpu_development_20260914/branches/fuzzy-sphere-gpu-branches-20260914.bundle`
- SHA-256：`e3a0e05decb527be0540e04f84cc94cdcc4d6f628f55723b7fab013ba5c7aaf4`
- `git bundle verify`：通过；包含 4 条 refs 和完整历史。

### 当前 WIP

- tracked patch：`migration/gpu_development_20260914/wip/exact-l-julia111-working-tree.patch`
- SHA-256：`092b2229f6e41048d9b2f8141a46c20db41c0958f777f6427e4c5b4f0df3b622`
- untracked snapshot：`migration/gpu_development_20260914/wip/untracked-files/`
- 文件清单：`migration/gpu_development_20260914/manifests/gpu-migration-files.csv`

### 旧 O(5) 分支 bundle

- 路径：`migration/o5_legacy_20260914/branches/o5-legacy-branches-20260914.bundle`
- SHA-256：`1e37e2d8a535db3c1af668484f969fc47f7147f86c4fa997dc1c5ea02b7f40da`
- `git bundle verify`：通过；包含 13 条 refs 和完整历史。
- 13 条 refs 已导入当前仓库的 `archive/o5/*` namespace。
- 文件清单：`migration/o5_legacy_20260914/manifests/legacy-migration-files.csv`
- 上游迁移说明：`migration/o5_legacy_20260914/MIGRATION_MANIFEST.md`
- 上游内容校验：`migration/o5_legacy_20260914/SHA256SUMS.txt`

### 安全性

- 没有切换当前分支，没有 merge/rebase/cherry-pick，没有改写提交。
- 没有删除源目录或源 worktree；迁移采用 copy + hash verification。
- 当前工作树原有修改保持不变。
- 旧 O(5) 历史与 GPU 主线是 unrelated histories；除非先做明确的 clean-room 选择，
  不应直接 merge。

## 8. 后续分支整理建议

当前最需要的不是继续增加别名分支，而是把混合 WIP 按可审计边界拆成真实提交：

1. 在 `codex/exact-l-minimal-o5-pilot` 上提交 oracle、native basis、density/gradient/field
   recoupling、N=4/N=6 correctness tests；
2. 在其后单独提交 full-H CUDA runner、N=6...9 benchmark schema 与结果索引；
3. 再在 `codex/exact-l-julia111-gpu-benchmark` 上提交 Windows compilecache 适配、
   Julia 1.11 环境和双版本 benchmark；
4. 重新生成 clean-HEAD source manifest，把现有 dirty-tree 结果标为历史证据，不回写原始
   receipt；
5. 后续 GPU 性能开发优先考虑 persistent prepared session、block SpMM eigensolver 和
   CPU-side sparse assembly，而不是继续优化已经低于 0.6 s 的 H2D/D2H。

本次迁移不自动执行以上提交拆分，以免替用户决定现有混合工作树的提交边界。
