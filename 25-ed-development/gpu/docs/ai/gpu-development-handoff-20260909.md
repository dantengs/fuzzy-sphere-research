# Fuzzy sphere × GPU 开发交接文档

最后更新：2026-09-09

## 1. 交接目的

本文档用于在新的 Codex 对话中无损续接当前 fuzzy sphere O(5) 单 GPU 开发。新对话应先阅读本文档、`project-state.md`、`validation-state.md` 和根目录开发计划，再开始任何修改或计算。

当前工作已经完成 Phase 0 和 Phase 1b 全 N=6 的正式验证；下一阶段是 contract-first 的 Phase 2 half-matrix CUDA matvec。不要从头重复已经验收的 N=6 批次，也不要把现有结果扩大解释为 N=9/N=10、生产 eigencache 或物理结论。

## 2. 工作区、分支和运行环境

- 项目目录：`C:\Users\researcher\Documents\ChatGPT\fuzzy sphere × GPU`
- 当前开发分支：`codex/local-single-gpu-cuda-phase0`
- full-N=6 验收状态提交：`9a92cae`，提交信息 `docs: accept full N6 GPU repeat evidence`
- N=6 正式证据绑定的代码 HEAD：`c8eda0ed1546febb6920ce9023b15c51c7e6753b`
- Julia：`C:\Users\researcher\Documents\ChatGPT\fuzzy sphere技术学习\.runtime\julia-1.10.12\bin\julia.exe`
- 项目 depot：`C:\Users\researcher\Documents\ChatGPT\fuzzy sphere × GPU\.julia-depot`
- 关键版本：Julia 1.10.12、CUDA.jl 5.11.3、FuzzifiED 1.3.0、KrylovKit 0.10.4
- GPU：NVIDIA GeForce RTX 4070，正式证据 UUID `65517e0e-91cc-af26-b0a2-5bd65612972f`
- 默认 GPU 总占用硬门：`7372.8 MiB`，即 `7.2 GiB`

`R:` 曾是为绕开 Windows 非 ASCII 路径与 CUDA 编译器的兼容问题而创建的临时 `SUBST` 映射，现已解除，`R:` 不存在。所有源码和结果实体都保存在上述 C 盘项目目录。新工作不得依赖持久的 `R:` 映射；CUDA 编译优先使用 Julia `-g0`。若某次诊断确实需要临时路径映射，产物仍必须写回项目目录，并在该轮结束前解除映射。

开始新阶段前应执行：

```powershell
git status --short --branch
git log -3 --oneline --decorate
```

预期起点为包含本文档的最新干净 HEAD；`9a92cae` 必须位于其历史中。建议从当前 HEAD 创建新的 Phase 2 分支，例如：

```powershell
git switch -c codex/phase2-half-csc-cuda
```

## 3. 已完成工作

### 3.1 Phase 0：环境和上游 CUDA 基线

Phase 0 已完成并通过独立审查：

- 建立隔离 Julia 1.10.12 环境和项目本地 depot。
- 固定 CUDA.jl、FuzzifiED 和 KrylovKit 版本。
- 验证 `CUDA.functional() == true` 和 FuzzifiED CUDA extension 激活。
- 运行未修改的上游 Ising CUDA 示例。
- 完成 CPU/GPU/dense FP64 对照、两种初始化和三次 GPU 重复。
- 建立 7.2 GiB fail-closed 显存门、外部 `nvidia-smi` 遥测、收据、日志和哈希证据链。

Phase 0 独立验收目录：`results/20260907T164354424Z`。

### 3.2 Phase 1：O(5) 上游 scalar-CUDA 诊断

未修改的 FuzzifiED 1.3.0 `GetEigensystemCuda` 在 O(5) N=6 的正式门中失败：14 个 sector/初始化组合中有 7 个失败。失败包括 labelled-projector rank mismatch、精化后 Gram 正交性失败和 complete-prefix rank 不一致。

根因已经定位：上游 CUDA extension 从单个 `CuVector` 启动 scalar Krylov，并丢弃返回的部分 `ConvergenceInfo`。单向量 Krylov 不能可靠恢复重复本征值对应的完整简并子空间。这不是广义的 CUDA、Hamiltonian 构造或显存容量故障。

有效的有界子结论：

- N=4 七个扇区的基底、Hamiltonian 和逐列 CPU/CUDA FP64 `H*x` 对照通过。
- N=7 `00m` 的 128-state oversolve 得到 cutoff 以下完整的 95-state 子空间；第 96--98 态属于被整体排除的边界简并簇。

诊断文档：`docs/ai/phase1-upstream-scalar-diagnosis.md`。

### 3.3 Phase 1b：项目自有 BlockLanczos 适配器

已实现项目自有适配器，直接在 FuzzifiED 生成的 `CuSparseMatrixCSC` 上调用公开的 `KrylovKit.BlockLanczos`：

- 固定 FP64、block size 8、`tol=1e-8`、`qr_tol=1e-12`。
- 保留并验证完整 `ConvergenceInfo`。
- 禁止 CUDA scalar indexing、unified-memory fallback、host-compute fallback 和 cache I/O。
- GPU backend/cache identity 与 CPU 和上游 CUDA 分离。
- 对 cutoff 简并簇采用 complete-prefix 规则，禁止截断简并簇。
- 使用 (H/L^2/C_2) 残差、Gram、完整 labelled projector 和多进程重复性门。
- 每个正式 child 保存 CPU/GPU 的 published、raw 和 oversolve 六个二进制证据文件。
- 最终收据绑定 source manifest、Git、PID、GPU UUID、遥测、日志和所有二进制 SHA-256。

关键实现：

- `scripts/O5Phase1bBlockLanczos.jl`
- `scripts/O5Phase1bFullN6.jl`
- `scripts/run_phase1b_full_n6_repeats.ps1`
- `docs/ai/phase1b-full-n6-repeat-contract.json`
- `docs/ai/phase1b-full-n6-repeat-contract.md`

### 3.4 双重 refinement 缺陷及修复

第一次 full-N=6 运行完成了 42 个 child，但 sector 聚合失败。原因不是本征求解失败，而是聚合器对已经精化并发布的本征系统再次调用 `refine_eigensystem!`。简并子空间内部允许重新选基，因此第二次精化会改变向量 payload 和 projector 的细节。

提交 `c8eda0e` 完成修复：

- 从持久化的 pre-refinement raw/oversolve 证据重新确定完整 prefix。
- 只执行一次 refinement。
- 要求重建的 published values-and-vectors payload SHA-256 与正式 published binary 完全一致。
- 然后才比较完整 refinement report 和 labelled projector。
- 增加 raw-to-published 正向测试及伪造 published hash、raw-vector sign flip 等失败封闭测试。

## 4. 已接受的 full-N=6 正式结果

正式运行目录：

`results/phase1b-full-n6-repeats/20260909T104508831Z-e4674f31`

证据哈希：

| Artifact | SHA-256 |
|---|---|
| `phase1b_full_n6_repeat_receipt.json` | `d6820c996b4f473b694a1e2979f081f9241b3afcc8924e9104f73cf2a03147cd` |
| `phase1b_full_n6_repeat_aggregate.json` | `939e0b24b132ebbb6e2b43235dded9045f985c13a13f532cae3b9383f95223eb` |
| `launcher_source_manifest.json` | `ae26ae9aa9ef73550ede48f604204ef6436e387744c74f20d434ed6607bb6502` |
| `phase1b_full_n6_repeat_independent_review.md` | `2690532d4824bae2196b15f1bfdbdca3d431276c76f9d4d6ddef28615f580933` |

正式结果：

- 7 个冻结 N=6 sector。
- 两种初始化：`analytic` 和 `default_like`。
- 每种初始化三个独立 Julia 进程。
- 42/42 个 child receipt 成功。
- 7/7 个 sector aggregate 成功。
- 105/105 个 GPU 比较成功，其中 42 个 within-mode、63 个 cross-mode。
- 所有 failure 数组为空。
- 数值审查和证据链审查均为 **PASS**，无阻断项。
- 最终收据已在证据绑定提交上重新通过官方 validator。

主要门限：

| Gate | 最大观测值 | 上限 |
|---|---:|---:|
| Raw H residual | `9.816514099154676e-9` | `1e-6` |
| Raw Gram norm | `7.741560495537334e-12` | `1e-10` |
| Refined H residual | `3.6756270011385847e-9` | `1e-6` |
| Refined L² residual | `5.966113367531301e-7` | `1e-6` |
| Refined C₂ residual | `5.99115153556213e-7` | `1e-6` |
| Refined Gram operator norm | `2.5289794758977108e-12` | `1e-10` |
| CPU/GPU eigenvalue relative error | `8.881784197001252e-16` | `1e-8` |
| CPU/GPU labelled-projector sine | `4.712160915387242e-8` | `1e-6` |
| Repeat eigenvalue spread | `9.992007221626409e-16` | `1e-10` |
| Repeat labelled-projector sine | `5.3726900748371916e-8` | `1e-7` |

GPU 遥测：

- 所有 42 个 PID 和 invocation UUID 不同，GPU UUID 相同。
- 每个 child 至少有 96 个 target-PID-present 外部采样。
- 最大总 device used：`6092 MiB`。
- 显存上限：`7372.8 MiB`。
- 余量：`1280.8 MiB`。

原始机器 artifact 状态仍是合同规定的 `computed_unvalidated`；独立审查 Markdown 是接受结论，禁止为了改变状态而重写原始证据。

## 5. 当前 GPU 逻辑的真实边界

当前实现解决的是本征系统的数值可靠性，不是最终性能优化。当前数据流是：

```text
CPU 构造 basis、Hamiltonian 和初始 block
        │ 一次性 H2D
        ▼
GPU 保存完整 CuSparseMatrixCSC 和 Krylov vectors
        │ 多次 GPU SpMV、dot、norm、orthogonalization
        ▼
最终 eigenvectors D2H
        │
CPU 执行 residual、L²/C₂ 标签、简并修复和证据验证
```

因此当前版本不是每次 `H*x` 都搬运完整矩阵。矩阵和 Krylov 向量在 eigensolve 期间主要驻留在 GPU。它已经在完整简并子空间恢复、可重复性和可审计性上超过上游 scalar-CUDA，但尚未证明速度或显存架构优于 CPU/上游方案。

当前正式运行中，最长 GPU eigensolve 约 `41.299 s`，最长 CPU eigensolve 约 `3.267 s`。该批次是独立进程正确性测试，不是公平的性能 benchmark，包含小问题和 JIT 等影响；但它明确不支持“当前已经有 GPU 加速比”的说法。

完整物理流水线还包括 CPU basis/configuration、Hamiltonian 构造、(L^2/C_2) 标记、generator、投影、`K^\dagger K` 和 OPE contraction。尚无分相 profile 证明 `H*x` 占完整计算的绝对多数时间。

## 6. 已知问题和禁止扩大解释的范围

- 未修改的上游 FuzzifiED scalar-CUDA Phase 1 aggregate 仍是 **fail**；Phase 1b 不会追溯性地使它通过。
- monolithic legacy test 在更早的 120-dimensional synthetic GPU adapter guard 触发原生 `GPUCompiler` access violation。Focused replay tests、CUDA stdio/FP64/cuSPARSE/BlockLanczos smoke 和正式 full-N=6 运行均通过，但不得声称全套测试通过。
- 当前未验证 N>6 的 BlockLanczos 全扇区求解。
- 未授权 N=9/N=10 推断或本地完整 N=10 eigensolve。
- 未授权 production eigencache 发布或覆盖 CPU cache。
- 未实现 multi-GPU。
- 未实现或验收 half-CSC、streamed half-CSC、host-Krylov/GPU-matvec 或 matrix-free 后端。
- 未形成 GPU 采购结论；强 GPU 的成本判断必须基于端到端 benchmark，而不是峰值 FLOPS。

## 7. 下一阶段：Phase 2 contract-first half-matrix CUDA matvec

新聊天的第一项开发工作不是立即写大型 kernel，而是冻结 fail-closed Phase 2 合同、schema 和最小验收矩阵，然后实现 Phase 2A/2B proof-of-concept。

### 7.1 首个里程碑：统一 backend 接口

接口至少保留：

```julia
backend = :cpu
backend = :upstream_cuda
backend = :half_csc_cuda
backend = :streamed_half_csc_cuda
backend = :matrix_free_cuda
```

上游 full-CSC CUDA 必须永久保留为小规模 reference。新后端使用独立 backend、solver 和 cache identity。

### 7.2 resident mixed-index half-CSC PoC

第一版数据合同：

- `colptr::Vector{UInt64}`
- `rowid::Vector{UInt32}`
- `values::Vector{Float64}`，需要时扩展为 `ComplexF64`
- 保留 Hermitian/symmetric half-storage，不物化 `A+A'`
- `x` 和 `y` 保持 FP64
- 明确 diagonal 与 off-diagonal scatter 语义
- 所有 index narrowing 都必须有 overflow guard
- 第一版可使用 FP64 atomic 建立正确性基线，但不能自动成为生产实现

Phase 2 PoC 的正确性顺序：

1. 从小型显式对称矩阵建立 deterministic fixtures。
2. 验证 half-storage 到 full operator 的逐项精确对应。
3. 比较 CPU full CSC、上游 CUDA full CSC 和自定义 half-CSC 的 `H*x`。
4. 在 O(5) N=4 全扇区上做 exact/near-exact gate。
5. 在 N=6 七扇区上做 FP64 matvec gate。
6. 通过后才进入 N=7 大矩阵和 streamed tile。

冻结接受门：

| 项目 | 接受要求 |
|---|---:|
| 随机和边界向量 `H*x` 相对误差 | `<=1e-12` |
| Hermiticity bilinear defect | `<=1e-12` |
| index conversion | overflow guard；小规模逐项一致 |
| GPU 总占用 | `<=7.2 GiB` |
| fallback | 不允许未记录的 unified-memory/host fallback |
| precision | production-critical 路径 FP64 |

合同还应要求：独立 CPU oracle、source manifest、Git clean binding、GPU UUID、外部 PID-bound telemetry、setup/H2D/kernel/D2H 分相计时、JSON schema、fail-closed receipt 和独立审查。

### 7.3 第二个里程碑：streamed half-CSC

只有 resident PoC 通过后才实现：

- 以累计 nnz 切分 tile。
- pinned host buffers 与 device buffers 双缓冲。
- 传输 tile `k+1` 与执行 tile `k` 重叠。
- 比较 1/2/4/8 tile，结果必须处于 FP64 舍入包络且无系统漂移。
- 每个 tile 记录 checksum、nnz 边界、H2D、kernel、同步和峰值显存。
- 在真实或合成 N=10-like slab 上于 7.2 GiB 内稳定执行 100 次 `H*x`，不得出现显存增长或误差累积。

### 7.4 Phase 3：host-Krylov/GPU-matvec

这是后续阶段，不与 Phase 2 PoC 混在同一首个提交中。预期数据所有权：

- CPU：Krylov basis、locking、Rayleigh--Ritz、正交化、residual 和简并修复。
- GPU：half-matrix/tile、输入 `x`、输出 `y` 和有界 scratch。
- 每个 callback：一次 `x` H2D、一次 GPU `H*x`、一次 `y` D2H。

需要记录 H2D、kernel、D2H、CPU orthogonalization、Rayleigh--Ritz 和 total wall time。PCIe 通信可能抵消 GPU 优势，因此 resident、streamed 和 hybrid 三条路线必须用相同物理输入、精度和门限比较。

### 7.5 Phase 4/5 和硬件决策

- Phase 4 才研究 matrix-free GPU ranking/hash、term-driven transition 和 metadata 压缩。
- 本地 4070 只承担小 N 求解验证及 N=10-like matvec/内存合同，不运行完整 N=10 eigensolve。
- 本地门通过后才允许租用 A100 80GB 或 H200 做外部单卡 N=10 pilot。
- 只有端到端单次 N=10 `H*x` 明显快于现有 CPU `1.167 s` 基线并通过所有数值门，才启动小 `nev` eigensolve。
- 在 Phase 5 结果以前不作 GPU 服务器采购决定。

## 8. 新聊天的执行纪律

1. 使用 fuzzy sphere 项目技能和 `large-math-project-orchestrator`：`C:\Users\researcher\.codex\skills\large-math-project-orchestrator\SKILL.md`。
2. 先读取技能全文和技能要求的参考文件，再采取动作。
3. 先检查当前 Git 状态，从包含本文档的最新干净 HEAD 创建独立 Phase 2 分支，并确认 `9a92cae` 位于历史中。
4. 先写合同、schema、negative fixtures 和验收矩阵，再写 CUDA kernel。
5. 不修改 FuzzifiED package depot；项目适配代码放在本仓库。
6. 不覆盖现有 CPU cache，不读取/写入生产 eigencache。
7. 每项性能候选先通过 FP64 数值门，再讨论速度。
8. 所有正式计算必须 clean HEAD、内容寻址、外部遥测并独立审查。
9. 不重写已接受的 raw JSON/binary evidence；新审查或报告使用新文件。
10. 保留用户已有修改；禁止 destructive Git 操作。

建议新聊天的第一条指令：

> 阅读 `docs/ai/gpu-development-handoff-20260909.md`、`docs/ai/project-state.md`、`docs/ai/validation-state.md` 和 `O5_LOCAL_SINGLE_GPU_CUDA_DEVELOPMENT_PLAN_20260907.md`，使用 fuzzy sphere 项目技能与 `$large-math-project-orchestrator`。从包含交接文档的最新干净 HEAD 新建 `codex/phase2-half-csc-cuda` 分支，并确认提交 `9a92cae` 位于历史中。先冻结 Phase 2A/2B fail-closed 合同、schema、negative fixtures 和验收矩阵，再实现最小 FP64 mixed-index resident half-CSC CUDA `H*x` PoC。不得启动 N=9/N=10 eigensolve、生产 cache 或多 GPU 工作。

## 9. 权威文件索引

- 总体开发计划：`O5_LOCAL_SINGLE_GPU_CUDA_DEVELOPMENT_PLAN_20260907.md`
- 当前项目状态：`docs/ai/project-state.md`
- 当前验收状态：`docs/ai/validation-state.md`
- agent 路由记录：`docs/ai/agent-registry.json`
- 上游 scalar-CUDA 诊断：`docs/ai/phase1-upstream-scalar-diagnosis.md`
- Phase 1b pilot 诊断：`docs/ai/phase1b-pilot-diagnosis.md`
- full-N=6 合同：`docs/ai/phase1b-full-n6-repeat-contract.md`
- full-N=6 正式收据：`results/phase1b-full-n6-repeats/20260909T104508831Z-e4674f31/phase1b_full_n6_repeat_receipt.json`
- full-N=6 顶层汇总：`results/phase1b-full-n6-repeats/20260909T104508831Z-e4674f31/phase1b_full_n6_repeat_aggregate.json`
- full-N=6 独立验收：`results/phase1b-full-n6-repeats/20260909T104508831Z-e4674f31/phase1b_full_n6_repeat_independent_review.md`

## 10. 当前一句话状态

项目已经解决并独立验收了上游 single-vector CUDA 在 N=6 简并子空间恢复上的失败；下一步是在不放宽任何 FP64 物理门的前提下，把当前 full-CSC GPU matvec 替换为显存有界的 mixed-index half-CSC CUDA 后端，并用实测通信、kernel、CPU 正交化和端到端时间决定未来是否值得使用昂贵的大显存 GPU。
