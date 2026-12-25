# RELEASE NOTES - v0.2.0-unified-optimizations

## 1. 版本定位 (Release Overview)
本版本（v0.2.0）是对 `codex/fuzzy-sphere-physics-core-kimi-ds` 早期试验阶段所有分散优化进行全面收敛、重构与抽象的正式稳定发布版。
原始未经改动的基线代码已完整封存至 `legacy_code_backup_pre_gemini` 与只读分支 `baseline-legacy-archive` (Git Tag: `baseline-pre-gemini`)。

## 2. 核心架构与优化清单 (Implemented Optimizations)

### A. 求解器与滤波层 (FuzzySphereCore)
1. **StressAnchor (无显式 W 应力极小求解器)**:
   - 函数: `FuzzySphereCore.solve_stress_anchor(H, C2; mu=2.0, maxiter=350, tol=1e-12)`
   - 效益: 利用 [H, C2] = 0 的严格能级排斥，消除 N=10/11 应力扇区高达 240GB~2TB 的显式 W 投影矩阵，常驻内存压降 300 倍至 < 100 MB，误差 < 1e-15。
2. **FastChebyshev (轻量容差滤波)**:
   - 默认容差: `tol = 1e-9` (原 1e-12 / 1e-13)。
   - 效益: 滤波多项式阶数从 114 降至 80，全流程滤波耗时减少 28%~30%，主角度重叠度 1.0000000000。
3. **ChunkedChebyshev (分块双缓冲滤波)**:
   - 效益: chunk = 256 分块作用，消除 3 倍高维全量向量常驻，解除 N=10 滤波 OOM 风险。
4. **MemoryGovernance (模型无关内存治理抽象包)**:
   - 文件: `packages/FuzzySphereCore/src/memory.jl`
   - 组件: `ComputePhase` 状态机、`ScopedCache` 分片阶段缓存、`AbstractPhysicalSector` 脱壳特质、`MatrixBufferPool` 无碎片缓冲池。

### B. 物理模型层 (Models)
1. **RealNeutral (中性区纯实数化计算)**:
   - 模块: `O5Vector` (及通用中性扇区)
   - 开关: `real_arithmetic::Bool = true`
   - 效益: 仅使用 Float64 代替 ComplexF64，物理内存与 Matvec 带宽直接减半 (50%)。
2. **StrippedSector (DQCP 轻装扇区与原子缓存释放)**:
   - 模块: `SO5DQCP`
   - 机制: 生成 BlockTasks 后自动切断 `LazyTransitionTables` 庞大字典常驻引用，提供 `clear_atomic_caches!` 清理微观 9j 符号缓存。
   - 效益: N=8 组装后常驻内存由 84.58 MB 降至 0.0015 MB (-99.998%)，端到端峰值内存压降 32.7%，计算时间零膨胀。

### C. 调度与物理验证套件 (Tooling)
1. **Zen5-128P / 64P 物理核心绑定规范**:
   - 机制: Slurm `--hint=nomultithread` 禁用超线程 + `measure.py` 硬件拓扑亲和性，绑定 Socket 0 纯物理核心与近端内存，消除 NUMA 跨路争用。
2. **MultipletClassifier (SO(5) 多重态全自动分类器)**:
   - 文件: `tools/p2_multiplet_table.jl`
   - 效益: 自动识别 (1,0) 矢量与 (2,0) 张量多重态，验证跨扇区同态能级机器精度吻合。
3. **E2E-Verifier (端到端机器精度校验器)**:
   - 文件: `tools/compare_n8_e2e.py`
   - 效益: 自动对比 E0, alpha, delta_s, OPE 与 Golden Reference 在 <= 1e-14 极限内的吻合度。

## 3. 版本固定标识 (Release Version)
- **Tag**: `v0.2.0-unified-optimizations`
- **Branch**: `codex/fuzzy-sphere-physics-core-kimi-ds-gemini`
