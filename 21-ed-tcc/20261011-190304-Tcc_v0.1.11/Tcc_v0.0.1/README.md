# Tcc_v0.0.1 — Zhou SO(5) DQCP 的统一段算符库与通用 N 求谱

基线：`codex/zhou-v0.0.5`（645864c）合并 `codex/zhou-n11-cpu-opt`（3a66e5a）。
物理定义（H = H_den − g·H_pair、全局 C2 及奇偶 N 相位 −½(−1)^{N−1}、2+2 分段、(s_A,s_B,L) 块）
与 v0.0.5 冻结版逐字相同；FuzzifiED 包（673810c1）与 KrylovKit 文件未修改，新代码全部在 `src/`。

## 新增内容

| 文件 | 内容 |
|---|---|
| `src/model.jl` | 通用 N 的段空间参数、H/C2 项、g 无关模板与 `set_g!`；段基底单次读取校验（读入同时算 SHA，可选持久回执） |
| `src/seglib.jl` | **统一段算符库**：按（段空间、算符各 m 分量的精确内容、秩、sector 偏移）为键；H、C2、A/B 两段、各 (s_A,s_B) 组合共用；**分块并行构建器**：只算三角规则允许的角动量块、按列分块、Julia 任务并行（BLAS 单线程），不形成整块临时矩阵 |
| `src/exchange.jl` | 对角块 (s,s,L) 的段交换宇称：半长度约化空间、等距映射、约化作用 |
| `src/runner.jl` | 通用 N 求谱：段组合调度（末次使用后释放）、可选宇称分扇区、逐块原子检查点、H/C2 残差 |
| `src/matvec.jl` | 列分块负载均衡 matvec（实验：N11/N12 上未优于原内核，默认不用） |
| `src/fast_simplify.jl` | 可选：运行时启用分批 SimplifyTerms（默认关闭） |
| `test/t1..t4`, `bench/b1..b3` | 正确性与性能测试 |

## 验证（ResearchCluster，example-node-384-3）

见 `RESULTS.md`。

## v0.1.x（在 Tcc_v0.0.1 分支上逐项递增，tag `Tcc_v0.1.0` … `Tcc_v0.1.8`）

| 版本 | 内容 |
|---|---|
| v0.1.0 | 冻结已验证状态；`TCC_VERSION`；本地回归 `test/regress.jl`（N=4,5,6） |
| v0.1.1 | Lanczos 期间 BLAS 多线程（`solver_blas`，默认 16；算符作用内部仍强制 BLAS=1） |
| v0.1.2 | H/C2 残差与 C2 标签用块作用（`post_h`/`post_c`，按 `post_bytes` 分列）；检查点后台写入 |
| v0.1.3 | 段算符库按归一化内容共享，比例因子吸收进 CompOperator 通道系数（`segops_shared!`/`absorb!`）；KK 生成元项磁盘缓存；规范化摘要 |
| v0.1.4 | 生产宇称选择：`parity`=both/plus/minus，`parity_nev`、`block_nev` |
| v0.1.5 | 驻留开关 `residency`=all（N≤11 默认，可 `concurrency`>1 多块并发）/ pair（N≥12 默认，段空间拆成 bases+每段文件，同时最多 2 段常驻）/ minimal（H 与 C2 不同时常驻）；eig.ckpt 可续算复用 |
| v0.1.6 | `extend_targets` 迁到统一库：frontier 判据、逐步扩 k、独立种子复核、简并簇内 C2 对角化 |
| v0.1.7 | **统一入口** `bin/tcc.jl run.toml`：basis → spectrum → targets → kk → ope → summary；manifest、可续跑、物理配置冻结 |
| v0.1.8 | 跨平台规范哈希：`file_digest`/`tree_digest`（CRLF→LF、POSIX 路径按字节排序）、Python 孪生 `tools/canonical_hash.py`、`.gitattributes`、`git_commit()` |

### 统一入口

```
julia --project=<env> --threads=64 Tcc_v0.0.1/bin/tcc.jl run.toml            # 全部阶段
julia --project=<env> --threads=64 Tcc_v0.0.1/bin/tcc.jl run.toml kk ope     # 只跑指定阶段
julia --project=<env> --threads=64 Tcc_v0.0.1/bin/tcc.jl run.toml --force=summary
```

配置示例见 `configs/example_N6.toml`。输出目录内 `manifest.toml` 记录版本、代码树摘要、git commit、
配置摘要和每阶段状态/墙钟/峰值内存；已完成阶段自动跳过；同一输出目录换 N、g、块、nev、宇称等物理量会被拒绝。

### 重要约定：本征向量与段基底绑定

`BuildSegSpaces` 对简并多重态给出的基底取决于 `eigen()` 的任意选择，两次构建并不相同。
本征向量只在算出它的那份段基底里有意义：eig.ckpt 记录基底检查点的 SHA，targets/KK/OPE 使用前核对。
任何后处理都必须读取同一个 `segment_spaces.ckpt`（或其拆分存储），不能重新构建。

### 本地回归（每个版本）

```
julia --project=<env> --threads=10 Tcc_v0.0.1/test/regress.jl N out [golden_dir]     # N = 4,5,6
```

依次检查：段算符逐元素、18 块谱（含交换宇称）、驻留模式与并发、宇称选择、KK/Γ² 边、
归一化共享、KK 项缓存、target 窗口完整性、统一入口，以及与 v0.1.0 golden 的谱/C2/边比较。
