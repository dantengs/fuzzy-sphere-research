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
