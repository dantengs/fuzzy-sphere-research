# Tcc KK 流程（基于 n11-cpu-opt production/code）

只改 `run_kk.jl` 两处，其余文件与 n11-cpu-opt（3a66e5a）逐字相同：
1. `shared_kk_segments`：生成元段算符改由 Tcc 统一段算符库构建（分块并行、按内容去重、可跨对复用）；PairContext 释放时同步释放库中对应段空间的算符。
2. `kk_overlaps`：源态按块（profile 键 `tcc_block`，默认全部）一次性作用 `Tcc.tcc_mul_block!`，再用 GEMM 投影到目标态；数组含义、检查（capture ≤ image norm）与原版相同。

等价性：`bench/b7_edges.jl` 在 N10/N11 的 (0,0) 组合上比较 KK 六条边与 Γ² 两条边的 overlaps/image_gram（原版 vs Tcc）。
注意：修改后 `code_sha` 改变，n11 流程中依赖旧代码哈希的检查点导入回执不再直接适用，需要新的导入或重算。
