# Tcc OPE/KK 后处理（基于 Zhou v0.0.5 n12_gstar tuned_postprocess.jl）

只改 `tuned_postprocess.jl` 的 `edge()`：KK 与 Γ² 边的段算符来自整个运行共享的 Tcc 段算符库，
源态按块（环境变量 `TCC_BLOCK`，默认 64 列）用 `Tcc.tcc_mul_block!` 作用；overlaps/image_gram 的含义与检查不变。
其余文件为 v0.0.5 原文件拷贝（行尾统一为 LF）。等价性见 `bench/b7_edges.jl`（RESULTS.md）。
