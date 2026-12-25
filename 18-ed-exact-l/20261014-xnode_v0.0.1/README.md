# xnode v0.0.1 — 跨节点分块计算 阶段 0：划分规划器

`partition_plan.jl` 只读 Tcc 的复合空间与段算符的扇区连通结构（不建本征向量、不建段算符元素），
精确给出把一个 (sA,sB,L) 块分给 P 个 rank（rank = 一个 CPU 插槽）时，每个 rank 的
计算份额、向量份额、需要的段算符字节、通信量，以及给定 Krylov 维数时的内存。

依赖：Tcc v0.2.7（`TCC_SRC` 指向 `code_v027/v027/Tcc_v0.0.1/src/Tcc.jl`），集群 env.sh。

## 命令
```
julia --threads=8 partition_plan.jl skeleton N SRC skel/N.jls      # SRC: segment_spaces.ckpt | segment_split | build
julia --threads=8 partition_plan.jl plan skel/N.jls plan/N P=1,2,4,6,8 lmax=4 [blocks=s1_s1_L3,...] [alpha=0.25] [exchange=1]
julia --threads=8 partition_plan.jl validate N g P=2,3 L=0,1,2     # 小 N：与真实算符逐项对照
```
skeleton 只保留 sec/sec_modul/l_rng/l_lookup/ptr_st（N12 约十几 KB），之后 plan 不再读大文件。

## 模型
- tile = (目标通道 (isec,ich), part-1 列区间 J)，即 `matvec_plan` 的任务单位；Y[:,J] += c·A2·X·A1[J,:]ᵀ。
- tile 按 part-1 行块 (段扇区 s1, 多重态 l1) 成组；组的代价超过 alpha×(总代价/P) 时沿 J 切开。
  LPT 按 (代价份额 + 向量份额)/2 分给 rank。
- rank 拥有其 tile 的向量行（所有 Krylov 向量同一划分），只存 A1 的 J 行和 A2 的整行块（H 与 C2 共享库算符，按库键去重）。
- 对角块 (s,s,L) 且 exchange：只拥有/计算代表通道（偏移较小的一侧；自配对通道计一半向量）。
  X 对称的 x 经 H 后 y 仍 X 对称，reduce(y)[k] = √2·y[first[k]]（固定点为 y[i]），所以像通道不必计算。
- 每 rank 内存 = 算符 + 8D（展开后的完整 x）+ 8D_store（收集的约化 x）+ 3×本地向量 + k×本地向量。

## 输出
- `summary.tsv`：每块每个 P 的代价/向量不均衡、算符 P1 与每 rank 最大值、复制系数、
  targeted gather 与 allgather 量、固定内存、每 100 个 Krylov 向量的内存、k=100/225/450 时每 rank 内存。
- `ranks.tsv`：逐 rank 明细。`library.tsv`：库中每个段算符的字节。

## 验证（validate）
真实算符（SegLibrary + BuildCompOperator）与骨架算符：rowid/idel/mat9j/wklist 逐位相同；
总代价与 `matvec_plan` 相同；按划分逐 rank 用 `tcc_mul!` 只算自己的 tile，求和与完整作用相对误差 ≤1e-15；
对角块两个交换扇区都验证 “只算代表通道” 的约化结果。
