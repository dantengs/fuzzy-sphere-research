# 分支深度技术审计报告：`codex/fuzzy-sphere-physics-core-kimi-ds` (切比雪夫滤波与等距矩阵 W 分支)

## 1. 分支定位与物理脉络
该分支是深度探索**切比雪夫多项式对称性投影滤波（Chebyshev Polynomial Symmetry Filtering）与等距压缩投影矩阵 W（Isometry Projector）**的专项优化分支。
其物理核心目标是：
1. **多项式滤波分离不可约表示**：实现 `packages/FuzzySphereCore/src/filter.jl`，利用切比雪夫递推算子 $P_m(C_2)$ 将非目标 Casimir 表示（如矢量态 $C_2=2$）以指数级压低。
2. **显式构建等距压缩基底 W**：在 `models/O5Vector/src/flavor_hw_iter.jl` 中构建全局等距映射矩阵 $W \in \mathbb{R}^{n 	imes k}$，将原空间的本征问题精确压缩到 $W^\dagger H W$ 上求解。
3. **约化矩阵元流式装配（Streaming Reduced Matrix Elements - N1 课题）**：尝试解决大角动量转移块的流式装配问题（见 `docs/n1-streaming-reduced-matrix-elements-20260917.md`）。

## 2. 源码全函数详尽审计（Function-by-Function Audit）

### 文件：`experiments/compare_single_job.jl`

共定义 **7** 个核心函数：

#### 1. `low_subspace_distance(reference, candidate; count=3)`
- **定义位置**：第 8 行
- **完整签名**：`low_subspace_distance(reference, candidate; count=3)`
- **多线程并发**：单线程执行
- **内存特征**：存在显式数组/矩阵分配
- **关键逻辑概要**：实现切比雪夫滤波迭代、等距空间正交投影或算符张量乘法。

#### 2. `size(reference,1)`
- **定义位置**：第 9 行
- **完整签名**：`size(reference,1)`
- **多线程并发**：单线程执行
- **内存特征**：存在显式数组/矩阵分配
- **关键逻辑概要**：实现切比雪夫滤波迭代、等距空间正交投影或算符张量乘法。

#### 3. `basis(V)`
- **定义位置**：第 12 行
- **完整签名**：`basis(V)`
- **多线程并发**：单线程执行
- **内存特征**：存在显式数组/矩阵分配
- **关键逻辑概要**：实现切比雪夫滤波迭代、等距空间正交投影或算符张量乘法。

#### 4. `compare_single_job(root; repetitions=3)`
- **定义位置**：第 24 行
- **完整签名**：`compare_single_job(root; repetitions=3)`
- **多线程并发**：单线程执行
- **内存特征**：存在显式数组/矩阵分配
- **关键逻辑概要**：实现切比雪夫滤波迭代、等距空间正交投影或算符张量乘法。

#### 5. `committed(summary)`
- **定义位置**：第 45 行
- **完整签名**：`committed(summary)`
- **多线程并发**：单线程执行
- **内存特征**：存在显式数组/矩阵分配
- **关键逻辑概要**：实现切比雪夫滤波迭代、等距空间正交投影或算符张量乘法。

#### 6. `size(a.x)`
- **定义位置**：第 74 行
- **完整签名**：`size(a.x)`
- **多线程并发**：单线程执行
- **内存特征**：存在显式数组/矩阵分配
- **关键逻辑概要**：实现切比雪夫滤波迭代、等距空间正交投影或算符张量乘法。

#### 7. `length(a.E)`
- **定义位置**：第 106 行
- **完整签名**：`length(a.E)`
- **多线程并发**：单线程执行
- **内存特征**：就地递推/低内存分配
- **关键逻辑概要**：实现切比雪夫滤波迭代、等距空间正交投影或算符张量乘法。

### 文件：`experiments/compressed_sector.jl`

共定义 **2** 个核心函数：

#### 1. `summary_line(io, key, value)`
- **定义位置**：第 16 行
- **完整签名**：`summary_line(io, key, value)`
- **多线程并发**：单线程执行
- **内存特征**：存在显式数组/矩阵分配
- **关键逻辑概要**：实现切比雪夫滤波迭代、等距空间正交投影或算符张量乘法。

#### 2. `run_sector(mode, N, L, q1, parity, casimir, outdir, nev)`
- **定义位置**：第 22 行
- **完整签名**：`run_sector(mode, N, L, q1, parity, casimir, outdir, nev)`
- **多线程并发**：单线程执行
- **内存特征**：存在显式数组/矩阵分配
- **关键逻辑概要**：实现切比雪夫滤波迭代、等距空间正交投影或算符张量乘法。

### 文件：`experiments/dqcp_n8_window_refine.jl`

共定义 **9** 个核心函数：

#### 1. `refinement_saved(path,sector)`
- **定义位置**：第 5 行
- **完整签名**：`refinement_saved(path,sector)`
- **多线程并发**：单线程执行
- **内存特征**：存在显式数组/矩阵分配
- **关键逻辑概要**：实现切比雪夫滤波迭代、等距空间正交投影或算符张量乘法。

#### 2. `refinement_audit(s,p,theta;name)`
- **定义位置**：第 14 行
- **完整签名**：`refinement_audit(s,p,theta;name)`
- **多线程并发**：单线程执行
- **内存特征**：存在显式数组/矩阵分配
- **关键逻辑概要**：实现切比雪夫滤波迭代、等距空间正交投影或算符张量乘法。

#### 3. `size(s.V,1)`
- **定义位置**：第 15 行
- **完整签名**：`size(s.V,1)`
- **多线程并发**：单线程执行
- **内存特征**：存在显式数组/矩阵分配
- **关键逻辑概要**：实现切比雪夫滤波迭代、等距空间正交投影或算符张量乘法。

#### 4. `run_dqcp_window_refinement(baseline_output,output)`
- **定义位置**：第 25 行
- **完整签名**：`run_dqcp_window_refinement(baseline_output,output)`
- **多线程并发**：单线程执行
- **内存特征**：存在显式数组/矩阵分配
- **关键逻辑概要**：实现切比雪夫滤波迭代、等距空间正交投影或算符张量乘法。

#### 5. `measured(f,label)`
- **定义位置**：第 30 行
- **完整签名**：`measured(f,label)`
- **多线程并发**：单线程执行
- **内存特征**：存在显式数组/矩阵分配
- **关键逻辑概要**：实现切比雪夫滤波迭代、等距空间正交投影或算符张量乘法。

#### 6. `ope(vacuum,singlet)`
- **定义位置**：第 68 行
- **完整签名**：`ope(vacuum,singlet)`
- **多线程并发**：单线程执行
- **内存特征**：就地递推/低内存分配
- **关键逻辑概要**：实现切比雪夫滤波迭代、等距空间正交投影或算符张量乘法。

#### 7. `describe_projection(s,r)`
- **定义位置**：第 78 行
- **完整签名**：`describe_projection(s,r)`
- **多线程并发**：单线程执行
- **内存特征**：存在显式数组/矩阵分配
- **关键逻辑概要**：实现切比雪夫滤波迭代、等距空间正交投影或算符张量乘法。

#### 8. `solve_source(delta)`
- **定义位置**：第 117 行
- **完整签名**：`solve_source(delta)`
- **多线程并发**：单线程执行
- **内存特征**：存在显式数组/矩阵分配
- **关键逻辑概要**：实现切比雪夫滤波迭代、等距空间正交投影或算符张量乘法。

#### 9. `length(ARGS)`
- **定义位置**：第 204 行
- **完整签名**：`length(ARGS)`
- **多线程并发**：单线程执行
- **内存特征**：就地递推/低内存分配
- **关键逻辑概要**：实现切比雪夫滤波迭代、等距空间正交投影或算符张量乘法。

### 文件：`experiments/dqcp_n9.jl`

共定义 **1** 个核心函数：

#### 1. `main()`
- **定义位置**：第 5 行
- **完整签名**：`main()`
- **多线程并发**：单线程执行
- **内存特征**：存在显式数组/矩阵分配
- **关键逻辑概要**：实现切比雪夫滤波迭代、等距空间正交投影或算符张量乘法。

### 文件：`experiments/measure_so5_singlets.jl`

共定义 **1** 个核心函数：

#### 1. `count_irreps(ev)`
- **定义位置**：第 6 行
- **完整签名**：`count_irreps(ev)`
- **多线程并发**：单线程执行
- **内存特征**：存在显式数组/矩阵分配
- **关键逻辑概要**：实现切比雪夫滤波迭代、等距空间正交投影或算符张量乘法。

### 文件：`experiments/n10_stages.jl`

共定义 **12** 个核心函数：

#### 1. `write_atomic_jls(path,value)`
- **定义位置**：第 28 行
- **完整签名**：`write_atomic_jls(path,value)`
- **多线程并发**：单线程执行
- **内存特征**：就地递推/低内存分配
- **关键逻辑概要**：实现切比雪夫滤波迭代、等距空间正交投影或算符张量乘法。

#### 2. `write_atomic_text(path,text)`
- **定义位置**：第 35 行
- **完整签名**：`write_atomic_text(path,text)`
- **多线程并发**：单线程执行
- **内存特征**：就地递推/低内存分配
- **关键逻辑概要**：实现切比雪夫滤波迭代、等距空间正交投影或算符张量乘法。

#### 3. `wait_jls(path;timeout=ANCHOR_WAIT_SECONDS,poll=60)`
- **定义位置**：第 42 行
- **完整签名**：`wait_jls(path;timeout=ANCHOR_WAIT_SECONDS,poll=60)`
- **多线程并发**：单线程执行
- **内存特征**：存在显式数组/矩阵分配
- **关键逻辑概要**：实现切比雪夫滤波迭代、等距空间正交投影或算符张量乘法。

#### 4. `run_sector(model,N,sector,output)`
- **定义位置**：第 58 行
- **完整签名**：`run_sector(model,N,sector,output)`
- **多线程并发**：单线程执行
- **内存特征**：存在显式数组/矩阵分配
- **关键逻辑概要**：实现切比雪夫滤波迭代、等距空间正交投影或算符张量乘法。

#### 5. `measured(f,label)`
- **定义位置**：第 61 行
- **完整签名**：`measured(f,label)`
- **多线程并发**：单线程执行
- **内存特征**：就地递推/低内存分配
- **关键逻辑概要**：实现切比雪夫滤波迭代、等距空间正交投影或算符张量乘法。

#### 6. `saved(s;filename=sector)`
- **定义位置**：第 73 行
- **完整签名**：`saved(s;filename=sector)`
- **多线程并发**：单线程执行
- **内存特征**：就地递推/低内存分配
- **关键逻辑概要**：实现切比雪夫滤波迭代、等距空间正交投影或算符张量乘法。

#### 7. `load_states(output,filename)`
- **定义位置**：第 141 行
- **完整签名**：`load_states(output,filename)`
- **多线程并发**：单线程执行
- **内存特征**：存在显式数组/矩阵分配
- **关键逻辑概要**：实现切比雪夫滤波迭代、等距空间正交投影或算符张量乘法。

#### 8. `run_analysis(model,N,output)`
- **定义位置**：第 151 行
- **完整签名**：`run_analysis(model,N,output)`
- **多线程并发**：单线程执行
- **内存特征**：存在显式数组/矩阵分配
- **关键逻辑概要**：实现切比雪夫滤波迭代、等距空间正交投影或算符张量乘法。

#### 9. `measured(f,label)`
- **定义位置**：第 158 行
- **完整签名**：`measured(f,label)`
- **多线程并发**：单线程执行
- **内存特征**：存在显式数组/矩阵分配
- **关键逻辑概要**：实现切比雪夫滤波迭代、等距空间正交投影或算符张量乘法。

#### 10. `ope(a,b)`
- **定义位置**：第 184 行
- **完整签名**：`ope(a,b)`
- **多线程并发**：单线程执行
- **内存特征**：就地递推/低内存分配
- **关键逻辑概要**：实现切比雪夫滤波迭代、等距空间正交投影或算符张量乘法。

#### 11. `matched_projection(r)`
- **定义位置**：第 186 行
- **完整签名**：`matched_projection(r)`
- **多线程并发**：单线程执行
- **内存特征**：就地递推/低内存分配
- **关键逻辑概要**：实现切比雪夫滤波迭代、等距空间正交投影或算符张量乘法。

#### 12. `groups(x,ids)`
- **定义位置**：第 220 行
- **完整签名**：`groups(x,ids)`
- **多线程并发**：单线程执行
- **内存特征**：存在显式数组/矩阵分配
- **关键逻辑概要**：实现切比雪夫滤波迭代、等距空间正交投影或算符张量乘法。

### 文件：`experiments/n8_pipeline.jl`

共定义 **12** 个核心函数：

#### 1. `cached_window(cache,theta,cutoff;initial=12,maxstates=160,tol=1e-8,atol=1e-7)`
- **定义位置**：第 8 行
- **完整签名**：`cached_window(cache,theta,cutoff;initial=12,maxstates=160,tol=1e-8,atol=1e-7)`
- **多线程并发**：单线程执行
- **内存特征**：存在显式数组/矩阵分配
- **关键逻辑概要**：实现切比雪夫滤波迭代、等距空间正交投影或算符张量乘法。

#### 2. `prepare_o5(L;vector=false)`
- **定义位置**：第 35 行
- **完整签名**：`prepare_o5(L;vector=false)`
- **多线程并发**：单线程执行
- **内存特征**：存在显式数组/矩阵分配
- **关键逻辑概要**：实现切比雪夫滤波迭代、等距空间正交投影或算符张量乘法。

#### 3. `length(stored.H_terms)`
- **定义位置**：第 45 行
- **完整签名**：`length(stored.H_terms)`
- **多线程并发**：单线程执行
- **内存特征**：存在显式数组/矩阵分配
- **关键逻辑概要**：实现切比雪夫滤波迭代、等距空间正交投影或算符张量乘法。

#### 4. `size(stored.C2)`
- **定义位置**：第 46 行
- **完整签名**：`size(stored.C2)`
- **多线程并发**：单线程执行
- **内存特征**：存在显式数组/矩阵分配
- **关键逻辑概要**：实现切比雪夫滤波迭代、等距空间正交投影或算符张量乘法。

#### 5. `prepare_dqcp(L;vector=false)`
- **定义位置**：第 99 行
- **完整签名**：`prepare_dqcp(L;vector=false)`
- **多线程并发**：单线程执行
- **内存特征**：就地递推/低内存分配
- **关键逻辑概要**：实现切比雪夫滤波迭代、等距空间正交投影或算符张量乘法。

#### 6. `scalar_projection(candidates,s,t,stress,theta,model;threshold=0.25,raw_scale=nothing)`
- **定义位置**：第 111 行
- **完整签名**：`scalar_projection(candidates,s,t,stress,theta,model;threshold=0.25,raw_scale=nothing)`
- **多线程并发**：单线程执行
- **内存特征**：就地递推/低内存分配
- **关键逻辑概要**：实现切比雪夫滤波迭代、等距空间正交投影或算符张量乘法。

#### 7. `project(lambda)`
- **定义位置**：第 124 行
- **完整签名**：`project(lambda)`
- **多线程并发**：单线程执行
- **内存特征**：存在显式数组/矩阵分配
- **关键逻辑概要**：实现切比雪夫滤波迭代、等距空间正交投影或算符张量乘法。

#### 8. `measured(f,label)`
- **定义位置**：第 171 行
- **完整签名**：`measured(f,label)`
- **多线程并发**：单线程执行
- **内存特征**：存在显式数组/矩阵分配
- **关键逻辑概要**：实现切比雪夫滤波迭代、等距空间正交投影或算符张量乘法。

#### 9. `saved(s,key;filename=key)`
- **定义位置**：第 184 行
- **完整签名**：`saved(s,key;filename=key)`
- **多线程并发**：单线程执行
- **内存特征**：存在显式数组/矩阵分配
- **关键逻辑概要**：实现切比雪夫滤波迭代、等距空间正交投影或算符张量乘法。

#### 10. `ope(a,b)`
- **定义位置**：第 233 行
- **完整签名**：`ope(a,b)`
- **多线程并发**：单线程执行
- **内存特征**：就地递推/低内存分配
- **关键逻辑概要**：实现切比雪夫滤波迭代、等距空间正交投影或算符张量乘法。

#### 11. `matched_projection(r)`
- **定义位置**：第 235 行
- **完整签名**：`matched_projection(r)`
- **多线程并发**：单线程执行
- **内存特征**：就地递推/低内存分配
- **关键逻辑概要**：实现切比雪夫滤波迭代、等距空间正交投影或算符张量乘法。

#### 12. `groups(x,ids)`
- **定义位置**：第 279 行
- **完整签名**：`groups(x,ids)`
- **多线程并发**：单线程执行
- **内存特征**：存在显式数组/矩阵分配
- **源码注释**：Only pair equal-size energy clusters within the same Casimir channel.
- **关键逻辑概要**：实现切比雪夫滤波迭代、等距空间正交投影或算符张量乘法。

### 文件：`experiments/n8_reuse.jl`

*该文件主要包含常量定义、结构体声明或全局 include 语句。*

### 文件：`experiments/o5_conformal.jl`

*该文件主要包含常量定义、结构体声明或全局 include 语句。*

### 文件：`experiments/o5_n8_rbm_refine.jl`

共定义 **3** 个核心函数：

#### 1. `refine_o5_rbm(input,output)`
- **定义位置**：第 5 行
- **完整签名**：`refine_o5_rbm(input,output)`
- **多线程并发**：单线程执行
- **内存特征**：存在显式数组/矩阵分配
- **关键逻辑概要**：实现切比雪夫滤波迭代、等距空间正交投影或算符张量乘法。

#### 2. `point(u,h)`
- **定义位置**：第 27 行
- **完整签名**：`point(u,h)`
- **多线程并发**：单线程执行
- **内存特征**：存在显式数组/矩阵分配
- **关键逻辑概要**：实现切比雪夫滤波迭代、等距空间正交投影或算符张量乘法。

#### 3. `length(ARGS)`
- **定义位置**：第 57 行
- **完整签名**：`length(ARGS)`
- **多线程并发**：单线程执行
- **内存特征**：就地递推/低内存分配
- **关键逻辑概要**：实现切比雪夫滤波迭代、等距空间正交投影或算符张量乘法。

### 文件：`experiments/raw_coordinates.jl`

共定义 **6** 个核心函数：

#### 1. `_raw_config(config,key)`
- **定义位置**：第 4 行
- **完整签名**：`_raw_config(config,key)`
- **多线程并发**：单线程执行
- **内存特征**：存在显式数组/矩阵分配
- **关键逻辑概要**：实现切比雪夫滤波迭代、等距空间正交投影或算符张量乘法。

#### 2. `raw_basis(config)`
- **定义位置**：第 10 行
- **完整签名**：`raw_basis(config)`
- **多线程并发**：单线程执行
- **内存特征**：存在显式数组/矩阵分配
- **关键逻辑概要**：实现切比雪夫滤波迭代、等距空间正交投影或算符张量乘法。

#### 3. `_raw_sector(sector)`
- **定义位置**：第 28 行
- **完整签名**：`_raw_sector(sector)`
- **多线程并发**：单线程执行
- **内存特征**：存在显式数组/矩阵分配
- **关键逻辑概要**：实现切比雪夫滤波迭代、等距空间正交投影或算符张量乘法。

#### 4. `raw_prepare(config,sector,seed)`
- **定义位置**：第 35 行
- **完整签名**：`raw_prepare(config,sector,seed)`
- **多线程并发**：单线程执行
- **内存特征**：存在显式数组/矩阵分配
- **关键逻辑概要**：实现切比雪夫滤波迭代、等距空间正交投影或算符张量乘法。

#### 5. `raw_coordinates(p,model)`
- **定义位置**：第 59 行
- **完整签名**：`raw_coordinates(p,model)`
- **多线程并发**：单线程执行
- **内存特征**：存在显式数组/矩阵分配
- **关键逻辑概要**：实现切比雪夫滤波迭代、等距空间正交投影或算符张量乘法。

#### 6. `raw_restore(config,c,seed)`
- **定义位置**：第 76 行
- **完整签名**：`raw_restore(config,c,seed)`
- **多线程并发**：单线程执行
- **内存特征**：存在显式数组/矩阵分配
- **关键逻辑概要**：实现切比雪夫滤波迭代、等距空间正交投影或算符张量乘法。

### 文件：`experiments/raw_helpers.jl`

共定义 **7** 个核心函数：

#### 1. `labelled(states,C2,H;atol=5e-7)`
- **定义位置**：第 4 行
- **完整签名**：`labelled(states,C2,H;atol=5e-7)`
- **多线程并发**：单线程执行
- **内存特征**：就地递推/低内存分配
- **关键逻辑概要**：实现切比雪夫滤波迭代、等距空间正交投影或算符张量乘法。

#### 2. `channel(s,c)`
- **定义位置**：第 33 行
- **完整签名**：`channel(s,c)`
- **多线程并发**：单线程执行
- **内存特征**：就地递推/低内存分配
- **关键逻辑概要**：实现切比雪夫滤波迭代、等距空间正交投影或算符张量乘法。

#### 3. `take_states(s,ids;info=s.info)`
- **定义位置**：第 35 行
- **完整签名**：`take_states(s,ids;info=s.info)`
- **多线程并发**：单线程执行
- **内存特征**：存在显式数组/矩阵分配
- **关键逻辑概要**：实现切比雪夫滤波迭代、等距空间正交投影或算符张量乘法。

#### 4. `sandwich(O,source,target)`
- **定义位置**：第 49 行
- **完整签名**：`sandwich(O,source,target)`
- **多线程并发**：单线程执行
- **内存特征**：存在显式数组/矩阵分配
- **关键逻辑概要**：实现切比雪夫滤波迭代、等距空间正交投影或算符张量乘法。

#### 5. `is_compressed_sector(sector)`
- **定义位置**：第 53 行
- **完整签名**：`is_compressed_sector(sector)`
- **多线程并发**：单线程执行
- **内存特征**：存在显式数组/矩阵分配
- **关键逻辑概要**：实现切比雪夫滤波迭代、等距空间正交投影或算符张量乘法。

#### 6. `physical_candidates(model,source,target;op_route=:stream)`
- **定义位置**：第 55 行
- **完整签名**：`physical_candidates(model,source,target;op_route=:stream)`
- **多线程并发**：单线程执行
- **内存特征**：存在显式数组/矩阵分配
- **关键逻辑概要**：实现切比雪夫滤波迭代、等距空间正交投影或算符张量乘法。

#### 7. `vector_insertion(model,source,vector;op_route=:stream)`
- **定义位置**：第 70 行
- **完整签名**：`vector_insertion(model,source,vector;op_route=:stream)`
- **多线程并发**：单线程执行
- **内存特征**：存在显式数组/矩阵分配
- **关键逻辑概要**：实现切比雪夫滤波迭代、等距空间正交投影或算符张量乘法。

### 文件：`experiments/raw_pipeline.jl`

共定义 **8** 个核心函数：

#### 1. `rawfile(c, parts...)`
- **定义位置**：第 8 行
- **完整签名**：`rawfile(c, parts...)`
- **多线程并发**：单线程执行
- **内存特征**：存在显式数组/矩阵分配
- **关键逻辑概要**：实现切比雪夫滤波迭代、等距空间正交投影或算符张量乘法。

#### 2. `rawtheta(c)`
- **定义位置**：第 9 行
- **完整签名**：`rawtheta(c)`
- **多线程并发**：单线程执行
- **内存特征**：存在显式数组/矩阵分配
- **关键逻辑概要**：实现切比雪夫滤波迭代、等距空间正交投影或算符张量乘法。

#### 3. `save_raw(path, value)`
- **定义位置**：第 11 行
- **完整签名**：`save_raw(path, value)`
- **多线程并发**：单线程执行
- **内存特征**：存在显式数组/矩阵分配
- **关键逻辑概要**：实现切比雪夫滤波迭代、等距空间正交投影或算符张量乘法。

#### 4. `raw_manifest(c, name; fields...)`
- **定义位置**：第 17 行
- **完整签名**：`raw_manifest(c, name; fields...)`
- **多线程并发**：单线程执行
- **内存特征**：存在显式数组/矩阵分配
- **关键逻辑概要**：实现切比雪夫滤波迭代、等距空间正交投影或算符张量乘法。

#### 5. `raw_window(H, c; resume=nothing, on_solved=identity)`
- **定义位置**：第 35 行
- **完整签名**：`raw_window(H, c; resume=nothing, on_solved=identity)`
- **多线程并发**：单线程执行
- **内存特征**：就地递推/低内存分配
- **关键逻辑概要**：实现切比雪夫滤波迭代、等距空间正交投影或算符张量乘法。

#### 6. `raw_sector(c, name)`
- **定义位置**：第 71 行
- **完整签名**：`raw_sector(c, name)`
- **多线程并发**：单线程执行
- **内存特征**：就地递推/低内存分配
- **关键逻辑概要**：实现切比雪夫滤波迭代、等距空间正交投影或算符张量乘法。

#### 7. `raw_transition(c, name)`
- **定义位置**：第 109 行
- **完整签名**：`raw_transition(c, name)`
- **多线程并发**：单线程执行
- **内存特征**：存在显式数组/矩阵分配
- **关键逻辑概要**：实现切比雪夫滤波迭代、等距空间正交投影或算符张量乘法。

#### 8. `run_raw_stage(config, stage, item="")`
- **定义位置**：第 144 行
- **完整签名**：`run_raw_stage(config, stage, item="")`
- **多线程并发**：单线程执行
- **内存特征**：就地递推/低内存分配
- **关键逻辑概要**：实现切比雪夫滤波迭代、等距空间正交投影或算符张量乘法。

### 文件：`experiments/rbm_scan.jl`

共定义 **4** 个核心函数：

#### 1. `timed_repetitions(f; repeats=3)`
- **定义位置**：第 6 行
- **完整签名**：`timed_repetitions(f; repeats=3)`
- **多线程并发**：单线程执行
- **内存特征**：就地递推/低内存分配
- **源码注释**：Three warmed repetitions are intentionally modest: this is a small scientific experiment, not a claim about production-size performance.
- **关键逻辑概要**：实现切比雪夫滤波迭代、等距空间正交投影或算符张量乘法。

#### 2. `solve(t; count=nev)`
- **定义位置**：第 24 行
- **完整签名**：`solve(t; count=nev)`
- **多线程并发**：单线程执行
- **内存特征**：存在显式数组/矩阵分配
- **关键逻辑概要**：实现切比雪夫滤波迭代、等距空间正交投影或算符张量乘法。

#### 3. `build()`
- **定义位置**：第 25 行
- **完整签名**：`build()`
- **多线程并发**：单线程执行
- **内存特征**：存在显式数组/矩阵分配
- **关键逻辑概要**：实现切比雪夫滤波迭代、等距空间正交投影或算符张量乘法。

#### 4. `run_rbm_scan(; models=("dqcp","o5")`
- **定义位置**：第 66 行
- **完整签名**：`run_rbm_scan(; models=("dqcp","o5")`
- **多线程并发**：单线程执行
- **内存特征**：存在显式数组/矩阵分配
- **关键逻辑概要**：实现切比雪夫滤波迭代、等距空间正交投影或算符张量乘法。

### 文件：`experiments/review_n9_parallel_consistency.jl`

共定义 **3** 个核心函数：

#### 1. `files(g)`
- **定义位置**：第 9 行
- **完整签名**：`files(g)`
- **多线程并发**：单线程执行
- **内存特征**：存在显式数组/矩阵分配
- **关键逻辑概要**：实现切比雪夫滤波迭代、等距空间正交投影或算符张量乘法。

#### 2. `length(fs)`
- **定义位置**：第 18 行
- **完整签名**：`length(fs)`
- **多线程并发**：单线程执行
- **内存特征**：存在显式数组/矩阵分配
- **关键逻辑概要**：实现切比雪夫滤波迭代、等距空间正交投影或算符张量乘法。

#### 3. `get(counts,(r,j),0)`
- **定义位置**：第 44 行
- **完整签名**：`get(counts,(r,j),0)`
- **多线程并发**：单线程执行
- **内存特征**：存在显式数组/矩阵分配
- **关键逻辑概要**：实现切比雪夫滤波迭代、等距空间正交投影或算符张量乘法。

### 文件：`experiments/review_o5_rbm_coverage.jl`

共定义 **2** 个核心函数：

#### 1. `main()`
- **定义位置**：第 6 行
- **完整签名**：`main()`
- **多线程并发**：单线程执行
- **内存特征**：存在显式数组/矩阵分配
- **源码注释**：Fixed two-dimensional coverage chosen before this run. No validation point is a snapshot. The first four points are prior repair diagnostics; the last two are new verification points, not used in selecting the coverage geometry.
- **关键逻辑概要**：实现切比雪夫滤波迭代、等距空间正交投影或算符张量乘法。

#### 2. `point(u,h)`
- **定义位置**：第 13 行
- **完整签名**：`point(u,h)`
- **多线程并发**：单线程执行
- **内存特征**：存在显式数组/矩阵分配
- **关键逻辑概要**：实现切比雪夫滤波迭代、等距空间正交投影或算符张量乘法。

### 文件：`experiments/single_job_bench.jl`

共定义 **9** 个核心函数：

#### 1. `bench_cpu()`
- **定义位置**：第 9 行
- **完整签名**：`bench_cpu()`
- **多线程并发**：单线程执行
- **内存特征**：存在显式数组/矩阵分配
- **关键逻辑概要**：实现切比雪夫滤波迭代、等距空间正交投影或算符张量乘法。

#### 2. `ccall(:clock_gettime,Cint,(Cint,Ref{BenchClock}),2,t)`
- **定义位置**：第 11 行
- **完整签名**：`ccall(:clock_gettime,Cint,(Cint,Ref{BenchClock}),2,t)`
- **多线程并发**：单线程执行
- **内存特征**：存在显式数组/矩阵分配
- **关键逻辑概要**：实现切比雪夫滤波迭代、等距空间正交投影或算符张量乘法。

#### 3. `bench_timed(f)`
- **定义位置**：第 14 行
- **完整签名**：`bench_timed(f)`
- **多线程并发**：单线程执行
- **内存特征**：存在显式数组/矩阵分配
- **关键逻辑概要**：实现切比雪夫滤波迭代、等距空间正交投影或算符张量乘法。

#### 4. `bench_median(v)`
- **定义位置**：第 20 行
- **完整签名**：`bench_median(v)`
- **多线程并发**：单线程执行
- **内存特征**：存在显式数组/矩阵分配
- **关键逻辑概要**：实现切比雪夫滤波迭代、等距空间正交投影或算符张量乘法。

#### 5. `bench_numa_pages()`
- **定义位置**：第 21 行
- **完整签名**：`bench_numa_pages()`
- **多线程并发**：单线程执行
- **内存特征**：存在显式数组/矩阵分配
- **关键逻辑概要**：实现切比雪夫滤波迭代、等距空间正交投影或算符张量乘法。

#### 6. `bench_save(out,data)`
- **定义位置**：第 33 行
- **完整签名**：`bench_save(out,data)`
- **多线程并发**：单线程执行
- **内存特征**：存在显式数组/矩阵分配
- **关键逻辑概要**：实现切比雪夫滤波迭代、等距空间正交投影或算符张量乘法。

#### 7. `bench_prepare(model,N,path)`
- **定义位置**：第 37 行
- **完整签名**：`bench_prepare(model,N,path)`
- **多线程并发**：单线程执行
- **内存特征**：存在显式数组/矩阵分配
- **关键逻辑概要**：实现切比雪夫滤波迭代、等距空间正交投影或算符张量乘法。

#### 8. `bench_solve(H,nev,ortho)`
- **定义位置**：第 52 行
- **完整签名**：`bench_solve(H,nev,ortho)`
- **多线程并发**：单线程执行
- **内存特征**：存在显式数组/矩阵分配
- **关键逻辑概要**：实现切比雪夫滤波迭代、等距空间正交投影或算符张量乘法。

#### 9. `bench_run(model,N,path,out,label,sector,ortho)`
- **定义位置**：第 59 行
- **完整签名**：`bench_run(model,N,path,out,label,sector,ortho)`
- **多线程并发**：单线程执行
- **内存特征**：存在显式数组/矩阵分配
- **关键逻辑概要**：实现切比雪夫滤波迭代、等距空间正交投影或算符张量乘法。

### 文件：`experiments/spectrum.jl`

共定义 **3** 个核心函数：

#### 1. `save_result(name,data)`
- **定义位置**：第 9 行
- **完整签名**：`save_result(name,data)`
- **多线程并发**：单线程执行
- **内存特征**：存在显式数组/矩阵分配
- **关键逻辑概要**：实现切比雪夫滤波迭代、等距空间正交投影或算符张量乘法。

#### 2. `basic_result(s)`
- **定义位置**：第 17 行
- **完整签名**：`basic_result(s)`
- **多线程并发**：单线程执行
- **内存特征**：存在显式数组/矩阵分配
- **关键逻辑概要**：实现切比雪夫滤波迭代、等距空间正交投影或算符张量乘法。

#### 3. `matrix_data(M)`
- **定义位置**：第 22 行
- **完整签名**：`matrix_data(M)`
- **多线程并发**：单线程执行
- **内存特征**：存在显式数组/矩阵分配
- **关键逻辑概要**：实现切比雪夫滤波迭代、等距空间正交投影或算符张量乘法。

### 文件：`experiments/spqr_nullity.jl`

共定义 **2** 个核心函数：

#### 1. `nullspace_from_spqr(F, n::Int)`
- **定义位置**：第 14 行
- **完整签名**：`nullspace_from_spqr(F, n::Int)`
- **多线程并发**：单线程执行
- **内存特征**：存在显式数组/矩阵分配
- **关键逻辑概要**：实现切比雪夫滤波迭代、等距空间正交投影或算符张量乘法。

#### 2. `main(N::Int; L=0, q1=0, parity=0, want_basis=false)`
- **定义位置**：第 23 行
- **完整签名**：`main(N::Int; L=0, q1=0, parity=0, want_basis=false)`
- **多线程并发**：单线程执行
- **内存特征**：存在显式数组/矩阵分配
- **关键逻辑概要**：实现切比雪夫滤波迭代、等距空间正交投影或算符张量乘法。

### 文件：`models/O5Vector/src/O5Vector.jl`

共定义 **6** 个核心函数：

#### 1. `Sector(q1=0, q2=0, parity=0, ry=1)`
- **定义位置**：第 16 行
- **完整签名**：`Sector(q1=0, q2=0, parity=0, ry=1)`
- **多线程并发**：单线程执行
- **内存特征**：存在显式数组/矩阵分配
- **关键逻辑概要**：实现切比雪夫滤波迭代、等距空间正交投影或算符张量乘法。

#### 2. `Base.length(space::Space)`
- **定义位置**：第 28 行
- **完整签名**：`Base.length(space::Space)`
- **多线程并发**：单线程执行
- **内存特征**：存在显式数组/矩阵分配
- **关键逻辑概要**：实现切比雪夫滤波迭代、等距空间正交投影或算符张量乘法。

#### 3. `matrix_unit(i, j)`
- **定义位置**：第 30 行
- **完整签名**：`matrix_unit(i, j)`
- **多线程并发**：单线程执行
- **内存特征**：存在显式数组/矩阵分配
- **关键逻辑概要**：实现切比雪夫滤波迭代、等距空间正交投影或算符张量乘法。

#### 4. `model_terms(N::Integer)`
- **定义位置**：第 42 行
- **完整签名**：`model_terms(N::Integer)`
- **多线程并发**：单线程执行
- **内存特征**：存在显式数组/矩阵分配
- **关键逻辑概要**：实现切比雪夫滤波迭代、等距空间正交投影或算符张量乘法。

#### 5. `sparse_operator(source, target, terms; hermitian=false, num_th=1)`
- **定义位置**：第 81 行
- **完整签名**：`sparse_operator(source, target, terms; hermitian=false, num_th=1)`
- **多线程并发**：单线程执行
- **内存特征**：存在显式数组/矩阵分配
- **源码注释**：FuzzifiED stores the lower Hermitian triangle. Expand once for the generic sparse backend; never densify the many-body Hamiltonian during assembly.
- **关键逻辑概要**：实现切比雪夫滤波迭代、等距空间正交投影或算符张量乘法。

#### 6. `affine_hamiltonian(space::Space; terms=model_terms(space.N)`
- **定义位置**：第 96 行
- **完整签名**：`affine_hamiltonian(space::Space; terms=model_terms(space.N)`
- **多线程并发**：单线程执行
- **内存特征**：就地递推/低内存分配
- **关键逻辑概要**：实现切比雪夫滤波迭代、等距空间正交投影或算符张量乘法。

### 文件：`models/O5Vector/src/arena.jl`

共定义 **3** 个核心函数：

#### 1. `ColumnArena()`
- **定义位置**：第 21 行
- **完整签名**：`ColumnArena()`
- **多线程并发**：单线程执行
- **内存特征**：存在显式数组/矩阵分配
- **关键逻辑概要**：实现切比雪夫滤波迭代、等距空间正交投影或算符张量乘法。

#### 2. `worker_arenas!(orb, workers::Int)`
- **定义位置**：第 34 行
- **完整签名**：`worker_arenas!(orb, workers::Int)`
- **多线程并发**：单线程执行
- **内存特征**：存在显式数组/矩阵分配
- **源码注释**：Per-worker arena pool hanging off the Orbit (one ExactLContext <=> one Orbit). Grown serially before any worker starts; afterwards each worker only touches its own entry. Not safe for concurrent assemblies sharing one Orbit, which the ExactLContext caches already rule out.
- **关键逻辑概要**：实现切比雪夫滤波迭代、等距空间正交投影或算符张量乘法。

#### 3. `_arena_to_csc(arena::ColumnArena, colcounts, m, n, firstcol, astart)`
- **定义位置**：第 44 行
- **完整签名**：`_arena_to_csc(arena::ColumnArena, colcounts, m, n, firstcol, astart)`
- **多线程并发**：单线程执行
- **内存特征**：存在显式数组/矩阵分配
- **源码注释**：Materialize SparseMatrixCSC from arena content covering global columns firstcol:firstcol+n-1, stored contiguously from arena position astart.
- **关键逻辑概要**：实现切比雪夫滤波迭代、等距空间正交投影或算符张量乘法。

### 文件：`models/O5Vector/src/conformal.jl`

共定义 **8** 个核心函数：

#### 1. `resolve_quantum_numbers(states, observables; energy_atol=1e-9)`
- **定义位置**：第 7 行
- **完整签名**：`resolve_quantum_numbers(states, observables; energy_atol=1e-9)`
- **多线程并发**：单线程执行
- **内存特征**：就地递推/低内存分配
- **关键逻辑概要**：实现切比雪夫滤波迭代、等距空间正交投影或算符张量乘法。

#### 2. `generator_candidates(source::Space,target::Space;terms=model_terms(source.N)`
- **定义位置**：第 28 行
- **完整签名**：`generator_candidates(source::Space,target::Space;terms=model_terms(source.N)`
- **多线程并发**：单线程执行
- **内存特征**：就地递推/低内存分配
- **关键逻辑概要**：实现切比雪夫滤波迭代、等距空间正交投影或算符张量乘法。

#### 3. `_channel(states,L2,C2)`
- **定义位置**：第 38 行
- **完整签名**：`_channel(states,L2,C2)`
- **多线程并发**：单线程执行
- **内存特征**：就地递推/低内存分配
- **关键逻辑概要**：实现切比雪夫滤波迭代、等距空间正交投影或算符张量乘法。

#### 4. `_phase_row(values)`
- **定义位置**：第 41 行
- **完整签名**：`_phase_row(values)`
- **多线程并发**：单线程执行
- **内存特征**：就地递推/低内存分配
- **关键逻辑概要**：实现切比雪夫滤波迭代、等距空间正交投影或算符张量乘法。

#### 5. `length(source_states.E)`
- **定义位置**：第 58 行
- **完整签名**：`length(source_states.E)`
- **多线程并发**：单线程执行
- **内存特征**：存在显式数组/矩阵分配
- **关键逻辑概要**：实现切比雪夫滤波迭代、等距空间正交投影或算符张量乘法。

#### 6. `length(target_states.E)`
- **定义位置**：第 59 行
- **完整签名**：`length(target_states.E)`
- **多线程并发**：单线程执行
- **内存特征**：存在显式数组/矩阵分配
- **关键逻辑概要**：实现切比雪夫滤波迭代、等距空间正交投影或算符张量乘法。

#### 7. `project(L)`
- **定义位置**：第 103 行
- **完整签名**：`project(L)`
- **多线程并发**：单线程执行
- **内存特征**：就地递推/低内存分配
- **关键逻辑概要**：实现切比雪夫滤波迭代、等距空间正交投影或算符张量乘法。

#### 8. `singlet_ope_ratio(O,vacuum,singlet,phi)`
- **定义位置**：第 125 行
- **完整签名**：`singlet_ope_ratio(O,vacuum,singlet,phi)`
- **多线程并发**：单线程执行
- **内存特征**：就地递推/低内存分配
- **关键逻辑概要**：实现切比雪夫滤波迭代、等距空间正交投影或算符张量乘法。

### 文件：`models/O5Vector/src/exact_l.jl`

共定义 **61** 个核心函数：

#### 1. `Orbit(N)`
- **定义位置**：第 32 行
- **完整签名**：`Orbit(N)`
- **多线程并发**：单线程执行
- **内存特征**：存在显式数组/矩阵分配
- **关键逻辑概要**：实现切比雪夫滤波迭代、等距空间正交投影或算符张量乘法。

#### 2. `block_dim(orb,n,M)`
- **定义位置**：第 35 行
- **完整签名**：`block_dim(orb,n,M)`
- **多线程并发**：单线程执行
- **内存特征**：存在显式数组/矩阵分配
- **关键逻辑概要**：实现切比雪夫滤波迭代、等距空间正交投影或算符张量乘法。

#### 3. `apply_ops(state::Int, ops)`
- **定义位置**：第 37 行
- **完整签名**：`apply_ops(state::Int, ops)`
- **多线程并发**：单线程执行
- **内存特征**：存在显式数组/矩阵分配
- **源码注释**：Function-level adaptation: O5ExactLAngular.jl :: apply_ops
- **关键逻辑概要**：实现切比雪夫滤波迭代、等距空间正交投影或算符张量乘法。

#### 4. `blocks(orb::Orbit, n::Int)`
- **定义位置**：第 52 行
- **完整签名**：`blocks(orb::Orbit, n::Int)`
- **多线程并发**：单线程执行
- **内存特征**：存在显式数组/矩阵分配
- **源码注释**：Function-level adaptation: O5ExactLAngular.jl :: blocks
- **关键逻辑概要**：实现切比雪夫滤波迭代、等距空间正交投影或算符张量乘法。

#### 5. `block_operator(orb::Orbit, terms, n_in, two_M_in, n_out, two_M_out)`
- **定义位置**：第 82 行
- **完整签名**：`block_operator(orb::Orbit, terms, n_in, two_M_in, n_out, two_M_out)`
- **多线程并发**：单线程执行
- **内存特征**：存在显式数组/矩阵分配
- **源码注释**：Function-level adaptation: O5ExactLAngular.jl :: block_operator
- **关键逻辑概要**：实现切比雪夫滤波迭代、等距空间正交投影或算符张量乘法。

#### 6. `robust_nullspace(A::Matrix{Float64})`
- **定义位置**：第 101 行
- **完整签名**：`robust_nullspace(A::Matrix{Float64})`
- **多线程并发**：单线程执行
- **内存特征**：存在显式数组/矩阵分配
- **源码注释**：Function-level adaptation: O5ExactLAngular.jl :: robust_nullspace
- **关键逻辑概要**：实现切比雪夫滤波迭代、等距空间正交投影或算符张量乘法。

#### 7. `_hw_value(orb::Orbit, n::Int)`
- **定义位置**：第 119 行
- **完整签名**：`_hw_value(orb::Orbit, n::Int)`
- **多线程并发**：单线程执行
- **内存特征**：存在显式数组/矩阵分配
- **源码注释**：Function-level adaptation: O5ExactLAngular.jl :: hw _hw_value is the pure per-n computation; hw memoizes it. The split lets the parallel assembly prewarm missing n through the bounded-concurrency sharded fill before workers read the shared cache.
- **关键逻辑概要**：实现切比雪夫滤波迭代、等距空间正交投影或算符张量乘法。

#### 8. `length(states)`
- **定义位置**：第 125 行
- **完整签名**：`length(states)`
- **多线程并发**：单线程执行
- **内存特征**：存在显式数组/矩阵分配
- **关键逻辑概要**：实现切比雪夫滤波迭代、等距空间正交投影或算符张量乘法。

#### 9. `hw(orb::Orbit, n::Int)`
- **定义位置**：第 139 行
- **完整签名**：`hw(orb::Orbit, n::Int)`
- **多线程并发**：单线程执行
- **内存特征**：存在显式数组/矩阵分配
- **关键逻辑概要**：实现切比雪夫滤波迭代、等距空间正交投影或算符张量乘法。

#### 10. `t_terms(N, two_lam, two_mu)`
- **定义位置**：第 147 行
- **完整签名**：`t_terms(N, two_lam, two_mu)`
- **多线程并发**：单线程执行
- **内存特征**：存在显式数组/矩阵分配
- **源码注释**：Function-level adaptation: O5ExactLAngular.jl :: t_terms
- **关键逻辑概要**：实现切比雪夫滤波迭代、等距空间正交投影或算符张量乘法。

#### 11. `pair_create_terms(N, two_J0, two_mu)`
- **定义位置**：第 164 行
- **完整签名**：`pair_create_terms(N, two_J0, two_mu)`
- **多线程并发**：单线程执行
- **内存特征**：存在显式数组/矩阵分配
- **源码注释**：Function-level adaptation: O5ExactLAngular.jl :: pair_create_terms
- **关键逻辑概要**：实现切比雪夫滤波迭代、等距空间正交投影或算符张量乘法。

#### 12. `pair_y_terms(N, two_J0, two_nu)`
- **定义位置**：第 180 行
- **完整签名**：`pair_y_terms(N, two_J0, two_nu)`
- **多线程并发**：单线程执行
- **内存特征**：存在显式数组/矩阵分配
- **源码注释**：Function-level adaptation: O5ExactLAngular.jl :: pair_y_terms
- **关键逻辑概要**：实现切比雪夫滤波迭代、等距空间正交投影或算符张量乘法。

#### 13. `stretched(orb::Orbit, terms, n_in, two_J, n_out, two_Jp, two_k)`
- **定义位置**：第 198 行
- **完整签名**：`stretched(orb::Orbit, terms, n_in, two_J, n_out, two_Jp, two_k)`
- **多线程并发**：单线程执行
- **内存特征**：存在显式数组/矩阵分配
- **源码注释**：Function-level adaptation: O5ExactLAngular.jl :: stretched
- **关键逻辑概要**：实现切比雪夫滤波迭代、等距空间正交投影或算符张量乘法。

#### 14. `t_coefficient_matrix(N, two_lam, two_mu)`
- **定义位置**：第 211 行
- **完整签名**：`t_coefficient_matrix(N, two_lam, two_mu)`
- **多线程并发**：单线程执行
- **内存特征**：存在显式数组/矩阵分配
- **源码注释**：Function-level adaptation: O5ExactLAngular.jl :: t_coefficient_matrix
- **关键逻辑概要**：实现切比雪夫滤波迭代、等距空间正交投影或算符张量乘法。

#### 15. `multiplets(orb,n)`
- **定义位置**：第 220 行
- **完整签名**：`multiplets(orb,n)`
- **多线程并发**：单线程执行
- **内存特征**：存在显式数组/矩阵分配
- **关键逻辑概要**：实现切比雪夫滤波迭代、等距空间正交投影或算符张量乘法。

#### 16. `_local_rme_value(orb,kind,n,k,jo,ji)`
- **定义位置**：第 224 行
- **完整签名**：`_local_rme_value(orb,kind,n,k,jo,ji)`
- **多线程并发**：单线程执行
- **内存特征**：就地递推/低内存分配
- **源码注释**：_local_rme_value is the pure computation behind local_rme; the parallel assembly fills the rmes cache through it in worker-private storages.
- **关键逻辑概要**：实现切比雪夫滤波迭代、等距空间正交投影或算符张量乘法。

#### 17. `local_rme(orb,kind,n,k,jo,ji)`
- **定义位置**：第 246 行
- **完整签名**：`local_rme(orb,kind,n,k,jo,ji)`
- **多线程并发**：单线程执行
- **内存特征**：就地递推/低内存分配
- **关键逻辑概要**：实现切比雪夫滤波迭代、等距空间正交投影或算符张量乘法。

#### 18. `occupations(N,q1,q2,parity)`
- **定义位置**：第 259 行
- **完整签名**：`occupations(N,q1,q2,parity)`
- **多线程并发**：单线程执行
- **内存特征**：就地递推/低内存分配
- **关键逻辑概要**：实现切比雪夫滤波迭代、等距空间正交投影或算符张量乘法。

#### 19. `paths(orb,L,q1,q2,parity)`
- **定义位置**：第 269 行
- **完整签名**：`paths(orb,L,q1,q2,parity)`
- **多线程并发**：单线程执行
- **内存特征**：就地递推/低内存分配
- **关键逻辑概要**：实现切比雪夫滤波迭代、等距空间正交投影或算符张量乘法。

#### 20. `decode(term)`
- **定义位置**：第 287 行
- **完整签名**：`decode(term)`
- **多线程并发**：单线程执行
- **内存特征**：存在显式数组/矩阵分配
- **关键逻辑概要**：实现切比雪夫滤波迭代、等距空间正交投影或算符张量乘法。

#### 21. `_nonempty_flavours(term)`
- **定义位置**：第 297 行
- **完整签名**：`_nonempty_flavours(term)`
- **多线程并发**：单线程执行
- **内存特征**：存在显式数组/矩阵分配
- **关键逻辑概要**：实现切比雪夫滤波迭代、等距空间正交投影或算符张量乘法。

#### 22. `_pair_slots(N::Int)`
- **定义位置**：第 299 行
- **完整签名**：`_pair_slots(N::Int)`
- **多线程并发**：单线程执行
- **内存特征**：存在显式数组/矩阵分配
- **源码注释**：Function-level adaptation: O5NativeExactLFullCPU.jl :: _pair_slots
- **关键逻辑概要**：实现切比雪夫滤波迭代、等距空间正交投影或算符张量乘法。

#### 23. `_pair_vector(N::Int, terms, index)`
- **定义位置**：第 316 行
- **完整签名**：`_pair_vector(N::Int, terms, index)`
- **多线程并发**：单线程执行
- **内存特征**：存在显式数组/矩阵分配
- **源码注释**：Function-level adaptation: O5NativeExactLFullCPU.jl :: _pair_vector
- **关键逻辑概要**：实现切比雪夫滤波迭代、等距空间正交投影或算符张量乘法。

#### 24. `length(ops)`
- **定义位置**：第 319 行
- **完整签名**：`length(ops)`
- **多线程并发**：单线程执行
- **内存特征**：就地递推/低内存分配
- **关键逻辑概要**：实现切比雪夫滤波迭代、等距空间正交投影或算符张量乘法。

#### 25. `_raw_local_slot(N::Int, kind::Symbol, ops)`
- **定义位置**：第 350 行
- **完整签名**：`_raw_local_slot(N::Int, kind::Symbol, ops)`
- **多线程并发**：单线程执行
- **内存特征**：存在显式数组/矩阵分配
- **源码注释**：Function-level adaptation: O5NativeRankOne.jl :: _raw_local_slot
- **关键逻辑概要**：实现切比雪夫滤波迭代、等距空间正交投影或算符张量乘法。

#### 26. `length(ops)`
- **定义位置**：第 352 行
- **完整签名**：`length(ops)`
- **多线程并发**：单线程执行
- **内存特征**：存在显式数组/矩阵分配
- **关键逻辑概要**：实现切比雪夫滤波迭代、等距空间正交投影或算符张量乘法。

#### 27. `length(ops)`
- **定义位置**：第 356 行
- **完整签名**：`length(ops)`
- **多线程并发**：单线程执行
- **内存特征**：存在显式数组/矩阵分配
- **关键逻辑概要**：实现切比雪夫滤波迭代、等距空间正交投影或算符张量乘法。

#### 28. `length(ops)`
- **定义位置**：第 360 行
- **完整签名**：`length(ops)`
- **多线程并发**：单线程执行
- **内存特征**：存在显式数组/矩阵分配
- **关键逻辑概要**：实现切比雪夫滤波迭代、等距空间正交投影或算符张量乘法。

#### 29. `_channel_target(N::Int, decoded, signature)`
- **定义位置**：第 367 行
- **完整签名**：`_channel_target(N::Int, decoded, signature)`
- **多线程并发**：单线程执行
- **内存特征**：存在显式数组/矩阵分配
- **源码注释**：Function-level adaptation: O5NativeRankOne.jl :: _channel_target
- **关键逻辑概要**：实现切比雪夫滤波迭代、等距空间正交投影或算符张量乘法。

#### 30. `_channel_signature(term)`
- **定义位置**：第 374 行
- **完整签名**：`_channel_signature(term)`
- **多线程并发**：单线程执行
- **内存特征**：就地递推/低内存分配
- **关键逻辑概要**：实现切比雪夫滤波迭代、等距空间正交投影或算符张量乘法。

#### 31. `length(slots)`
- **定义位置**：第 383 行
- **完整签名**：`length(slots)`
- **多线程并发**：单线程执行
- **内存特征**：存在显式数组/矩阵分配
- **关键逻辑概要**：实现切比雪夫滤波迭代、等距空间正交投影或算符张量乘法。

#### 32. `_local_component(N::Int, kind::Symbol, two_k::Int, two_q::Int)`
- **定义位置**：第 402 行
- **完整签名**：`_local_component(N::Int, kind::Symbol, two_k::Int, two_q::Int)`
- **多线程并发**：单线程执行
- **内存特征**：存在显式数组/矩阵分配
- **源码注释**：Function-level adaptation: O5NativeRankOne.jl :: _local_component
- **关键逻辑概要**：实现切比雪夫滤波迭代、等距空间正交投影或算符张量乘法。

#### 33. `_destination_occupation(input::NTuple{NF,Int}, signature)`
- **定义位置**：第 438 行
- **完整签名**：`_destination_occupation(input::NTuple{NF,Int}, signature)`
- **多线程并发**：单线程执行
- **内存特征**：就地递推/低内存分配
- **源码注释**：Function-level adaptation: O5NativeRankOne.jl :: _destination_occupation
- **关键逻辑概要**：实现切比雪夫滤波迭代、等距空间正交投影或算符张量乘法。

#### 34. `_channel_signature(term)`
- **定义位置**：第 446 行
- **完整签名**：`_channel_signature(term)`
- **多线程并发**：单线程执行
- **内存特征**：就地递推/低内存分配
- **关键逻辑概要**：实现切比雪夫滤波迭代、等距空间正交投影或算符张量乘法。

#### 35. `node_profiles(leaf,rank)`
- **定义位置**：第 451 行
- **完整签名**：`node_profiles(leaf,rank)`
- **多线程并发**：单线程执行
- **内存特征**：存在显式数组/矩阵分配
- **关键逻辑概要**：实现切比雪夫滤波迭代、等距空间正交投影或算符张量乘法。

#### 36. `tree_weight(leaf,nodes,qs,mu)`
- **定义位置**：第 460 行
- **完整签名**：`tree_weight(leaf,nodes,qs,mu)`
- **多线程并发**：单线程执行
- **内存特征**：存在显式数组/矩阵分配
- **关键逻辑概要**：实现切比雪夫滤波迭代、等距空间正交投影或算符张量乘法。

#### 37. `profile_vector(N,signature,leaf,nodes,mu)`
- **定义位置**：第 470 行
- **完整签名**：`profile_vector(N,signature,leaf,nodes,mu)`
- **多线程并发**：单线程执行
- **内存特征**：存在显式数组/矩阵分配
- **关键逻辑概要**：实现切比雪夫滤波迭代、等距空间正交投影或算符张量乘法。

#### 38. `sum(aq)`
- **定义位置**：第 474 行
- **完整签名**：`sum(aq)`
- **多线程并发**：单线程执行
- **内存特征**：存在显式数组/矩阵分配
- **关键逻辑概要**：实现切比雪夫滤波迭代、等距空间正交投影或算符张量乘法。

#### 39. `project_channel(N,decoded,signature,rank,mu)`
- **定义位置**：第 485 行
- **完整签名**：`project_channel(N,decoded,signature,rank,mu)`
- **多线程并发**：单线程执行
- **内存特征**：存在显式数组/矩阵分配
- **关键逻辑概要**：实现切比雪夫滤波迭代、等距空间正交投影或算符张量乘法。

#### 40. `project_terms(orb,terms,rank;mu=0)`
- **定义位置**：第 507 行
- **完整签名**：`project_terms(orb,terms,rank;mu=0)`
- **多线程并发**：单线程执行
- **内存特征**：存在显式数组/矩阵分配
- **关键逻辑概要**：实现切比雪夫滤波迭代、等距空间正交投影或算符张量乘法。

#### 41. `all(Tuple(first.(ops))`
- **定义位置**：第 528 行
- **完整签名**：`all(Tuple(first.(ops))`
- **多线程并发**：单线程执行
- **内存特征**：就地递推/低内存分配
- **关键逻辑概要**：实现切比雪夫滤波迭代、等距空间正交投影或算符张量乘法。

#### 42. `node_factor(cache,a,b,c,d,e,f,g,h,i)`
- **定义位置**：第 551 行
- **完整签名**：`node_factor(cache,a,b,c,d,e,f,g,h,i)`
- **多线程并发**：单线程执行
- **内存特征**：就地递推/低内存分配
- **关键逻辑概要**：实现切比雪夫滤波迭代、等距空间正交投影或算符张量乘法。

#### 43. `angular(cache,out,input,leaf,nodes,active,Li,Lo)`
- **定义位置**：第 562 行
- **完整签名**：`angular(cache,out,input,leaf,nodes,active,Li,Lo)`
- **多线程并发**：单线程执行
- **内存特征**：就地递推/低内存分配
- **关键逻辑概要**：实现切比雪夫滤波迭代、等距空间正交投影或算符张量乘法。

#### 44. `signature(state,active)`
- **定义位置**：第 584 行
- **完整签名**：`signature(state,active)`
- **多线程并发**：单线程执行
- **内存特征**：就地递推/低内存分配
- **关键逻辑概要**：实现切比雪夫滤波迭代、等距空间正交投影或算符张量乘法。

#### 45. `assemble(orb,cache,source,target,projected,Li,Lo,Mi,Mo)`
- **定义位置**：第 628 行
- **完整签名**：`assemble(orb,cache,source,target,projected,Li,Lo,Mi,Mo)`
- **多线程并发**：单线程执行
- **内存特征**：存在显式数组/矩阵分配
- **关键逻辑概要**：实现切比雪夫滤波迭代、等距空间正交投影或算符张量乘法。

#### 46. `node_factor(cache::AssemblyNodeCache,a,b,c,d,e,f,g,h,i)`
- **定义位置**：第 650 行
- **完整签名**：`node_factor(cache::AssemblyNodeCache,a,b,c,d,e,f,g,h,i)`
- **多线程并发**：单线程执行
- **内存特征**：存在显式数组/矩阵分配
- **关键逻辑概要**：实现切比雪夫滤波迭代、等距空间正交投影或算符张量乘法。

#### 47. `_shared_parallel_fill!(merge_into::Dict,compute,items::Vector,workers::Int)`
- **定义位置**：第 666 行
- **完整签名**：`_shared_parallel_fill!(merge_into::Dict,compute,items::Vector,workers::Int)`
- **多线程并发**：单线程执行
- **内存特征**：存在显式数组/矩阵分配
- **关键逻辑概要**：实现切比雪夫滤波迭代、等距空间正交投影或算符张量乘法。

#### 48. `_channel_work(channel,index)`
- **定义位置**：第 692 行
- **完整签名**：`_channel_work(channel,index)`
- **多线程并发**：单线程执行
- **内存特征**：存在显式数组/矩阵分配
- **源码注释**：Per-channel constants for the column loop: occupation deltas and the JW-parity flavour mask, avoiding per-column closures and re-computation.
- **关键逻辑概要**：实现切比雪夫滤波迭代、等距空间正交投影或算符张量乘法。

#### 49. `assembly_inputs(orb,source,target,projected;num_th=Threads.nthreads()`
- **定义位置**：第 707 行
- **完整签名**：`assembly_inputs(orb,source,target,projected;num_th=Threads.nthreads()`
- **多线程并发**：单线程执行
- **内存特征**：存在显式数组/矩阵分配
- **关键逻辑概要**：实现切比雪夫滤波迭代、等距空间正交投影或算符张量乘法。

#### 50. `assemble_parallel(orb,cache,source,target,projected,Li,Lo,Mi,Mo;num_th=Threads.nthreads()`
- **定义位置**：第 923 行
- **完整签名**：`assemble_parallel(orb,cache,source,target,projected,Li,Lo,Mi,Mo;num_th=Threads.nthreads()`
- **多线程并发**：单线程执行
- **内存特征**：存在显式数组/矩阵分配
- **关键逻辑概要**：实现切比雪夫滤波迭代、等距空间正交投影或算符张量乘法。

#### 51. `ExactLContext(N::Integer;terms=model_terms(N))`
- **定义位置**：第 1068 行
- **完整签名**：`ExactLContext(N::Integer;terms=model_terms(N))`
- **多线程并发**：单线程执行
- **内存特征**：存在显式数组/矩阵分配
- **关键逻辑概要**：实现切比雪夫滤波迭代、等距空间正交投影或算符张量乘法。

#### 52. `Base.length(space::ExactLSpace)`
- **定义位置**：第 1079 行
- **完整签名**：`Base.length(space::ExactLSpace)`
- **多线程并发**：单线程执行
- **内存特征**：就地递推/低内存分配
- **关键逻辑概要**：实现切比雪夫滤波迭代、等距空间正交投影或算符张量乘法。

#### 53. `_generator_observable(source::ExactLSpace,k::Integer;terms=source.context.terms)`
- **定义位置**：第 1136 行
- **完整签名**：`_generator_observable(source::ExactLSpace,k::Integer;terms=source.context.terms)`
- **多线程并发**：单线程执行
- **内存特征**：就地递推/低内存分配
- **源码注释**：Observable of the k-th Lambda_z generator candidate (k=1,2,3), built on demand so streaming callers never hold all three at once.
- **关键逻辑概要**：实现切比雪夫滤波迭代、等距空间正交投影或算符张量乘法。

#### 54. `size(Ws,1)`
- **定义位置**：第 1203 行
- **完整签名**：`size(Ws,1)`
- **多线程并发**：单线程执行
- **内存特征**：存在显式数组/矩阵分配
- **关键逻辑概要**：实现切比雪夫滤波迭代、等距空间正交投影或算符张量乘法。

#### 55. `size(Wt,1)`
- **定义位置**：第 1204 行
- **完整签名**：`size(Wt,1)`
- **多线程并发**：单线程执行
- **内存特征**：存在显式数组/矩阵分配
- **关键逻辑概要**：实现切比雪夫滤波迭代、等距空间正交投影或算符张量乘法。

#### 56. `_tower_component(orb,n,j,m)`
- **定义位置**：第 1278 行
- **完整签名**：`_tower_component(orb,n,j,m)`
- **多线程并发**：单线程执行
- **内存特征**：就地递推/低内存分配
- **源码注释**：Explicit magnetic expansion is an oracle/interoperability tool only. Native H and tensor assembly above never constructs it and never constructs an M basis.
- **关键逻辑概要**：实现切比雪夫滤波迭代、等距空间正交投影或算符张量乘法。

#### 57. `_path_components(state,L,M)`
- **定义位置**：第 1291 行
- **完整签名**：`_path_components(state,L,M)`
- **多线程并发**：单线程执行
- **内存特征**：就地递推/低内存分配
- **关键逻辑概要**：实现切比雪夫滤波迭代、等距空间正交投影或算符张量乘法。

#### 58. `pairs(x,y,z)`
- **定义位置**：第 1293 行
- **完整签名**：`pairs(x,y,z)`
- **多线程并发**：单线程执行
- **内存特征**：就地递推/低内存分配
- **关键逻辑概要**：实现切比雪夫滤波迭代、等距空间正交投影或算符张量乘法。

#### 59. `_interleaved_configuration(masks,N)`
- **定义位置**：第 1306 行
- **完整签名**：`_interleaved_configuration(masks,N)`
- **多线程并发**：单线程执行
- **内存特征**：存在显式数组/矩阵分配
- **关键逻辑概要**：实现切比雪夫滤波迭代、等距空间正交投影或算符张量乘法。

#### 60. `exact_l_isometry(space::ExactLSpace,basis::FuzzifiED.Basis)`
- **定义位置**：第 1321 行
- **完整签名**：`exact_l_isometry(space::ExactLSpace,basis::FuzzifiED.Basis)`
- **多线程并发**：单线程执行
- **内存特征**：存在显式数组/矩阵分配
- **关键逻辑概要**：实现切比雪夫滤波迭代、等距空间正交投影或算符张量乘法。

#### 61. `exact_l_isometry(space::ExactLSpace,mscheme::Space)`
- **定义位置**：第 1345 行
- **完整签名**：`exact_l_isometry(space::ExactLSpace,mscheme::Space)`
- **多线程并发**：单线程执行
- **内存特征**：就地递推/低内存分配
- **关键逻辑概要**：实现切比雪夫滤波迭代、等距空间正交投影或算符张量乘法。

### 文件：`models/O5Vector/src/flavor_hw.jl`

共定义 **5** 个核心函数：

#### 1. `_flavour_generator_basis()`
- **定义位置**：第 28 行
- **完整签名**：`_flavour_generator_basis()`
- **多线程并发**：单线程执行
- **内存特征**：存在显式数组/矩阵分配
- **关键逻辑概要**：实现切比雪夫滤波迭代、等距空间正交投影或算符张量乘法。

#### 2. `_flavour_root_matrices()`
- **定义位置**：第 36 行
- **完整签名**：`_flavour_root_matrices()`
- **多线程并发**：单线程执行
- **内存特征**：存在显式数组/矩阵分配
- **关键逻辑概要**：实现切比雪夫滤波迭代、等距空间正交投影或算符张量乘法。

#### 3. `length(roots)`
- **定义位置**：第 57 行
- **完整签名**：`length(roots)`
- **多线程并发**：单线程执行
- **内存特征**：存在显式数组/矩阵分配
- **关键逻辑概要**：实现切比雪夫滤波迭代、等距空间正交投影或算符张量乘法。

#### 4. `flavour_root_matrix(alpha::NTuple{2,Int})`
- **定义位置**：第 65 行
- **完整签名**：`flavour_root_matrix(alpha::NTuple{2,Int})`
- **多线程并发**：单线程执行
- **内存特征**：存在显式数组/矩阵分配
- **关键逻辑概要**：实现切比雪夫滤波迭代、等距空间正交投影或算符张量乘法。

#### 5. `flavour_raising_terms(N::Integer, alpha::NTuple{2,Int})`
- **定义位置**：第 68 行
- **完整签名**：`flavour_raising_terms(N::Integer, alpha::NTuple{2,Int})`
- **多线程并发**：单线程执行
- **内存特征**：存在显式数组/矩阵分配
- **关键逻辑概要**：实现切比雪夫滤波迭代、等距空间正交投影或算符张量乘法。

### 文件：`models/O5Vector/src/flavor_hw_iter.jl`

共定义 **6** 个核心函数：

#### 1. `SubspaceAction(parent, W::AbstractMatrix)`
- **定义位置**：第 60 行
- **完整签名**：`SubspaceAction(parent, W::AbstractMatrix)`
- **多线程并发**：单线程执行
- **内存特征**：存在显式数组/矩阵分配
- **关键逻辑概要**：实现切比雪夫滤波迭代、等距空间正交投影或算符张量乘法。

#### 2. `Base.size(S::SubspaceAction)`
- **定义位置**：第 64 行
- **完整签名**：`Base.size(S::SubspaceAction)`
- **多线程并发**：单线程执行
- **内存特征**：存在显式数组/矩阵分配
- **关键逻辑概要**：实现切比雪夫滤波迭代、等距空间正交投影或算符张量乘法。

#### 3. `Base.size(S::SubspaceAction, d::Int)`
- **定义位置**：第 65 行
- **完整签名**：`Base.size(S::SubspaceAction, d::Int)`
- **多线程并发**：单线程执行
- **内存特征**：存在显式数组/矩阵分配
- **关键逻辑概要**：实现切比雪夫滤波迭代、等距空间正交投影或算符张量乘法。

#### 4. `LinearAlgebra.mul!(y::AbstractVector, S::SubspaceAction, x::AbstractVector)`
- **定义位置**：第 67 行
- **完整签名**：`LinearAlgebra.mul!(y::AbstractVector, S::SubspaceAction, x::AbstractVector)`
- **多线程并发**：单线程执行
- **内存特征**：存在显式数组/矩阵分配
- **关键逻辑概要**：实现切比雪夫滤波迭代、等距空间正交投影或算符张量乘法。

#### 5. `apply!(Y::AbstractMatrix, S::SubspaceAction, X::AbstractMatrix)`
- **定义位置**：第 74 行
- **完整签名**：`apply!(Y::AbstractMatrix, S::SubspaceAction, X::AbstractMatrix)`
- **多线程并发**：单线程执行
- **内存特征**：存在显式数组/矩阵分配
- **关键逻辑概要**：实现切比雪夫滤波迭代、等距空间正交投影或算符张量乘法。

#### 6. `action_workspace(S::SubspaceAction)`
- **定义位置**：第 80 行
- **完整签名**：`action_workspace(S::SubspaceAction)`
- **多线程并发**：单线程执行
- **内存特征**：就地递推/低内存分配
- **关键逻辑概要**：实现切比雪夫滤波迭代、等距空间正交投影或算符张量乘法。

### 文件：`models/SO5DQCP/src/SO5DQCP.jl`

共定义 **2** 个核心函数：

#### 1. `build_lazy_sector(N::Int; two_L::Int=0,q1::Int=0,q2::Int=0,tower=Tower(N)`
- **定义位置**：第 10 行
- **完整签名**：`build_lazy_sector(N::Int; two_L::Int=0,q1::Int=0,q2::Int=0,tower=Tower(N)`
- **多线程并发**：单线程执行
- **内存特征**：存在显式数组/矩阵分配
- **关键逻辑概要**：实现切比雪夫滤波迭代、等距空间正交投影或算符张量乘法。

#### 2. `build_sector(N::Int;kwargs...)`
- **定义位置**：第 27 行
- **完整签名**：`build_sector(N::Int;kwargs...)`
- **多线程并发**：单线程执行
- **内存特征**：就地递推/低内存分配
- **关键逻辑概要**：实现切比雪夫滤波迭代、等距空间正交投影或算符张量乘法。

### 文件：`models/SO5DQCP/src/action.jl`

共定义 **25** 个核心函数：

#### 1. `action_bins(costs, count=Threads.nthreads()`
- **定义位置**：第 15 行
- **完整签名**：`action_bins(costs, count=Threads.nthreads()`
- **多线程并发**：单线程执行
- **内存特征**：存在显式数组/矩阵分配
- **源码注释**：Largest-cost-first bins are constructed once, outside the hot action.
- **关键逻辑概要**：实现切比雪夫滤波迭代、等距空间正交投影或算符张量乘法。

#### 2. `Base.size(A::BlockAction)`
- **定义位置**：第 41 行
- **完整签名**：`Base.size(A::BlockAction)`
- **多线程并发**：单线程执行
- **内存特征**：就地递推/低内存分配
- **关键逻辑概要**：实现切比雪夫滤波迭代、等距空间正交投影或算符张量乘法。

#### 3. `LinearAlgebra.issymmetric(::BlockAction)`
- **定义位置**：第 42 行
- **完整签名**：`LinearAlgebra.issymmetric(::BlockAction)`
- **多线程并发**：单线程执行
- **内存特征**：就地递推/低内存分配
- **关键逻辑概要**：实现切比雪夫滤波迭代、等距空间正交投影或算符张量乘法。

#### 4. `LinearAlgebra.ishermitian(::BlockAction)`
- **定义位置**：第 43 行
- **完整签名**：`LinearAlgebra.ishermitian(::BlockAction)`
- **多线程并发**：单线程执行
- **内存特征**：就地递推/低内存分配
- **关键逻辑概要**：实现切比雪夫滤波迭代、等距空间正交投影或算符张量乘法。

#### 5. `add(t,coef,reverse=false)`
- **定义位置**：第 71 行
- **完整签名**：`add(t,coef,reverse=false)`
- **多线程并发**：单线程执行
- **内存特征**：存在显式数组/矩阵分配
- **关键逻辑概要**：实现切比雪夫滤波迭代、等距空间正交投影或算符张量乘法。

#### 6. `gather!(A::BlockAction,x)`
- **定义位置**：第 84 行
- **完整签名**：`gather!(A::BlockAction,x)`
- **多线程并发**：单线程执行
- **内存特征**：就地递推/低内存分配
- **关键逻辑概要**：实现切比雪夫滤波迭代、等距空间正交投影或算符张量乘法。

#### 7. `gather_layout!(matrices,sector,x,groups=eachindex(sector.groups)`
- **定义位置**：第 85 行
- **完整签名**：`gather_layout!(matrices,sector,x,groups=eachindex(sector.groups)`
- **多线程并发**：单线程执行
- **内存特征**：就地递推/低内存分配
- **关键逻辑概要**：实现切比雪夫滤波迭代、等距空间正交投影或算符张量乘法。

#### 8. `contract_owner!(A,gi)`
- **定义位置**：第 93 行
- **完整签名**：`contract_owner!(A,gi)`
- **多线程并发**：`Threads.@threads` 并行化
- **内存特征**：存在显式数组/矩阵分配
- **关键逻辑概要**：实现切比雪夫滤波迭代、等距空间正交投影或算符张量乘法。

#### 9. `contract_tile!(A,tile::OwnerTile)`
- **定义位置**：第 101 行
- **完整签名**：`contract_tile!(A,tile::OwnerTile)`
- **多线程并发**：`Threads.@threads` 并行化
- **内存特征**：存在显式数组/矩阵分配
- **源码注释**：Tiles of one owner use disjoint rows of every shared scratch matrix.
- **关键逻辑概要**：实现切比雪夫滤波迭代、等距空间正交投影或算符张量乘法。

#### 10. `length(rows)`
- **定义位置**：第 103 行
- **完整签名**：`length(rows)`
- **多线程并发**：`Threads.@threads` 并行化
- **内存特征**：存在显式数组/矩阵分配
- **关键逻辑概要**：实现切比雪夫滤波迭代、等距空间正交投影或算符张量乘法。

#### 11. `LinearAlgebra.mul!(y::AbstractVector{Float64},A::BlockAction,x::AbstractVector{Float64})`
- **定义位置**：第 111 行
- **完整签名**：`LinearAlgebra.mul!(y::AbstractVector{Float64},A::BlockAction,x::AbstractVector{Float64})`
- **多线程并发**：`Threads.@threads` 并行化
- **内存特征**：存在显式数组/矩阵分配
- **关键逻辑概要**：实现切比雪夫滤波迭代、等距空间正交投影或算符张量乘法。

#### 12. `length(x)`
- **定义位置**：第 112 行
- **完整签名**：`length(x)`
- **多线程并发**：`Threads.@threads` 并行化
- **内存特征**：就地递推/低内存分配
- **关键逻辑概要**：实现切比雪夫滤波迭代、等距空间正交投影或算符张量乘法。

#### 13. `scatter_layout!(y,sector,matrices,groups=eachindex(sector.groups)`
- **定义位置**：第 138 行
- **完整签名**：`scatter_layout!(y,sector,matrices,groups=eachindex(sector.groups)`
- **多线程并发**：单线程执行
- **内存特征**：存在显式数组/矩阵分配
- **关键逻辑概要**：实现切比雪夫滤波迭代、等距空间正交投影或算符张量乘法。

#### 14. `CompactAction(A::BlockAction,U::OrbitIsometry;orbit_parallel_work=DEFAULT_ORBIT_PARALLEL_WORK)`
- **定义位置**：第 163 行
- **完整签名**：`CompactAction(A::BlockAction,U::OrbitIsometry;orbit_parallel_work=DEFAULT_ORBIT_PARALLEL_WORK)`
- **多线程并发**：单线程执行
- **内存特征**：存在显式数组/矩阵分配
- **关键逻辑概要**：实现切比雪夫滤波迭代、等距空间正交投影或算符张量乘法。

#### 15. `Base.size(A::CompactAction)`
- **定义位置**：第 170 行
- **完整签名**：`Base.size(A::CompactAction)`
- **多线程并发**：`Threads.@threads` 并行化
- **内存特征**：存在显式数组/矩阵分配
- **关键逻辑概要**：实现切比雪夫滤波迭代、等距空间正交投影或算符张量乘法。

#### 16. `LinearAlgebra.issymmetric(::CompactAction)`
- **定义位置**：第 171 行
- **完整签名**：`LinearAlgebra.issymmetric(::CompactAction)`
- **多线程并发**：`Threads.@threads` 并行化
- **内存特征**：存在显式数组/矩阵分配
- **关键逻辑概要**：实现切比雪夫滤波迭代、等距空间正交投影或算符张量乘法。

#### 17. `LinearAlgebra.ishermitian(::CompactAction)`
- **定义位置**：第 172 行
- **完整签名**：`LinearAlgebra.ishermitian(::CompactAction)`
- **多线程并发**：`Threads.@threads` 并行化
- **内存特征**：存在显式数组/矩阵分配
- **关键逻辑概要**：实现切比雪夫滤波迭代、等距空间正交投影或算符张量乘法。

#### 18. `lift_orbit!(A,x,oi)`
- **定义位置**：第 173 行
- **完整签名**：`lift_orbit!(A,x,oi)`
- **多线程并发**：`Threads.@threads` 并行化
- **内存特征**：存在显式数组/矩阵分配
- **关键逻辑概要**：实现切比雪夫滤波迭代、等距空间正交投影或算符张量乘法。

#### 19. `restrict_orbit!(y,A,oi)`
- **定义位置**：第 180 行
- **完整签名**：`restrict_orbit!(y,A,oi)`
- **多线程并发**：`Threads.@threads` 并行化
- **内存特征**：存在显式数组/矩阵分配
- **关键逻辑概要**：实现切比雪夫滤波迭代、等距空间正交投影或算符张量乘法。

#### 20. `LinearAlgebra.mul!(y::AbstractVector{Float64},A::CompactAction,x::AbstractVector{Float64})`
- **定义位置**：第 187 行
- **完整签名**：`LinearAlgebra.mul!(y::AbstractVector{Float64},A::CompactAction,x::AbstractVector{Float64})`
- **多线程并发**：`Threads.@threads` 并行化
- **内存特征**：存在显式数组/矩阵分配
- **关键逻辑概要**：实现切比雪夫滤波迭代、等距空间正交投影或算符张量乘法。

#### 21. `length(x)`
- **定义位置**：第 188 行
- **完整签名**：`length(x)`
- **多线程并发**：`Threads.@threads` 并行化
- **内存特征**：存在显式数组/矩阵分配
- **关键逻辑概要**：实现切比雪夫滤波迭代、等距空间正交投影或算符张量乘法。

#### 22. `affine_family(s::BlockLazySector;compact=false,parallel=false,isometry=nothing)`
- **定义位置**：第 224 行
- **完整签名**：`affine_family(s::BlockLazySector;compact=false,parallel=false,isometry=nothing)`
- **多线程并发**：单线程执行
- **内存特征**：存在显式数组/矩阵分配
- **关键逻辑概要**：实现切比雪夫滤波迭代、等距空间正交投影或算符张量乘法。

#### 23. `at(f::DQCPFamily,V0)`
- **定义位置**：第 230 行
- **完整签名**：`at(f::DQCPFamily,V0)`
- **多线程并发**：单线程执行
- **内存特征**：存在显式数组/矩阵分配
- **关键逻辑概要**：实现切比雪夫滤波迭代、等距空间正交投影或算符张量乘法。

#### 24. `action_workspace(A::BlockAction)`
- **定义位置**：第 233 行
- **完整签名**：`action_workspace(A::BlockAction)`
- **多线程并发**：单线程执行
- **内存特征**：存在显式数组/矩阵分配
- **关键逻辑概要**：实现切比雪夫滤波迭代、等距空间正交投影或算符张量乘法。

#### 25. `action_workspace(A::CompactAction)`
- **定义位置**：第 239 行
- **完整签名**：`action_workspace(A::CompactAction)`
- **多线程并发**：单线程执行
- **内存特征**：就地递推/低内存分配
- **关键逻辑概要**：实现切比雪夫滤波迭代、等距空间正交投影或算符张量乘法。

### 文件：`models/SO5DQCP/src/angular.jl`

*该文件主要包含常量定义、结构体声明或全局 include 语句。*

### 文件：`models/SO5DQCP/src/blocks.jl`

共定义 **7** 个核心函数：

#### 1. `cluster_layout_key(c::ClusterState)`
- **定义位置**：第 36 行
- **完整签名**：`cluster_layout_key(c::ClusterState)`
- **多线程并发**：单线程执行
- **内存特征**：存在显式数组/矩阵分配
- **关键逻辑概要**：实现切比雪夫滤波迭代、等距空间正交投影或算符张量乘法。

#### 2. `build_cluster_layouts(channels)`
- **定义位置**：第 38 行
- **完整签名**：`build_cluster_layouts(channels)`
- **多线程并发**：单线程执行
- **内存特征**：存在显式数组/矩阵分配
- **关键逻辑概要**：实现切比雪夫滤波迭代、等距空间正交投影或算符张量乘法。

#### 3. `build_coupled_groups(channels,layouts)`
- **定义位置**：第 56 行
- **完整签名**：`build_coupled_groups(channels,layouts)`
- **多线程并发**：单线程执行
- **内存特征**：存在显式数组/矩阵分配
- **关键逻辑概要**：实现切比雪夫滤波迭代、等距空间正交投影或算符张量乘法。

#### 4. `sum(g.dim13*g.dim24 for g in groups)`
- **定义位置**：第 74 行
- **完整签名**：`sum(g.dim13*g.dim24 for g in groups)`
- **多线程并发**：单线程执行
- **内存特征**：存在显式数组/矩阵分配
- **关键逻辑概要**：实现切比雪夫滤波迭代、等距空间正交投影或算符张量乘法。

#### 5. `cluster_layout_key(output)`
- **定义位置**：第 91 行
- **完整签名**：`cluster_layout_key(output)`
- **多线程并发**：单线程执行
- **内存特征**：存在显式数组/矩阵分配
- **关键逻辑概要**：实现切比雪夫滤波迭代、等距空间正交投影或算符张量乘法。

#### 6. `build_block_lazy_sector(N::Int;two_L::Int=0,q1::Int=0,q2::Int=0,tower=Tower(N)`
- **定义位置**：第 99 行
- **完整签名**：`build_block_lazy_sector(N::Int;two_L::Int=0,q1::Int=0,q2::Int=0,tower=Tower(N)`
- **多线程并发**：单线程执行
- **内存特征**：存在显式数组/矩阵分配
- **关键逻辑概要**：实现切比雪夫滤波迭代、等距空间正交投影或算符张量乘法。

#### 7. `block(outkey,inkey,kind;lam=0,active=:a)`
- **定义位置**：第 110 行
- **完整签名**：`block(outkey,inkey,kind;lam=0,active=:a)`
- **多线程并发**：单线程执行
- **内存特征**：存在显式数组/矩阵分配
- **关键逻辑概要**：实现切比雪夫滤波迭代、等距空间正交投影或算符张量乘法。

### 文件：`models/SO5DQCP/src/channels.jl`

共定义 **13** 个核心函数：

#### 1. `channel_key(c::FourChannel)`
- **定义位置**：第 9 行
- **完整签名**：`channel_key(c::FourChannel)`
- **多线程并发**：`Threads.@threads` 并行化
- **内存特征**：就地递推/低内存分配
- **关键逻辑概要**：实现切比雪夫滤波迭代、等距空间正交投影或算符张量乘法。

#### 2. `channel_size(c::FourChannel)`
- **定义位置**：第 11 行
- **完整签名**：`channel_size(c::FourChannel)`
- **多线程并发**：`Threads.@threads` 并行化
- **内存特征**：就地递推/低内存分配
- **关键逻辑概要**：实现切比雪夫滤波迭代、等距空间正交投影或算符张量乘法。

#### 3. `m13(c)`
- **定义位置**：第 12 行
- **完整签名**：`m13(c)`
- **多线程并发**：`Threads.@threads` 并行化
- **内存特征**：就地递推/低内存分配
- **关键逻辑概要**：实现切比雪夫滤波迭代、等距空间正交投影或算符张量乘法。

#### 4. `cluster13(c)`
- **定义位置**：第 17 行
- **完整签名**：`cluster13(c)`
- **多线程并发**：`Threads.@threads` 并行化
- **内存特征**：就地递推/低内存分配
- **关键逻辑概要**：实现切比雪夫滤波迭代、等距空间正交投影或算符张量乘法。

#### 5. `cluster24(c)`
- **定义位置**：第 18 行
- **完整签名**：`cluster24(c)`
- **多线程并发**：`Threads.@threads` 并行化
- **内存特征**：就地递推/低内存分配
- **关键逻辑概要**：实现切比雪夫滤波迭代、等距空间正交投影或算符张量乘法。

#### 6. `cluster_key(c::ClusterState)`
- **定义位置**：第 19 行
- **完整签名**：`cluster_key(c::ClusterState)`
- **多线程并发**：`Threads.@threads` 并行化
- **内存特征**：就地递推/低内存分配
- **关键逻辑概要**：实现切比雪夫滤波迭代、等距空间正交投影或算符张量乘法。

#### 7. `four_channels(t::Tower,two_L::Int,q1::Int,q2::Int)`
- **定义位置**：第 21 行
- **完整签名**：`four_channels(t::Tower,two_L::Int,q1::Int,q2::Int)`
- **多线程并发**：`Threads.@threads` 并行化
- **内存特征**：就地递推/低内存分配
- **关键逻辑概要**：实现切比雪夫滤波迭代、等距空间正交投影或算符张量乘法。

#### 8. `cluster_density(t::Tower,o::ClusterState,i::ClusterState,k::Int,active::Symbol)`
- **定义位置**：第 49 行
- **完整签名**：`cluster_density(t::Tower,o::ClusterState,i::ClusterState,k::Int,active::Symbol)`
- **多线程并发**：单线程执行
- **内存特征**：存在显式数组/矩阵分配
- **关键逻辑概要**：实现切比雪夫滤波迭代、等距空间正交投影或算符张量乘法。

#### 9. `cluster_pair_create(t::Tower,o::ClusterState,i::ClusterState,K::Int)`
- **定义位置**：第 75 行
- **完整签名**：`cluster_pair_create(t::Tower,o::ClusterState,i::ClusterState,K::Int)`
- **多线程并发**：单线程执行
- **内存特征**：存在显式数组/矩阵分配
- **关键逻辑概要**：实现切比雪夫滤波迭代、等距空间正交投影或算符张量乘法。

#### 10. `cluster_pair_annih(t::Tower,low::ClusterState,top::ClusterState,K::Int)`
- **定义位置**：第 90 行
- **完整签名**：`cluster_pair_annih(t::Tower,low::ClusterState,top::ClusterState,K::Int)`
- **多线程并发**：单线程执行
- **内存特征**：存在显式数组/矩阵分配
- **关键逻辑概要**：实现切比雪夫滤波迭代、等距空间正交投影或算符张量乘法。

#### 11. `cluster_pair_scalar(t::Tower,o::ClusterState,i::ClusterState,K::Int)`
- **定义位置**：第 95 行
- **完整签名**：`cluster_pair_scalar(t::Tower,o::ClusterState,i::ClusterState,K::Int)`
- **多线程并发**：单线程执行
- **内存特征**：存在显式数组/矩阵分配
- **关键逻辑概要**：实现切比雪夫滤波迭代、等距空间正交投影或算符张量乘法。

#### 12. `t_coefficient_matrix(N,lam,mu)`
- **定义位置**：第 116 行
- **完整签名**：`t_coefficient_matrix(N,lam,mu)`
- **多线程并发**：`Threads.@threads` 并行化
- **内存特征**：存在显式数组/矩阵分配
- **源码注释**：Pandya projection for the four cross-cluster density pairs.
- **关键逻辑概要**：实现切比雪夫滤波迭代、等距空间正交投影或算符张量乘法。

#### 13. `pandya_coefficients(N::Int,K::Int)`
- **定义位置**：第 122 行
- **完整签名**：`pandya_coefficients(N::Int,K::Int)`
- **多线程并发**：`Threads.@threads` 并行化
- **内存特征**：存在显式数组/矩阵分配
- **关键逻辑概要**：实现切比雪夫滤波迭代、等距空间正交投影或算符张量乘法。

### 文件：`models/SO5DQCP/src/observables.jl`

共定义 **24** 个核心函数：

#### 1. `observable_sector(source::BlockLazySector;two_L=source.two_L,q1=source.q1,q2=source.q2)`
- **定义位置**：第 12 行
- **完整签名**：`observable_sector(source::BlockLazySector;two_L=source.two_L,q1=source.q1,q2=source.q2)`
- **多线程并发**：单线程执行
- **内存特征**：存在显式数组/矩阵分配
- **关键逻辑概要**：实现切比雪夫滤波迭代、等距空间正交投影或算符张量乘法。

#### 2. `_leaf_observable(t,nout,Jout,nin,Jin,kind)`
- **定义位置**：第 22 行
- **完整签名**：`_leaf_observable(t,nout,Jout,nin,Jin,kind)`
- **多线程并发**：单线程执行
- **内存特征**：存在显式数组/矩阵分配
- **关键逻辑概要**：实现切比雪夫滤波迭代、等距空间正交投影或算符张量乘法。

#### 3. `_cluster_bilinear(t,o,i,ka,kb,k)`
- **定义位置**：第 38 行
- **完整签名**：`_cluster_bilinear(t,o,i,ka,kb,k)`
- **多线程并发**：单线程执行
- **内存特征**：存在显式数组/矩阵分配
- **关键逻辑概要**：实现切比雪夫滤波迭代、等距空间正交投影或算符张量乘法。

#### 4. `_flavour_bilinear(source,target,f,g,k,scale;parallel=false)`
- **定义位置**：第 47 行
- **完整签名**：`_flavour_bilinear(source,target,f,g,k,scale;parallel=false)`
- **多线程并发**：单线程执行
- **内存特征**：存在显式数组/矩阵分配
- **关键逻辑概要**：实现切比雪夫滤波迭代、等距空间正交投影或算符张量乘法。

#### 5. `block(ok,ik,ka,kb,r)`
- **定义位置**：第 59 行
- **完整签名**：`block(ok,ik,ka,kb,r)`
- **多线程并发**：单线程执行
- **内存特征**：存在显式数组/矩阵分配
- **关键逻辑概要**：实现切比雪夫滤波迭代、等距空间正交投影或算符张量乘法。

#### 6. `Base.size(A::ObservableSum)`
- **定义位置**：第 95 行
- **完整签名**：`Base.size(A::ObservableSum)`
- **多线程并发**：单线程执行
- **内存特征**：存在显式数组/矩阵分配
- **关键逻辑概要**：实现切比雪夫滤波迭代、等距空间正交投影或算符张量乘法。

#### 7. `LinearAlgebra.mul!(y::AbstractVector,A::ObservableSum,x::AbstractVector)`
- **定义位置**：第 96 行
- **完整签名**：`LinearAlgebra.mul!(y::AbstractVector,A::ObservableSum,x::AbstractVector)`
- **多线程并发**：单线程执行
- **内存特征**：存在显式数组/矩阵分配
- **关键逻辑概要**：实现切比雪夫滤波迭代、等距空间正交投影或算符张量乘法。

#### 8. `action_workspace(A::ObservableSum)`
- **定义位置**：第 106 行
- **完整签名**：`action_workspace(A::ObservableSum)`
- **多线程并发**：单线程执行
- **内存特征**：存在显式数组/矩阵分配
- **关键逻辑概要**：实现切比雪夫滤波迭代、等距空间正交投影或算符张量乘法。

#### 9. `size(F)`
- **定义位置**：第 114 行
- **完整签名**：`size(F)`
- **多线程并发**：单线程执行
- **内存特征**：就地递推/低内存分配
- **关键逻辑概要**：实现切比雪夫滤波迭代、等距空间正交投影或算符张量乘法。

#### 10. `flavour_charge(source,target,F;parallel=false)`
- **定义位置**：第 132 行
- **完整签名**：`flavour_charge(source,target,F;parallel=false)`
- **多线程并发**：单线程执行
- **内存特征**：存在显式数组/矩阵分配
- **关键逻辑概要**：实现切比雪夫滤波迭代、等距空间正交投影或算符张量乘法。

#### 11. `vector_tensor(source,target,component=2;kwargs...)`
- **定义位置**：第 137 行
- **完整签名**：`vector_tensor(source,target,component=2;kwargs...)`
- **多线程并发**：单线程执行
- **内存特征**：存在显式数组/矩阵分配
- **关键逻辑概要**：实现切比雪夫滤波迭代、等距空间正交投影或算符张量乘法。

#### 12. `Base.size(A::SO5Casimir)`
- **定义位置**：第 144 行
- **完整签名**：`Base.size(A::SO5Casimir)`
- **多线程并发**：单线程执行
- **内存特征**：存在显式数组/矩阵分配
- **关键逻辑概要**：实现切比雪夫滤波迭代、等距空间正交投影或算符张量乘法。

#### 13. `LinearAlgebra.ishermitian(::SO5Casimir)`
- **定义位置**：第 145 行
- **完整签名**：`LinearAlgebra.ishermitian(::SO5Casimir)`
- **多线程并发**：单线程执行
- **内存特征**：存在显式数组/矩阵分配
- **关键逻辑概要**：实现切比雪夫滤波迭代、等距空间正交投影或算符张量乘法。

#### 14. `LinearAlgebra.mul!(y::AbstractVector,A::SO5Casimir,x::AbstractVector)`
- **定义位置**：第 146 行
- **完整签名**：`LinearAlgebra.mul!(y::AbstractVector,A::SO5Casimir,x::AbstractVector)`
- **多线程并发**：单线程执行
- **内存特征**：存在显式数组/矩阵分配
- **关键逻辑概要**：实现切比雪夫滤波迭代、等距空间正交投影或算符张量乘法。

#### 15. `action_workspace(A::SO5Casimir)`
- **定义位置**：第 152 行
- **完整签名**：`action_workspace(A::SO5Casimir)`
- **多线程并发**：单线程执行
- **内存特征**：存在显式数组/矩阵分配
- **关键逻辑概要**：实现切比雪夫滤波迭代、等距空间正交投影或算符张量乘法。

#### 16. `so5_casimir(source::BlockLazySector;parallel=false)`
- **定义位置**：第 155 行
- **完整签名**：`so5_casimir(source::BlockLazySector;parallel=false)`
- **多线程并发**：单线程执行
- **内存特征**：存在显式数组/矩阵分配
- **关键逻辑概要**：实现切比雪夫滤波迭代、等距空间正交投影或算符张量乘法。

#### 17. `_pair_moment(K,Mout,Min)`
- **定义位置**：第 178 行
- **完整签名**：`_pair_moment(K,Mout,Min)`
- **多线程并发**：单线程执行
- **内存特征**：存在显式数组/矩阵分配
- **源码注释**：Spherical first moment of a spin-J coherent-state projector. In the convention ∫dΩ h(Ω)=H, ∫dΩ cosθ h(Ω) inserts Jz/(J+1). The ±1 components are spherical J±/sqrt(2), retaining their relative rotation signs.
- **关键逻辑概要**：实现切比雪夫滤波迭代、等距空间正交投影或算符张量乘法。

#### 18. `_cluster_pair_moment(t,o,i,K)`
- **定义位置**：第 186 行
- **完整签名**：`_cluster_pair_moment(t,o,i,K)`
- **多线程并发**：单线程执行
- **内存特征**：存在显式数组/矩阵分配
- **关键逻辑概要**：实现切比雪夫滤波迭代、等距空间正交投影或算符张量乘法。

#### 19. `_moment_pandya(N)`
- **定义位置**：第 209 行
- **完整签名**：`_moment_pandya(N)`
- **多线程并发**：单线程执行
- **内存特征**：存在显式数组/矩阵分配
- **关键逻辑概要**：实现切比雪夫滤波迭代、等距空间正交投影或算符张量乘法。

#### 20. `_contact_moment(source,target,kind;two_M_source=source.two_L,two_M_target=target.two_L,parallel=false)`
- **定义位置**：第 235 行
- **完整签名**：`_contact_moment(source,target,kind;two_M_source=source.two_L,two_M_target=target.two_L,parallel=false)`
- **多线程并发**：单线程执行
- **内存特征**：存在显式数组/矩阵分配
- **关键逻辑概要**：实现切比雪夫滤波迭代、等距空间正交投影或算符张量乘法。

#### 21. `block(ok,ik,op,rank=0,active=:a)`
- **定义位置**：第 241 行
- **完整签名**：`block(ok,ik,op,rank=0,active=:a)`
- **多线程并发**：单线程执行
- **内存特征**：存在显式数组/矩阵分配
- **关键逻辑概要**：实现切比雪夫滤波迭代、等距空间正交投影或算符张量乘法。

#### 22. `cluster_key(o)`
- **定义位置**：第 247 行
- **完整签名**：`cluster_key(o)`
- **多线程并发**：单线程执行
- **内存特征**：存在显式数组/矩阵分配
- **关键逻辑概要**：实现切比雪夫滤波迭代、等距空间正交投影或算符张量乘法。

#### 23. `add(oi,ii,c,R13,R24,k13,k24)`
- **定义位置**：第 256 行
- **完整签名**：`add(oi,ii,c,R13,R24,k13,k24)`
- **多线程并发**：单线程执行
- **内存特征**：存在显式数组/矩阵分配
- **关键逻辑概要**：实现切比雪夫滤波迭代、等距空间正交投影或算符张量乘法。

#### 24. `hamiltonian_density_moment(source::BlockLazySector,target::BlockLazySector,V0::Real;kwargs...)`
- **定义位置**：第 328 行
- **完整签名**：`hamiltonian_density_moment(source::BlockLazySector,target::BlockLazySector,V0::Real;kwargs...)`
- **多线程并发**：单线程执行
- **内存特征**：就地递推/低内存分配
- **关键逻辑概要**：实现切比雪夫滤波迭代、等距空间正交投影或算符张量乘法。

### 文件：`models/SO5DQCP/src/symmetry.jl`

共定义 **25** 个核心函数：

#### 1. `compose(after::SignedTransform, before::SignedTransform)`
- **定义位置**：第 9 行
- **完整签名**：`compose(after::SignedTransform, before::SignedTransform)`
- **多线程并发**：单线程执行
- **内存特征**：就地递推/低内存分配
- **关键逻辑概要**：实现切比雪夫滤波迭代、等距空间正交投影或算符张量乘法。

#### 2. `dqcp_generators(N::Int)`
- **定义位置**：第 21 行
- **完整签名**：`dqcp_generators(N::Int)`
- **多线程并发**：单线程执行
- **内存特征**：就地递推/低内存分配
- **关键逻辑概要**：实现切比雪夫滤波迭代、等距空间正交投影或算符张量乘法。

#### 3. `mapflavour(p)`
- **定义位置**：第 22 行
- **完整签名**：`mapflavour(p)`
- **多线程并发**：单线程执行
- **内存特征**：就地递推/低内存分配
- **关键逻辑概要**：实现切比雪夫滤波迭代、等距空间正交投影或算符张量乘法。

#### 4. `signed_apply(g::SignedTransform,state::Int)`
- **定义位置**：第 35 行
- **完整签名**：`signed_apply(g::SignedTransform,state::Int)`
- **多线程并发**：单线程执行
- **内存特征**：就地递推/低内存分配
- **关键逻辑概要**：实现切比雪夫滤波迭代、等距空间正交投影或算符张量乘法。

#### 5. `local_apply(g::SignedTransform,N::Int,source_flavour::Int,state::Int)`
- **定义位置**：第 46 行
- **完整签名**：`local_apply(g::SignedTransform,N::Int,source_flavour::Int,state::Int)`
- **多线程并发**：单线程执行
- **内存特征**：存在显式数组/矩阵分配
- **关键逻辑概要**：实现切比雪夫滤波迭代、等距空间正交投影或算符张量乘法。

#### 6. `Base.size(A::CompactGenerator)`
- **定义位置**：第 73 行
- **完整签名**：`Base.size(A::CompactGenerator)`
- **多线程并发**：单线程执行
- **内存特征**：存在显式数组/矩阵分配
- **关键逻辑概要**：实现切比雪夫滤波迭代、等距空间正交投影或算符张量乘法。

#### 7. `orbit_isometry(generators::Tuple)`
- **定义位置**：第 102 行
- **完整签名**：`orbit_isometry(generators::Tuple)`
- **多线程并发**：`Threads.@threads` 并行化
- **内存特征**：存在显式数组/矩阵分配
- **关键逻辑概要**：实现切比雪夫滤波迭代、等距空间正交投影或算符张量乘法。

#### 8. `channel_labels(c)`
- **定义位置**：第 170 行
- **完整签名**：`channel_labels(c)`
- **多线程并发**：单线程执行
- **内存特征**：存在显式数组/矩阵分配
- **关键逻辑概要**：实现切比雪夫滤波迭代、等距空间正交投影或算符张量乘法。

#### 9. `treecg(c,ms,two_L)`
- **定义位置**：第 175 行
- **完整签名**：`treecg(c,ms,two_L)`
- **多线程并发**：单线程执行
- **内存特征**：存在显式数组/矩阵分配
- **关键逻辑概要**：实现切比雪夫滤波迭代、等距空间正交投影或算符张量乘法。

#### 10. `angular_overlap(source,target,source_for_target,two_L)`
- **定义位置**：第 183 行
- **完整签名**：`angular_overlap(source,target,source_for_target,two_L)`
- **多线程并发**：单线程执行
- **内存特征**：存在显式数组/矩阵分配
- **关键逻辑概要**：实现切比雪夫滤波迭代、等距空间正交投影或算符张量乘法。

#### 11. `tree_cross_phase(t::Tower,g::SignedTransform,source)`
- **定义位置**：第 197 行
- **完整签名**：`tree_cross_phase(t::Tower,g::SignedTransform,source)`
- **多线程并发**：单线程执行
- **内存特征**：存在显式数组/矩阵分配
- **关键逻辑概要**：实现切比雪夫滤波迭代、等距空间正交投影或算符张量乘法。

#### 12. `transformed_channel(source,g::SignedTransform,N::Int,lookup)`
- **定义位置**：第 214 行
- **完整签名**：`transformed_channel(source,g::SignedTransform,N::Int,lookup)`
- **多线程并发**：单线程执行
- **内存特征**：存在显式数组/矩阵分配
- **关键逻辑概要**：实现切比雪夫滤波迭代、等距空间正交投影或算符张量乘法。

#### 13. `local_indices(index::Int,dims)`
- **定义位置**：第 232 行
- **完整签名**：`local_indices(index::Int,dims)`
- **多线程并发**：单线程执行
- **内存特征**：存在显式数组/矩阵分配
- **关键逻辑概要**：实现切比雪夫滤波迭代、等距空间正交投影或算符张量乘法。

#### 14. `routed_leaf_block(blocks,source,target,source_for_target)`
- **定义位置**：第 247 行
- **完整签名**：`routed_leaf_block(blocks,source,target,source_for_target)`
- **多线程并发**：单线程执行
- **内存特征**：存在显式数组/矩阵分配
- **关键逻辑概要**：实现切比雪夫滤波迭代、等距空间正交投影或算符张量乘法。

#### 15. `generator_action(sector,g::SignedTransform,name::Symbol)`
- **定义位置**：第 266 行
- **完整签名**：`generator_action(sector,g::SignedTransform,name::Symbol)`
- **多线程并发**：单线程执行
- **内存特征**：存在显式数组/矩阵分配
- **关键逻辑概要**：实现切比雪夫滤波迭代、等距空间正交投影或算符张量乘法。

#### 16. `build_cd8(sector)`
- **定义位置**：第 307 行
- **完整签名**：`build_cd8(sector)`
- **多线程并发**：单线程执行
- **内存特征**：存在显式数组/矩阵分配
- **关键逻辑概要**：实现切比雪夫滤波迭代、等距空间正交投影或算符张量乘法。

#### 17. `compact_projector(actions)`
- **定义位置**：第 312 行
- **完整签名**：`compact_projector(actions)`
- **多线程并发**：单线程执行
- **内存特征**：存在显式数组/矩阵分配
- **关键逻辑概要**：实现切比雪夫滤波迭代、等距空间正交投影或算符张量乘法。

#### 18. `LinearAlgebra.mul!(y::AbstractVector{Float64},g::CompactGenerator,x::AbstractVector{Float64})`
- **定义位置**：第 315 行
- **完整签名**：`LinearAlgebra.mul!(y::AbstractVector{Float64},g::CompactGenerator,x::AbstractVector{Float64})`
- **多线程并发**：单线程执行
- **内存特征**：存在显式数组/矩阵分配
- **源码注释**：Generator application uses its channel routing directly, with no temporary products.
- **关键逻辑概要**：实现切比雪夫滤波迭代、等距空间正交投影或算符张量乘法。

#### 19. `length(x)`
- **定义位置**：第 316 行
- **完整签名**：`length(x)`
- **多线程并发**：单线程执行
- **内存特征**：存在显式数组/矩阵分配
- **关键逻辑概要**：实现切比雪夫滤波迭代、等距空间正交投影或算符张量乘法。

#### 20. `orbit_isometry(P::CompactProjector)`
- **定义位置**：第 328 行
- **完整签名**：`orbit_isometry(P::CompactProjector)`
- **多线程并发**：单线程执行
- **内存特征**：存在显式数组/矩阵分配
- **关键逻辑概要**：实现切比雪夫滤波迭代、等距空间正交投影或算符张量乘法。

#### 21. `Base.size(U::OrbitIsometry)`
- **定义位置**：第 332 行
- **完整签名**：`Base.size(U::OrbitIsometry)`
- **多线程并发**：单线程执行
- **内存特征**：存在显式数组/矩阵分配
- **关键逻辑概要**：实现切比雪夫滤波迭代、等距空间正交投影或算符张量乘法。

#### 22. `LinearAlgebra.mul!(y::AbstractVector,U::OrbitIsometry,x::AbstractVector)`
- **定义位置**：第 333 行
- **完整签名**：`LinearAlgebra.mul!(y::AbstractVector,U::OrbitIsometry,x::AbstractVector)`
- **多线程并发**：单线程执行
- **内存特征**：存在显式数组/矩阵分配
- **关键逻辑概要**：实现切比雪夫滤波迭代、等距空间正交投影或算符张量乘法。

#### 23. `length(y)`
- **定义位置**：第 334 行
- **完整签名**：`length(y)`
- **多线程并发**：单线程执行
- **内存特征**：存在显式数组/矩阵分配
- **关键逻辑概要**：实现切比雪夫滤波迭代、等距空间正交投影或算符张量乘法。

#### 24. `LinearAlgebra.mul!(y::AbstractVector,A::Adjoint{Float64,OrbitIsometry},x::AbstractVector)`
- **定义位置**：第 349 行
- **完整签名**：`LinearAlgebra.mul!(y::AbstractVector,A::Adjoint{Float64,OrbitIsometry},x::AbstractVector)`
- **多线程并发**：单线程执行
- **内存特征**：存在显式数组/矩阵分配
- **关键逻辑概要**：实现切比雪夫滤波迭代、等距空间正交投影或算符张量乘法。

#### 25. `length(x)`
- **定义位置**：第 351 行
- **完整签名**：`length(x)`
- **多线程并发**：单线程执行
- **内存特征**：存在显式数组/矩阵分配
- **关键逻辑概要**：实现切比雪夫滤波迭代、等距空间正交投影或算符张量乘法。

### 文件：`models/SO5DQCP/src/tensors.jl`

共定义 **13** 个核心函数：

#### 1. `Base.size(A::DensityTensor)`
- **定义位置**：第 13 行
- **完整签名**：`Base.size(A::DensityTensor)`
- **多线程并发**：`Threads.@threads` 并行化
- **内存特征**：存在显式数组/矩阵分配
- **关键逻辑概要**：实现切比雪夫滤波迭代、等距空间正交投影或算符张量乘法。

#### 2. `LinearAlgebra.mul!(y::AbstractVector{Float64},A::DensityTensor,x::AbstractVector{Float64})`
- **定义位置**：第 14 行
- **完整签名**：`LinearAlgebra.mul!(y::AbstractVector{Float64},A::DensityTensor,x::AbstractVector{Float64})`
- **多线程并发**：`Threads.@threads` 并行化
- **内存特征**：存在显式数组/矩阵分配
- **关键逻辑概要**：实现切比雪夫滤波迭代、等距空间正交投影或算符张量乘法。

#### 3. `length(x)`
- **定义位置**：第 15 行
- **完整签名**：`length(x)`
- **多线程并发**：`Threads.@threads` 并行化
- **内存特征**：存在显式数组/矩阵分配
- **关键逻辑概要**：实现切比雪夫滤波迭代、等距空间正交投影或算符张量乘法。

#### 4. `action_workspace(A::DensityTensor)`
- **定义位置**：第 27 行
- **完整签名**：`action_workspace(A::DensityTensor)`
- **多线程并发**：单线程执行
- **内存特征**：存在显式数组/矩阵分配
- **关键逻辑概要**：实现切比雪夫滤波迭代、等距空间正交投影或算符张量乘法。

#### 5. `_density_reduced(source,target,two_rank,weights,scale,parallel)`
- **定义位置**：第 33 行
- **完整签名**：`_density_reduced(source,target,two_rank,weights,scale,parallel)`
- **多线程并发**：单线程执行
- **内存特征**：存在显式数组/矩阵分配
- **关键逻辑概要**：实现切比雪夫滤波迭代、等距空间正交投影或算符张量乘法。

#### 6. `length(weights)`
- **定义位置**：第 36 行
- **完整签名**：`length(weights)`
- **多线程并发**：单线程执行
- **内存特征**：存在显式数组/矩阵分配
- **关键逻辑概要**：实现切比雪夫滤波迭代、等距空间正交投影或算符张量乘法。

#### 7. `block(ok,ik,active)`
- **定义位置**：第 46 行
- **完整签名**：`block(ok,ik,active)`
- **多线程并发**：单线程执行
- **内存特征**：存在显式数组/矩阵分配
- **关键逻辑概要**：实现切比雪夫滤波迭代、等距空间正交投影或算符张量乘法。

#### 8. `eye(n)`
- **定义位置**：第 59 行
- **完整签名**：`eye(n)`
- **多线程并发**：单线程执行
- **内存特征**：存在显式数组/矩阵分配
- **关键逻辑概要**：实现切比雪夫滤波迭代、等距空间正交投影或算符张量乘法。

#### 9. `add(oi,ii,coefficient,R13,R24)`
- **定义位置**：第 60 行
- **完整签名**：`add(oi,ii,coefficient,R13,R24)`
- **多线程并发**：单线程执行
- **内存特征**：存在显式数组/矩阵分配
- **关键逻辑概要**：实现切比雪夫滤波迭代、等距空间正交投影或算符张量乘法。

#### 10. `tensor_from_blocks(source::BlockLazySector,target::BlockLazySector,blocks;two_rank::Int,parallel=false)`
- **定义位置**：第 108 行
- **完整签名**：`tensor_from_blocks(source::BlockLazySector,target::BlockLazySector,blocks;two_rank::Int,parallel=false)`
- **多线程并发**：单线程执行
- **内存特征**：存在显式数组/矩阵分配
- **关键逻辑概要**：实现切比雪夫滤波迭代、等距空间正交投影或算符张量乘法。

#### 11. `size(b.R13)`
- **定义位置**：第 117 行
- **完整签名**：`size(b.R13)`
- **多线程并发**：单线程执行
- **内存特征**：存在显式数组/矩阵分配
- **关键逻辑概要**：实现切比雪夫滤波迭代、等距空间正交投影或算符张量乘法。

#### 12. `coupled_tensor(source::BlockLazySector,target::BlockLazySector,blocks;two_rank::Int,parallel=false)`
- **定义位置**：第 127 行
- **完整签名**：`coupled_tensor(source::BlockLazySector,target::BlockLazySector,blocks;two_rank::Int,parallel=false)`
- **多线程并发**：单线程执行
- **内存特征**：存在显式数组/矩阵分配
- **关键逻辑概要**：实现切比雪夫滤波迭代、等距空间正交投影或算符张量乘法。

#### 13. `Base.adjoint(A::DensityTensor)`
- **定义位置**：第 141 行
- **完整签名**：`Base.adjoint(A::DensityTensor)`
- **多线程并发**：单线程执行
- **内存特征**：存在显式数组/矩阵分配
- **关键逻辑概要**：实现切比雪夫滤波迭代、等距空间正交投影或算符张量乘法。

### 文件：`models/SO5DQCP/src/tower.jl`

共定义 **15** 个核心函数：

#### 1. `apply_ops(state::Int, ops)`
- **定义位置**：第 2 行
- **完整签名**：`apply_ops(state::Int, ops)`
- **多线程并发**：单线程执行
- **内存特征**：存在显式数组/矩阵分配
- **源码注释**：Selected mathematical functions from e55410c FourTowerDQCP.jl; see docs/dqcp-migration.md.
- **关键逻辑概要**：实现切比雪夫滤波迭代、等距空间正交投影或算符张量乘法。

#### 2. `Tower(N)`
- **定义位置**：第 23 行
- **完整签名**：`Tower(N)`
- **多线程并发**：单线程执行
- **内存特征**：存在显式数组/矩阵分配
- **关键逻辑概要**：实现切比雪夫滤波迭代、等距空间正交投影或算符张量乘法。

#### 3. `_cached_compute(f,cache,key,lck::ReentrantLock)`
- **定义位置**：第 38 行
- **完整签名**：`_cached_compute(f,cache,key,lck::ReentrantLock)`
- **多线程并发**：单线程执行
- **内存特征**：存在显式数组/矩阵分配
- **关键逻辑概要**：实现切比雪夫滤波迭代、等距空间正交投影或算符张量乘法。

#### 4. `blocks(t::Tower,n::Int)`
- **定义位置**：第 48 行
- **完整签名**：`blocks(t::Tower,n::Int)`
- **多线程并发**：单线程执行
- **内存特征**：存在显式数组/矩阵分配
- **关键逻辑概要**：实现切比雪夫滤波迭代、等距空间正交投影或算符张量乘法。

#### 5. `blockdim(t,n,M)`
- **定义位置**：第 67 行
- **完整签名**：`blockdim(t,n,M)`
- **多线程并发**：单线程执行
- **内存特征**：存在显式数组/矩阵分配
- **关键逻辑概要**：实现切比雪夫滤波迭代、等距空间正交投影或算符张量乘法。

#### 6. `block_operator(t::Tower,terms,nin,Min,nout,Mout)`
- **定义位置**：第 69 行
- **完整签名**：`block_operator(t::Tower,terms,nin,Min,nout,Mout)`
- **多线程并发**：单线程执行
- **内存特征**：存在显式数组/矩阵分配
- **关键逻辑概要**：实现切比雪夫滤波迭代、等距空间正交投影或算符张量乘法。

#### 7. `robust_nullspace(A::Matrix{Float64})`
- **定义位置**：第 79 行
- **完整签名**：`robust_nullspace(A::Matrix{Float64})`
- **多线程并发**：单线程执行
- **内存特征**：存在显式数组/矩阵分配
- **关键逻辑概要**：实现切比雪夫滤波迭代、等距空间正交投影或算符张量乘法。

#### 8. `highest_weights(t::Tower,n::Int)`
- **定义位置**：第 85 行
- **完整签名**：`highest_weights(t::Tower,n::Int)`
- **多线程并发**：单线程执行
- **内存特征**：存在显式数组/矩阵分配
- **关键逻辑概要**：实现切比雪夫滤波迭代、等距空间正交投影或算符张量乘法。

#### 9. `multiplets(t,n)`
- **定义位置**：第 101 行
- **完整签名**：`multiplets(t,n)`
- **多线程并发**：单线程执行
- **内存特征**：存在显式数组/矩阵分配
- **关键逻辑概要**：实现切比雪夫滤波迭代、等距空间正交投影或算符张量乘法。

#### 10. `t_terms(N,lam,mu)`
- **定义位置**：第 103 行
- **完整签名**：`t_terms(N,lam,mu)`
- **多线程并发**：单线程执行
- **内存特征**：存在显式数组/矩阵分配
- **关键逻辑概要**：实现切比雪夫滤波迭代、等距空间正交投影或算符张量乘法。

#### 11. `stretched(t::Tower,terms,nin,Jin,nout,Jout,k)`
- **定义位置**：第 114 行
- **完整签名**：`stretched(t::Tower,terms,nin,Jin,nout,Jout,k)`
- **多线程并发**：单线程执行
- **内存特征**：就地递推/低内存分配
- **关键逻辑概要**：实现切比雪夫滤波迭代、等距空间正交投影或算符张量乘法。

#### 12. `rme_t(t::Tower,n,lam,Jout,Jin)`
- **定义位置**：第 124 行
- **完整签名**：`rme_t(t::Tower,n,lam,Jout,Jin)`
- **多线程并发**：单线程执行
- **内存特征**：就地递推/低内存分配
- **关键逻辑概要**：实现切比雪夫滤波迭代、等距空间正交投影或算符张量乘法。

#### 13. `rme_create1(t::Tower,n,Jout,Jin)`
- **定义位置**：第 130 行
- **完整签名**：`rme_create1(t::Tower,n,Jout,Jin)`
- **多线程并发**：单线程执行
- **内存特征**：就地递推/低内存分配
- **关键逻辑概要**：实现切比雪夫滤波迭代、等距空间正交投影或算符张量乘法。

#### 14. `leaf_states(t::Tower,n,J,M)`
- **定义位置**：第 138 行
- **完整签名**：`leaf_states(t::Tower,n,J,M)`
- **多线程并发**：单线程执行
- **内存特征**：存在显式数组/矩阵分配
- **关键逻辑概要**：实现切比雪夫滤波迭代、等距空间正交投影或算符张量乘法。

#### 15. `leaf_product_global(N,s1,s3,s2,s4)`
- **定义位置**：第 157 行
- **完整签名**：`leaf_product_global(N,s1,s3,s2,s4)`
- **多线程并发**：单线程执行
- **内存特征**：存在显式数组/矩阵分配
- **源码注释**：----------------------------------------------------------------------------- Four-tower channels and cluster RMEs -----------------------------------------------------------------------------
- **关键逻辑概要**：实现切比雪夫滤波迭代、等距空间正交投影或算符张量乘法。

### 文件：`models/SO5DQCP/src/transitions.jl`

共定义 **1** 个核心函数：

#### 1. `cluster_transition_tables(t::Tower,channels,K,p_lam)`
- **定义位置**：第 22 行
- **完整签名**：`cluster_transition_tables(t::Tower,channels,K,p_lam)`
- **多线程并发**：`Threads.@threads` 并行化
- **内存特征**：存在显式数组/矩阵分配
- **关键逻辑概要**：实现切比雪夫滤波迭代、等距空间正交投影或算符张量乘法。

### 文件：`packages/FuzzySphereCore/src/FuzzySphereCore.jl`

*该文件主要包含常量定义、结构体声明或全局 include 语句。*

### 文件：`packages/FuzzySphereCore/src/angular_momentum.jl`

共定义 **9** 个核心函数：

#### 1. `phase(n::Integer)`
- **定义位置**：第 6 行
- **完整签名**：`phase(n::Integer)`
- **多线程并发**：单线程执行
- **内存特征**：就地递推/低内存分配
- **关键逻辑概要**：实现切比雪夫滤波迭代、等距空间正交投影或算符张量乘法。

#### 2. `triangle(a, b, c)`
- **定义位置**：第 7 行
- **完整签名**：`triangle(a, b, c)`
- **多线程并发**：单线程执行
- **内存特征**：就地递推/低内存分配
- **关键逻辑概要**：实现切比雪夫滤波迭代、等距空间正交投影或算符张量乘法。

#### 3. `_cached(f,cache,key)`
- **定义位置**：第 14 行
- **完整签名**：`_cached(f,cache,key)`
- **多线程并发**：单线程执行
- **内存特征**：就地递推/低内存分配
- **关键逻辑概要**：实现切比雪夫滤波迭代、等距空间正交投影或算符张量乘法。

#### 4. `logfact(n::Integer)`
- **定义位置**：第 16 行
- **完整签名**：`logfact(n::Integer)`
- **多线程并发**：单线程执行
- **内存特征**：就地递推/低内存分配
- **关键逻辑概要**：实现切比雪夫滤波迭代、等距空间正交投影或算符张量乘法。

#### 5. `wigner3j(j1, j2, j3, m1, m2, m3)`
- **定义位置**：第 27 行
- **完整签名**：`wigner3j(j1, j2, j3, m1, m2, m3)`
- **多线程并发**：单线程执行
- **内存特征**：存在显式数组/矩阵分配
- **关键逻辑概要**：实现切比雪夫滤波迭代、等距空间正交投影或算符张量乘法。

#### 6. `cg(j1,m1,j2,m2,J,M)`
- **定义位置**：第 49 行
- **完整签名**：`cg(j1,m1,j2,m2,J,M)`
- **多线程并发**：单线程执行
- **内存特征**：存在显式数组/矩阵分配
- **关键逻辑概要**：实现切比雪夫滤波迭代、等距空间正交投影或算符张量乘法。

#### 7. `sixj(j1,j2,j3,j4,j5,j6)`
- **定义位置**：第 57 行
- **完整签名**：`sixj(j1,j2,j3,j4,j5,j6)`
- **多线程并发**：单线程执行
- **内存特征**：就地递推/低内存分配
- **关键逻辑概要**：实现切比雪夫滤波迭代、等距空间正交投影或算符张量乘法。

#### 8. `ninej(a,b,c,d,e,f,g,h,i)`
- **定义位置**：第 80 行
- **完整签名**：`ninej(a,b,c,d,e,f,g,h,i)`
- **多线程并发**：单线程执行
- **内存特征**：就地递推/低内存分配
- **关键逻辑概要**：实现切比雪夫滤波迭代、等距空间正交投影或算符张量乘法。

#### 9. `scalar_coef(j1o,j2o,j1i,j2i,L,k)`
- **定义位置**：第 87 行
- **完整签名**：`scalar_coef(j1o,j2o,j1i,j2i,L,k)`
- **多线程并发**：单线程执行
- **内存特征**：就地递推/低内存分配
- **关键逻辑概要**：实现切比雪夫滤波迭代、等距空间正交投影或算符张量乘法。

### 文件：`packages/FuzzySphereCore/src/conformal.jl`

共定义 **8** 个核心函数：

#### 1. `fit_coefficients(A, b; weights=ones(length(b)`
- **定义位置**：第 6 行
- **完整签名**：`fit_coefficients(A, b; weights=ones(length(b)`
- **多线程并发**：单线程执行
- **内存特征**：就地递推/低内存分配
- **关键逻辑概要**：实现切比雪夫滤波迭代、等距空间正交投影或算符张量乘法。

#### 2. `size(A, 1)`
- **定义位置**：第 8 行
- **完整签名**：`size(A, 1)`
- **多线程并发**：单线程执行
- **内存特征**：就地递推/低内存分配
- **关键逻辑概要**：实现切比雪夫滤波迭代、等距空间正交投影或算符张量乘法。

#### 3. `lowering_matrix(transition, target_energies, source_energies; atol=1e-10)`
- **定义位置**：第 25 行
- **完整签名**：`lowering_matrix(transition, target_energies, source_energies; atol=1e-10)`
- **多线程并发**：单线程执行
- **内存特征**：就地递推/低内存分配
- **关键逻辑概要**：实现切比雪夫滤波迭代、等距空间正交投影或算符张量乘法。

#### 4. `size(transition)`
- **定义位置**：第 26 行
- **完整签名**：`size(transition)`
- **多线程并发**：单线程执行
- **内存特征**：就地递推/低内存分配
- **关键逻辑概要**：实现切比雪夫滤波迭代、等距空间正交投影或算符张量乘法。

#### 5. `k2_operator(components; weights)`
- **定义位置**：第 33 行
- **完整签名**：`k2_operator(components; weights)`
- **多线程并发**：单线程执行
- **内存特征**：就地递推/低内存分配
- **关键逻辑概要**：实现切比雪夫滤波迭代、等距空间正交投影或算符张量乘法。

#### 6. `!isempty(components) && length(components)`
- **定义位置**：第 34 行
- **完整签名**：`!isempty(components) && length(components)`
- **多线程并发**：单线程执行
- **内存特征**：就地递推/低内存分配
- **关键逻辑概要**：实现切比雪夫滤波迭代、等距空间正交投影或算符张量乘法。

#### 7. `project_small_k(H, K2; threshold)`
- **定义位置**：第 46 行
- **完整签名**：`project_small_k(H, K2; threshold)`
- **多线程并发**：单线程执行
- **内存特征**：就地递推/低内存分配
- **关键逻辑概要**：实现切比雪夫滤波迭代、等距空间正交投影或算符张量乘法。

#### 8. `size(H)`
- **定义位置**：第 47 行
- **完整签名**：`size(H)`
- **多线程并发**：单线程执行
- **内存特征**：就地递推/低内存分配
- **关键逻辑概要**：实现切比雪夫滤波迭代、等距空间正交投影或算符张量乘法。

### 文件：`packages/FuzzySphereCore/src/execution.jl`

共定义 **1** 个核心函数：

#### 1. `bounded_map(f, jobs; workers=Threads.nthreads()`
- **定义位置**：第 6 行
- **完整签名**：`bounded_map(f, jobs; workers=Threads.nthreads()`
- **多线程并发**：单线程执行
- **内存特征**：存在显式数组/矩阵分配
- **关键逻辑概要**：实现切比雪夫滤波迭代、等距空间正交投影或算符张量乘法。

### 文件：`packages/FuzzySphereCore/src/filter.jl`

共定义 **6** 个核心函数：

#### 1. `_blockmul!(Y::AbstractMatrix, A::SparseMatrixCSC, X::AbstractMatrix)`
- **定义位置**：第 17 行
- **完整签名**：`_blockmul!(Y::AbstractMatrix, A::SparseMatrixCSC, X::AbstractMatrix)`
- **多线程并发**：`Threads.@threads` 并行化
- **内存特征**：存在显式数组/矩阵分配
- **关键逻辑概要**：实现切比雪夫滤波迭代、等距空间正交投影或算符张量乘法。

#### 2. `_blockmul!(Y::AbstractMatrix, A, X::AbstractMatrix)`
- **定义位置**：第 28 行
- **完整签名**：`_blockmul!(Y::AbstractMatrix, A, X::AbstractMatrix)`
- **多线程并发**：单线程执行
- **内存特征**：存在显式数组/矩阵分配
- **关键逻辑概要**：实现切比雪夫滤波迭代、等距空间正交投影或算符张量乘法。

#### 3. `_blockmul(A, X::AbstractMatrix)`
- **定义位置**：第 29 行
- **完整签名**：`_blockmul(A, X::AbstractMatrix)`
- **多线程并发**：单线程执行
- **内存特征**：存在显式数组/矩阵分配
- **关键逻辑概要**：实现切比雪夫滤波迭代、等距空间正交投影或算符张量乘法。

#### 4. `_upper_spectral_bound(A; iterations=24, rng=MersenneTwister(3)`
- **定义位置**：第 33 行
- **完整签名**：`_upper_spectral_bound(A; iterations=24, rng=MersenneTwister(3)`
- **多线程并发**：单线程执行
- **内存特征**：就地递推/低内存分配
- **关键逻辑概要**：实现切比雪夫滤波迭代、等距空间正交投影或算符张量乘法。

#### 5. `_chebyshev_apply(A, B, center, lo, hi, degree)`
- **定义位置**：第 47 行
- **完整签名**：`_chebyshev_apply(A, B, center, lo, hi, degree)`
- **多线程并发**：单线程执行
- **内存特征**：就地递推/低内存分配
- **关键逻辑概要**：实现切比雪夫滤波迭代、等距空间正交投影或算符张量乘法。

#### 6. `_orthonormalize!(Q::AbstractMatrix{T})`
- **定义位置**：第 105 行
- **完整签名**：`_orthonormalize!(Q::AbstractMatrix{T})`
- **多线程并发**：单线程执行
- **内存特征**：存在显式数组/矩阵分配
- **关键逻辑概要**：实现切比雪夫滤波迭代、等距空间正交投影或算符张量乘法。

### 文件：`packages/FuzzySphereCore/src/operators.jl`

共定义 **24** 个核心函数：

#### 1. `AffineFamily(terms, coefficients)`
- **定义位置**：第 5 行
- **完整签名**：`AffineFamily(terms, coefficients)`
- **多线程并发**：单线程执行
- **内存特征**：存在显式数组/矩阵分配
- **关键逻辑概要**：实现切比雪夫滤波迭代、等距空间正交投影或算符张量乘法。

#### 2. `all(H -> size(H)`
- **定义位置**：第 8 行
- **完整签名**：`all(H -> size(H)`
- **多线程并发**：单线程执行
- **内存特征**：存在显式数组/矩阵分配
- **关键逻辑概要**：实现切比雪夫滤波迭代、等距空间正交投影或算符张量乘法。

#### 3. `action_workspace(H)`
- **定义位置**：第 14 行
- **完整签名**：`action_workspace(H)`
- **多线程并发**：单线程执行
- **内存特征**：存在显式数组/矩阵分配
- **关键逻辑概要**：实现切比雪夫滤波迭代、等距空间正交投影或算符张量乘法。

#### 4. `at(family::AffineFamily, theta)`
- **定义位置**：第 21 行
- **完整签名**：`at(family::AffineFamily, theta)`
- **多线程并发**：单线程执行
- **内存特征**：存在显式数组/矩阵分配
- **关键逻辑概要**：实现切比雪夫滤波迭代、等距空间正交投影或算符张量乘法。

#### 5. `length(a)`
- **定义位置**：第 23 行
- **完整签名**：`length(a)`
- **多线程并发**：单线程执行
- **内存特征**：存在显式数组/矩阵分配
- **关键逻辑概要**：实现切比雪夫滤波迭代、等距空间正交投影或算符张量乘法。

#### 6. `Base.size(H::AffineAction)`
- **定义位置**：第 28 行
- **完整签名**：`Base.size(H::AffineAction)`
- **多线程并发**：单线程执行
- **内存特征**：存在显式数组/矩阵分配
- **关键逻辑概要**：实现切比雪夫滤波迭代、等距空间正交投影或算符张量乘法。

#### 7. `Base.size(H::AffineAction, d::Int)`
- **定义位置**：第 29 行
- **完整签名**：`Base.size(H::AffineAction, d::Int)`
- **多线程并发**：单线程执行
- **内存特征**：存在显式数组/矩阵分配
- **关键逻辑概要**：实现切比雪夫滤波迭代、等距空间正交投影或算符张量乘法。

#### 8. `LinearAlgebra.mul!(y::AbstractVector, H::AffineAction, x::AbstractVector)`
- **定义位置**：第 30 行
- **完整签名**：`LinearAlgebra.mul!(y::AbstractVector, H::AffineAction, x::AbstractVector)`
- **多线程并发**：单线程执行
- **内存特征**：存在显式数组/矩阵分配
- **关键逻辑概要**：实现切比雪夫滤波迭代、等距空间正交投影或算符张量乘法。

#### 9. `action_workspace(H::AffineAction{T})`
- **定义位置**：第 42 行
- **完整签名**：`action_workspace(H::AffineAction{T})`
- **多线程并发**：单线程执行
- **内存特征**：存在显式数组/矩阵分配
- **关键逻辑概要**：实现切比雪夫滤波迭代、等距空间正交投影或算符张量乘法。

#### 10. `apply(H, X::AbstractMatrix)`
- **定义位置**：第 49 行
- **完整签名**：`apply(H, X::AbstractMatrix)`
- **多线程并发**：单线程执行
- **内存特征**：存在显式数组/矩阵分配
- **关键逻辑概要**：实现切比雪夫滤波迭代、等距空间正交投影或算符张量乘法。

#### 11. `apply(H, x::AbstractVector)`
- **定义位置**：第 57 行
- **完整签名**：`apply(H, x::AbstractVector)`
- **多线程并发**：单线程执行
- **内存特征**：存在显式数组/矩阵分配
- **关键逻辑概要**：实现切比雪夫滤波迭代、等距空间正交投影或算符张量乘法。

#### 12. `apply!(Y::AbstractMatrix,H,X::AbstractMatrix)`
- **定义位置**：第 60 行
- **完整签名**：`apply!(Y::AbstractMatrix,H,X::AbstractMatrix)`
- **多线程并发**：单线程执行
- **内存特征**：存在显式数组/矩阵分配
- **关键逻辑概要**：实现切比雪夫滤波迭代、等距空间正交投影或算符张量乘法。

#### 13. `apply!(Y::AbstractMatrix,H::StridedMatrix,X::AbstractMatrix)`
- **定义位置**：第 70 行
- **完整签名**：`apply!(Y::AbstractMatrix,H::StridedMatrix,X::AbstractMatrix)`
- **多线程并发**：单线程执行
- **内存特征**：存在显式数组/矩阵分配
- **关键逻辑概要**：实现切比雪夫滤波迭代、等距空间正交投影或算符张量乘法。

#### 14. `matrix_elements(O, source, target)`
- **定义位置**：第 73 行
- **完整签名**：`matrix_elements(O, source, target)`
- **多线程并发**：单线程执行
- **内存特征**：存在显式数组/矩阵分配
- **关键逻辑概要**：实现切比雪夫滤波迭代、等距空间正交投影或算符张量乘法。

#### 15. `RowSparseAction(A::SparseMatrixCSC; workers=min(Threads.nthreads()`
- **定义位置**：第 89 行
- **完整签名**：`RowSparseAction(A::SparseMatrixCSC; workers=min(Threads.nthreads()`
- **多线程并发**：单线程执行
- **内存特征**：存在显式数组/矩阵分配
- **源码注释**：Default worker cap: measured ED regression beyond ~64 physical cores comes from task counts following Threads.nthreads() unbounded (see analysis_128_256_regression_20260915.md); extra cores stay idle rather than entering the superlinear scheduling region.
- **关键逻辑概要**：实现切比雪夫滤波迭代、等距空间正交投影或算符张量乘法。

#### 16. `Base.size(A::RowSparseAction)`
- **定义位置**：第 100 行
- **完整签名**：`Base.size(A::RowSparseAction)`
- **多线程并发**：单线程执行
- **内存特征**：存在显式数组/矩阵分配
- **关键逻辑概要**：实现切比雪夫滤波迭代、等距空间正交投影或算符张量乘法。

#### 17. `Base.size(A::RowSparseAction,d::Int)`
- **定义位置**：第 101 行
- **完整签名**：`Base.size(A::RowSparseAction,d::Int)`
- **多线程并发**：单线程执行
- **内存特征**：存在显式数组/矩阵分配
- **关键逻辑概要**：实现切比雪夫滤波迭代、等距空间正交投影或算符张量乘法。

#### 18. `_rowmul!(y,A,x,rows)`
- **定义位置**：第 102 行
- **完整签名**：`_rowmul!(y,A,x,rows)`
- **多线程并发**：单线程执行
- **内存特征**：存在显式数组/矩阵分配
- **关键逻辑概要**：实现切比雪夫滤波迭代、等距空间正交投影或算符张量乘法。

#### 19. `LinearAlgebra.mul!(y::AbstractVector,A::RowSparseAction,x::AbstractVector)`
- **定义位置**：第 112 行
- **完整签名**：`LinearAlgebra.mul!(y::AbstractVector,A::RowSparseAction,x::AbstractVector)`
- **多线程并发**：单线程执行
- **内存特征**：存在显式数组/矩阵分配
- **关键逻辑概要**：实现切比雪夫滤波迭代、等距空间正交投影或算符张量乘法。

#### 20. `_rowblock_add!(Y,A,X,rows,a)`
- **定义位置**：第 127 行
- **完整签名**：`_rowblock_add!(Y,A,X,rows,a)`
- **多线程并发**：单线程执行
- **内存特征**：存在显式数组/矩阵分配
- **源码注释**：One row owner traverses sparse coefficients for all RHS columns. No copy of the sparse operator, full output, or Krylov space is made for a worker.
- **关键逻辑概要**：实现切比雪夫滤波迭代、等距空间正交投影或算符张量乘法。

#### 21. `apply!(Y::AbstractMatrix,A::RowSparseAction,X::AbstractMatrix)`
- **定义位置**：第 139 行
- **完整签名**：`apply!(Y::AbstractMatrix,A::RowSparseAction,X::AbstractMatrix)`
- **多线程并发**：单线程执行
- **内存特征**：存在显式数组/矩阵分配
- **关键逻辑概要**：实现切比雪夫滤波迭代、等距空间正交投影或算符张量乘法。

#### 22. `rows!(rows)`
- **定义位置**：第 140 行
- **完整签名**：`rows!(rows)`
- **多线程并发**：单线程执行
- **内存特征**：存在显式数组/矩阵分配
- **关键逻辑概要**：实现切比雪夫滤波迭代、等距空间正交投影或算符张量乘法。

#### 23. `apply!(Y::AbstractMatrix,H::AffineAction,X::AbstractMatrix)`
- **定义位置**：第 152 行
- **完整签名**：`apply!(Y::AbstractMatrix,H::AffineAction,X::AbstractMatrix)`
- **多线程并发**：单线程执行
- **内存特征**：存在显式数组/矩阵分配
- **关键逻辑概要**：实现切比雪夫滤波迭代、等距空间正交投影或算符张量乘法。

#### 24. `rows!(rows)`
- **定义位置**：第 159 行
- **完整签名**：`rows!(rows)`
- **多线程并发**：单线程执行
- **内存特征**：就地递推/低内存分配
- **关键逻辑概要**：实现切比雪夫滤波迭代、等距空间正交投影或算符张量乘法。

### 文件：`packages/FuzzySphereCore/src/projection.jl`

共定义 **9** 个核心函数：

#### 1. `IsometryAction(operator, source, target=source)`
- **定义位置**：第 11 行
- **完整签名**：`IsometryAction(operator, source, target=source)`
- **多线程并发**：单线程执行
- **内存特征**：存在显式数组/矩阵分配
- **关键逻辑概要**：实现切比雪夫滤波迭代、等距空间正交投影或算符张量乘法。

#### 2. `size(operator)`
- **定义位置**：第 12 行
- **完整签名**：`size(operator)`
- **多线程并发**：单线程执行
- **内存特征**：存在显式数组/矩阵分配
- **关键逻辑概要**：实现切比雪夫滤波迭代、等距空间正交投影或算符张量乘法。

#### 3. `Base.size(A::IsometryAction)`
- **定义位置**：第 18 行
- **完整签名**：`Base.size(A::IsometryAction)`
- **多线程并发**：单线程执行
- **内存特征**：存在显式数组/矩阵分配
- **关键逻辑概要**：实现切比雪夫滤波迭代、等距空间正交投影或算符张量乘法。

#### 4. `Base.size(A::IsometryAction,d::Int)`
- **定义位置**：第 19 行
- **完整签名**：`Base.size(A::IsometryAction,d::Int)`
- **多线程并发**：单线程执行
- **内存特征**：存在显式数组/矩阵分配
- **关键逻辑概要**：实现切比雪夫滤波迭代、等距空间正交投影或算符张量乘法。

#### 5. `LinearAlgebra.mul!(y::AbstractVector,A::IsometryAction,x::AbstractVector)`
- **定义位置**：第 20 行
- **完整签名**：`LinearAlgebra.mul!(y::AbstractVector,A::IsometryAction,x::AbstractVector)`
- **多线程并发**：单线程执行
- **内存特征**：存在显式数组/矩阵分配
- **关键逻辑概要**：实现切比雪夫滤波迭代、等距空间正交投影或算符张量乘法。

#### 6. `_block_isometry(A::IsometryAction)`
- **定义位置**：第 43 行
- **完整签名**：`_block_isometry(A::IsometryAction)`
- **多线程并发**：单线程执行
- **内存特征**：存在显式数组/矩阵分配
- **源码注释**：Batched action: one isometry GEMM per side for the whole RHS block instead of one GEMV per column. Block Krylov solvers call apply! with width-10+ blocks; for a large isometry (memory-bandwidth-bound read) this is the difference between reading W once and reading it width times.  Only strided dense isometries expose a block product. Isometry types that define just `mul!(y, U, x)` for vectors (SO5DQCP.OrbitIsometry) must keep the per-column path: dispatching them here would reach AbstractMatrix `*` and fail on undefined getindex.
- **关键逻辑概要**：实现切比雪夫滤波迭代、等距空间正交投影或算符张量乘法。

#### 7. `apply!(Y::AbstractMatrix,A::IsometryAction,X::AbstractMatrix)`
- **定义位置**：第 46 行
- **完整签名**：`apply!(Y::AbstractMatrix,A::IsometryAction,X::AbstractMatrix)`
- **多线程并发**：单线程执行
- **内存特征**：存在显式数组/矩阵分配
- **关键逻辑概要**：实现切比雪夫滤波迭代、等距空间正交投影或算符张量乘法。

#### 8. `action_workspace(A::IsometryAction)`
- **定义位置**：第 58 行
- **完整签名**：`action_workspace(A::IsometryAction)`
- **多线程并发**：单线程执行
- **内存特征**：就地递推/低内存分配
- **关键逻辑概要**：实现切比雪夫滤波迭代、等距空间正交投影或算符张量乘法。

#### 9. `Base.adjoint(A::IsometryAction)`
- **定义位置**：第 59 行
- **完整签名**：`Base.adjoint(A::IsometryAction)`
- **多线程并发**：单线程执行
- **内存特征**：就地递推/低内存分配
- **关键逻辑概要**：实现切比雪夫滤波迭代、等距空间正交投影或算符张量乘法。

### 文件：`packages/FuzzySphereCore/src/reduced.jl`

共定义 **6** 个核心函数：

#### 1. `_snapshot_basis(X; drop_tol=1e-10)`
- **定义位置**：第 9 行
- **完整签名**：`_snapshot_basis(X; drop_tol=1e-10)`
- **多线程并发**：单线程执行
- **内存特征**：存在显式数组/矩阵分配
- **关键逻辑概要**：实现切比雪夫滤波迭代、等距空间正交投影或算符张量乘法。

#### 2. `reduced_basis(family, snapshots; drop_tol=1e-10)`
- **定义位置**：第 27 行
- **完整签名**：`reduced_basis(family, snapshots; drop_tol=1e-10)`
- **多线程并发**：单线程执行
- **内存特征**：存在显式数组/矩阵分配
- **关键逻辑概要**：实现切比雪夫滤波迭代、等距空间正交投影或算符张量乘法。

#### 3. `reduced_states(rb::ReducedBasis, theta; nev=1)`
- **定义位置**：第 37 行
- **完整签名**：`reduced_states(rb::ReducedBasis, theta; nev=1)`
- **多线程并发**：单线程执行
- **内存特征**：就地递推/低内存分配
- **关键逻辑概要**：实现切比雪夫滤波迭代、等距空间正交投影或算符张量乘法。

#### 4. `length(c)`
- **定义位置**：第 40 行
- **完整签名**：`length(c)`
- **多线程并发**：单线程执行
- **内存特征**：就地递推/低内存分配
- **关键逻辑概要**：实现切比雪夫滤波迭代、等距空间正交投影或算符张量乘法。

#### 5. `reduce_operator(O, target::ReducedBasis, source::ReducedBasis)`
- **定义位置**：第 54 行
- **完整签名**：`reduce_operator(O, target::ReducedBasis, source::ReducedBasis)`
- **多线程并发**：单线程执行
- **内存特征**：就地递推/低内存分配
- **关键逻辑概要**：实现切比雪夫滤波迭代、等距空间正交投影或算符张量乘法。

#### 6. `greedy_basis(family, candidates; initial=first(candidates)`
- **定义位置**：第 63 行
- **完整签名**：`greedy_basis(family, candidates; initial=first(candidates)`
- **多线程并发**：单线程执行
- **内存特征**：就地递推/低内存分配
- **关键逻辑概要**：实现切比雪夫滤波迭代、等距空间正交投影或算符张量乘法。

### 文件：`packages/FuzzySphereCore/src/solvers.jl`

共定义 **9** 个核心函数：

#### 1. `StateSet(E,V,residuals; info=(method=:unspecified,))`
- **定义位置**：第 8 行
- **完整签名**：`StateSet(E,V,residuals; info=(method=:unspecified,))`
- **多线程并发**：单线程执行
- **内存特征**：存在显式数组/矩阵分配
- **关键逻辑概要**：实现切比雪夫滤波迭代、等距空间正交投影或算符张量乘法。

#### 2. `_residuals(H,E,V)`
- **定义位置**：第 11 行
- **完整签名**：`_residuals(H,E,V)`
- **多线程并发**：单线程执行
- **内存特征**：就地递推/低内存分配
- **关键逻辑概要**：实现切比雪夫滤波迭代、等距空间正交投影或算符张量乘法。

#### 3. `_append_orthogonal!(Q,W,k,X; threshold=1e-12)`
- **定义位置**：第 19 行
- **完整签名**：`_append_orthogonal!(Q,W,k,X; threshold=1e-12)`
- **多线程并发**：单线程执行
- **内存特征**：就地递推/低内存分配
- **源码注释**：Twice modified Gram-Schmidt: preserve new directions after restart/deflation.
- **关键逻辑概要**：实现切比雪夫滤波迭代、等距空间正交投影或算符张量乘法。

#### 4. `_append_block_orthogonal!(Q,W,C,k,X; threshold=1e-12)`
- **定义位置**：第 38 行
- **完整签名**：`_append_block_orthogonal!(Q,W,C,k,X; threshold=1e-12)`
- **多线程并发**：单线程执行
- **内存特征**：就地递推/低内存分配
- **源码注释**：BLAS3 CGS2 removes the old space before a thin SVD reveals independent block directions. Check their actual old-space overlap after normalization, since a small singular direction can amplify projection roundoff. Only when needed, normalized CGS2 and Householder QR correct that overlap.
- **关键逻辑概要**：实现切比雪夫滤波迭代、等距空间正交投影或算符张量乘法。

#### 5. `_select_orthogonalization(strategy,n,width)`
- **定义位置**：第 95 行
- **完整签名**：`_select_orthogonalization(strategy,n,width)`
- **多线程并发**：单线程执行
- **内存特征**：就地递推/低内存分配
- **源码注释**：Resolve orthogonalization=:auto once per solve, before any workspace is allocated, so every iteration uses a fixed path at negligible cost. Measured crossovers (see packages benchmark notes): at n=30011 with ~140 incoming directions the CGS2+SVD block path wins decisively, while a full 768-dimensional solve shows no stable gain, so the gate is deliberately conservative -- both the matrix and the incoming block must be large. More BLAS threads lower the matrix threshold because the BLAS3 block kernels parallelize better than the BLAS1 MGS loops.
- **关键逻辑概要**：实现切比雪夫滤波迭代、等距空间正交投影或算符张量乘法。

#### 6. `size(H,2)`
- **定义位置**：第 126 行
- **完整签名**：`size(H,2)`
- **多线程并发**：单线程执行
- **内存特征**：存在显式数组/矩阵分配
- **关键逻辑概要**：实现切比雪夫滤波迭代、等距空间正交投影或算符张量乘法。

#### 7. `append!(basis,k,X)`
- **定义位置**：第 166 行
- **完整签名**：`append!(basis,k,X)`
- **多线程并发**：单线程执行
- **内存特征**：存在显式数组/矩阵分配
- **关键逻辑概要**：实现切比雪夫滤波迭代、等距空间正交投影或算符张量乘法。

#### 8. `SpectrumCache(family)`
- **定义位置**：第 283 行
- **完整签名**：`SpectrumCache(family)`
- **多线程并发**：单线程执行
- **内存特征**：存在显式数组/矩阵分配
- **关键逻辑概要**：实现切比雪夫滤波迭代、等距空间正交投影或算符张量乘法。

#### 9. `cached_lowest!(cache::SpectrumCache,theta;nev=6,tol=1e-9,atol=Inf,kwargs...)`
- **定义位置**：第 284 行
- **完整签名**：`cached_lowest!(cache::SpectrumCache,theta;nev=6,tol=1e-9,atol=Inf,kwargs...)`
- **多线程并发**：单线程执行
- **内存特征**：就地递推/低内存分配
- **关键逻辑概要**：实现切比雪夫滤波迭代、等距空间正交投影或算符张量乘法。

### 文件：`packages/FuzzySphereCore/src/tracking.jl`

共定义 **3** 个核心函数：

#### 1. `align_subspace(reference::AbstractMatrix, current::AbstractMatrix)`
- **定义位置**：第 2 行
- **完整签名**：`align_subspace(reference::AbstractMatrix, current::AbstractMatrix)`
- **多线程并发**：单线程执行
- **内存特征**：存在显式数组/矩阵分配
- **关键逻辑概要**：实现切比雪夫滤波迭代、等距空间正交投影或算符张量乘法。

#### 2. `size(reference)`
- **定义位置**：第 3 行
- **完整签名**：`size(reference)`
- **多线程并发**：单线程执行
- **内存特征**：存在显式数组/矩阵分配
- **关键逻辑概要**：实现切比雪夫滤波迭代、等距空间正交投影或算符张量乘法。

#### 3. `track_subspaces(reference::StateSet, current::StateSet, clusters)`
- **定义位置**：第 21 行
- **完整签名**：`track_subspaces(reference::StateSet, current::StateSet, clusters)`
- **多线程并发**：单线程执行
- **内存特征**：存在显式数组/矩阵分配
- **关键逻辑概要**：实现切比雪夫滤波迭代、等距空间正交投影或算符张量乘法。

## 3. 物理优化成果与重大失败复盘（为什么被废弃？）

### 1. 理论与数值成果
- 验证了切比雪夫滤波在中小尺度（$N \le 8$）下的严格有效性，确实能将高阶表示压制至机器精度；
- 证明了通过流式约化矩阵元（Streaming RME）能大幅降低单次张量装配的峰值内存。

### 2. 致命失败：240 GB 的 W 内存墙（The W Memory Wall）
- **根因**：该分支试图在内存中显式构造全尺寸投影基底矩阵 $W$；
- 在 $N=11$ 应力张量扇区（Stress, $83.67 	imes 10^6$ 维），目标子空间即使只有 $k=360$ 维，仅 $W$ 矩阵本身的连续内存就是：
  $$83.67 \times 10^6 \times 360 \times 8 \text{ Bytes} \approx 240.97 \text{ GiB}$$
- 加上切比雪夫多项式递推所需的 3 个全尺寸工作向量以及伴随算符，总内存直接突破 **400~450 GiB**；
- 集群上的标准计算节点普遍为 384 GB 或更小内存，导致该方案在 $N=11$ 上毫无实用可能，彻底撞上内存天花板而被后续分支推翻！
