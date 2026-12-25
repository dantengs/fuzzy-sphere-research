# 分支深度技术审计报告：`codex/fuzzy-sphere-physics-core-kimi`

## 1. 分支定位与物理脉络
该分支是模糊球量子多体计算核心从单模型散乱代码走向**统一物理内核（Unified Physics Core）**的关键演进分支。
其物理核心目标是：
1. **多模型规范化统一包装**：将 $O(5)$ 矢量模型（`models/O5Vector`）与 $SO(5)$ DQCP 模型（`models/SO5DQCP`）的共有数学物理抽象下沉至 `packages/FuzzySphereCore`。
2. **最高权态迭代筛选（Flavor Highest-Weight Iteration）**：首次在 $O(5)$ 模型中引入 `flavor_hw.jl` 与 `flavor_hw_iter.jl`，利用李代数正根湮灭条件筛选最高权态。
3. **分块惰性扇区组装与自适应核调度**：引入 `design_auto_core_selection_20260915.md` 与多体块分解，试图解决 $N=9, N=10$ 尺度下的计算扩展性。

## 2. 源码全函数详尽审计（Function-by-Function Audit）

### 文件：`experiments/compare_single_job.jl`

共定义 **7** 个核心函数：

#### 1. `low_subspace_distance(reference, candidate; count=3)`
- **定义位置**：第 8 行
- **完整签名**：`low_subspace_distance(reference, candidate; count=3)`
- **多线程并发**：单线程执行（潜在多核并发盲区）
- **内存特征**：存在显式数组/字典内存分配
- **关键逻辑概要**：实现相关算符矩阵元、张量装配或投影收缩逻辑。

#### 2. `size(reference,1)`
- **定义位置**：第 9 行
- **完整签名**：`size(reference,1)`
- **多线程并发**：单线程执行（潜在多核并发盲区）
- **内存特征**：存在显式数组/字典内存分配
- **关键逻辑概要**：实现相关算符矩阵元、张量装配或投影收缩逻辑。

#### 3. `basis(V)`
- **定义位置**：第 12 行
- **完整签名**：`basis(V)`
- **多线程并发**：单线程执行（潜在多核并发盲区）
- **内存特征**：存在显式数组/字典内存分配
- **关键逻辑概要**：实现相关算符矩阵元、张量装配或投影收缩逻辑。

#### 4. `compare_single_job(root; repetitions=3)`
- **定义位置**：第 24 行
- **完整签名**：`compare_single_job(root; repetitions=3)`
- **多线程并发**：单线程执行（潜在多核并发盲区）
- **内存特征**：存在显式数组/字典内存分配
- **关键逻辑概要**：实现相关算符矩阵元、张量装配或投影收缩逻辑。

#### 5. `committed(summary)`
- **定义位置**：第 45 行
- **完整签名**：`committed(summary)`
- **多线程并发**：单线程执行（潜在多核并发盲区）
- **内存特征**：存在显式数组/字典内存分配
- **关键逻辑概要**：实现相关算符矩阵元、张量装配或投影收缩逻辑。

#### 6. `size(a.x)`
- **定义位置**：第 74 行
- **完整签名**：`size(a.x)`
- **多线程并发**：单线程执行（潜在多核并发盲区）
- **内存特征**：存在显式数组/字典内存分配
- **关键逻辑概要**：实现相关算符矩阵元、张量装配或投影收缩逻辑。

#### 7. `length(a.E)`
- **定义位置**：第 106 行
- **完整签名**：`length(a.E)`
- **多线程并发**：单线程执行（潜在多核并发盲区）
- **内存特征**：就地变换/低分配操作
- **关键逻辑概要**：实现相关算符矩阵元、张量装配或投影收缩逻辑。

### 文件：`experiments/compressed_sector.jl`

共定义 **2** 个核心函数：

#### 1. `summary_line(io, key, value)`
- **定义位置**：第 16 行
- **完整签名**：`summary_line(io, key, value)`
- **多线程并发**：单线程执行（潜在多核并发盲区）
- **内存特征**：存在显式数组/字典内存分配
- **关键逻辑概要**：实现相关算符矩阵元、张量装配或投影收缩逻辑。

#### 2. `run_sector(mode, N, L, q1, parity, casimir, outdir, nev)`
- **定义位置**：第 22 行
- **完整签名**：`run_sector(mode, N, L, q1, parity, casimir, outdir, nev)`
- **多线程并发**：单线程执行（潜在多核并发盲区）
- **内存特征**：存在显式数组/字典内存分配
- **关键逻辑概要**：实现相关算符矩阵元、张量装配或投影收缩逻辑。

### 文件：`experiments/dqcp_n8_window_refine.jl`

共定义 **9** 个核心函数：

#### 1. `refinement_saved(path,sector)`
- **定义位置**：第 5 行
- **完整签名**：`refinement_saved(path,sector)`
- **多线程并发**：单线程执行（潜在多核并发盲区）
- **内存特征**：存在显式数组/字典内存分配
- **关键逻辑概要**：实现相关算符矩阵元、张量装配或投影收缩逻辑。

#### 2. `refinement_audit(s,p,theta;name)`
- **定义位置**：第 14 行
- **完整签名**：`refinement_audit(s,p,theta;name)`
- **多线程并发**：单线程执行（潜在多核并发盲区）
- **内存特征**：存在显式数组/字典内存分配
- **关键逻辑概要**：实现相关算符矩阵元、张量装配或投影收缩逻辑。

#### 3. `size(s.V,1)`
- **定义位置**：第 15 行
- **完整签名**：`size(s.V,1)`
- **多线程并发**：单线程执行（潜在多核并发盲区）
- **内存特征**：存在显式数组/字典内存分配
- **关键逻辑概要**：实现相关算符矩阵元、张量装配或投影收缩逻辑。

#### 4. `run_dqcp_window_refinement(baseline_output,output)`
- **定义位置**：第 25 行
- **完整签名**：`run_dqcp_window_refinement(baseline_output,output)`
- **多线程并发**：单线程执行（潜在多核并发盲区）
- **内存特征**：存在显式数组/字典内存分配
- **关键逻辑概要**：实现相关算符矩阵元、张量装配或投影收缩逻辑。

#### 5. `measured(f,label)`
- **定义位置**：第 30 行
- **完整签名**：`measured(f,label)`
- **多线程并发**：单线程执行（潜在多核并发盲区）
- **内存特征**：存在显式数组/字典内存分配
- **关键逻辑概要**：实现相关算符矩阵元、张量装配或投影收缩逻辑。

#### 6. `ope(vacuum,singlet)`
- **定义位置**：第 68 行
- **完整签名**：`ope(vacuum,singlet)`
- **多线程并发**：单线程执行（潜在多核并发盲区）
- **内存特征**：就地变换/低分配操作
- **关键逻辑概要**：实现相关算符矩阵元、张量装配或投影收缩逻辑。

#### 7. `describe_projection(s,r)`
- **定义位置**：第 78 行
- **完整签名**：`describe_projection(s,r)`
- **多线程并发**：单线程执行（潜在多核并发盲区）
- **内存特征**：存在显式数组/字典内存分配
- **关键逻辑概要**：实现相关算符矩阵元、张量装配或投影收缩逻辑。

#### 8. `solve_source(delta)`
- **定义位置**：第 117 行
- **完整签名**：`solve_source(delta)`
- **多线程并发**：单线程执行（潜在多核并发盲区）
- **内存特征**：存在显式数组/字典内存分配
- **关键逻辑概要**：实现相关算符矩阵元、张量装配或投影收缩逻辑。

#### 9. `length(ARGS)`
- **定义位置**：第 204 行
- **完整签名**：`length(ARGS)`
- **多线程并发**：单线程执行（潜在多核并发盲区）
- **内存特征**：就地变换/低分配操作
- **关键逻辑概要**：实现相关算符矩阵元、张量装配或投影收缩逻辑。

### 文件：`experiments/dqcp_n9.jl`

共定义 **1** 个核心函数：

#### 1. `main()`
- **定义位置**：第 5 行
- **完整签名**：`main()`
- **多线程并发**：单线程执行（潜在多核并发盲区）
- **内存特征**：存在显式数组/字典内存分配
- **关键逻辑概要**：实现相关算符矩阵元、张量装配或投影收缩逻辑。

### 文件：`experiments/measure_so5_singlets.jl`

共定义 **1** 个核心函数：

#### 1. `count_irreps(ev)`
- **定义位置**：第 6 行
- **完整签名**：`count_irreps(ev)`
- **多线程并发**：单线程执行（潜在多核并发盲区）
- **内存特征**：存在显式数组/字典内存分配
- **关键逻辑概要**：实现相关算符矩阵元、张量装配或投影收缩逻辑。

### 文件：`experiments/n10_stages.jl`

共定义 **12** 个核心函数：

#### 1. `write_atomic_jls(path,value)`
- **定义位置**：第 28 行
- **完整签名**：`write_atomic_jls(path,value)`
- **多线程并发**：单线程执行（潜在多核并发盲区）
- **内存特征**：就地变换/低分配操作
- **关键逻辑概要**：实现相关算符矩阵元、张量装配或投影收缩逻辑。

#### 2. `write_atomic_text(path,text)`
- **定义位置**：第 35 行
- **完整签名**：`write_atomic_text(path,text)`
- **多线程并发**：单线程执行（潜在多核并发盲区）
- **内存特征**：就地变换/低分配操作
- **关键逻辑概要**：实现相关算符矩阵元、张量装配或投影收缩逻辑。

#### 3. `wait_jls(path;timeout=ANCHOR_WAIT_SECONDS,poll=60)`
- **定义位置**：第 42 行
- **完整签名**：`wait_jls(path;timeout=ANCHOR_WAIT_SECONDS,poll=60)`
- **多线程并发**：单线程执行（潜在多核并发盲区）
- **内存特征**：存在显式数组/字典内存分配
- **关键逻辑概要**：实现相关算符矩阵元、张量装配或投影收缩逻辑。

#### 4. `run_sector(model,N,sector,output)`
- **定义位置**：第 58 行
- **完整签名**：`run_sector(model,N,sector,output)`
- **多线程并发**：单线程执行（潜在多核并发盲区）
- **内存特征**：存在显式数组/字典内存分配
- **关键逻辑概要**：实现相关算符矩阵元、张量装配或投影收缩逻辑。

#### 5. `measured(f,label)`
- **定义位置**：第 61 行
- **完整签名**：`measured(f,label)`
- **多线程并发**：单线程执行（潜在多核并发盲区）
- **内存特征**：就地变换/低分配操作
- **关键逻辑概要**：实现相关算符矩阵元、张量装配或投影收缩逻辑。

#### 6. `saved(s;filename=sector)`
- **定义位置**：第 73 行
- **完整签名**：`saved(s;filename=sector)`
- **多线程并发**：单线程执行（潜在多核并发盲区）
- **内存特征**：就地变换/低分配操作
- **关键逻辑概要**：实现相关算符矩阵元、张量装配或投影收缩逻辑。

#### 7. `load_states(output,filename)`
- **定义位置**：第 141 行
- **完整签名**：`load_states(output,filename)`
- **多线程并发**：单线程执行（潜在多核并发盲区）
- **内存特征**：存在显式数组/字典内存分配
- **关键逻辑概要**：实现相关算符矩阵元、张量装配或投影收缩逻辑。

#### 8. `run_analysis(model,N,output)`
- **定义位置**：第 151 行
- **完整签名**：`run_analysis(model,N,output)`
- **多线程并发**：单线程执行（潜在多核并发盲区）
- **内存特征**：存在显式数组/字典内存分配
- **关键逻辑概要**：实现相关算符矩阵元、张量装配或投影收缩逻辑。

#### 9. `measured(f,label)`
- **定义位置**：第 158 行
- **完整签名**：`measured(f,label)`
- **多线程并发**：单线程执行（潜在多核并发盲区）
- **内存特征**：存在显式数组/字典内存分配
- **关键逻辑概要**：实现相关算符矩阵元、张量装配或投影收缩逻辑。

#### 10. `ope(a,b)`
- **定义位置**：第 184 行
- **完整签名**：`ope(a,b)`
- **多线程并发**：单线程执行（潜在多核并发盲区）
- **内存特征**：就地变换/低分配操作
- **关键逻辑概要**：实现相关算符矩阵元、张量装配或投影收缩逻辑。

#### 11. `matched_projection(r)`
- **定义位置**：第 186 行
- **完整签名**：`matched_projection(r)`
- **多线程并发**：单线程执行（潜在多核并发盲区）
- **内存特征**：就地变换/低分配操作
- **关键逻辑概要**：实现相关算符矩阵元、张量装配或投影收缩逻辑。

#### 12. `groups(x,ids)`
- **定义位置**：第 220 行
- **完整签名**：`groups(x,ids)`
- **多线程并发**：单线程执行（潜在多核并发盲区）
- **内存特征**：存在显式数组/字典内存分配
- **关键逻辑概要**：实现相关算符矩阵元、张量装配或投影收缩逻辑。

### 文件：`experiments/n8_pipeline.jl`

共定义 **14** 个核心函数：

#### 1. `cached_window(cache,theta,cutoff;initial=12,maxstates=160,tol=1e-8,atol=1e-7)`
- **定义位置**：第 8 行
- **完整签名**：`cached_window(cache,theta,cutoff;initial=12,maxstates=160,tol=1e-8,atol=1e-7)`
- **多线程并发**：单线程执行（潜在多核并发盲区）
- **内存特征**：存在显式数组/字典内存分配
- **关键逻辑概要**：实现相关算符矩阵元、张量装配或投影收缩逻辑。

#### 2. `model_preparation(model,N;parallel=true,operator_cache=nothing)`
- **定义位置**：第 29 行
- **完整签名**：`model_preparation(model,N;parallel=true,operator_cache=nothing)`
- **多线程并发**：单线程执行（潜在多核并发盲区）
- **内存特征**：存在显式数组/字典内存分配
- **关键逻辑概要**：实现相关算符矩阵元、张量装配或投影收缩逻辑。

#### 3. `prepare_o5(L;vector=false)`
- **定义位置**：第 33 行
- **完整签名**：`prepare_o5(L;vector=false)`
- **多线程并发**：单线程执行（潜在多核并发盲区）
- **内存特征**：存在显式数组/字典内存分配
- **关键逻辑概要**：实现相关算符矩阵元、张量装配或投影收缩逻辑。

#### 4. `length(stored.H_terms)`
- **定义位置**：第 43 行
- **完整签名**：`length(stored.H_terms)`
- **多线程并发**：单线程执行（潜在多核并发盲区）
- **内存特征**：存在显式数组/字典内存分配
- **关键逻辑概要**：实现相关算符矩阵元、张量装配或投影收缩逻辑。

#### 5. `size(stored.C2)`
- **定义位置**：第 44 行
- **完整签名**：`size(stored.C2)`
- **多线程并发**：单线程执行（潜在多核并发盲区）
- **内存特征**：存在显式数组/字典内存分配
- **关键逻辑概要**：实现相关算符矩阵元、张量装配或投影收缩逻辑。

#### 6. `prepare_dqcp(L;vector=false)`
- **定义位置**：第 66 行
- **完整签名**：`prepare_dqcp(L;vector=false)`
- **多线程并发**：单线程执行（潜在多核并发盲区）
- **内存特征**：就地变换/低分配操作
- **关键逻辑概要**：实现相关算符矩阵元、张量装配或投影收缩逻辑。

#### 7. `scalar_projection(candidates,s,t,stress,theta,model;threshold=0.25,raw_scale=nothing)`
- **定义位置**：第 78 行
- **完整签名**：`scalar_projection(candidates,s,t,stress,theta,model;threshold=0.25,raw_scale=nothing)`
- **多线程并发**：单线程执行（潜在多核并发盲区）
- **内存特征**：就地变换/低分配操作
- **关键逻辑概要**：实现相关算符矩阵元、张量装配或投影收缩逻辑。

#### 8. `project(lambda)`
- **定义位置**：第 91 行
- **完整签名**：`project(lambda)`
- **多线程并发**：单线程执行（潜在多核并发盲区）
- **内存特征**：存在显式数组/字典内存分配
- **关键逻辑概要**：实现相关算符矩阵元、张量装配或投影收缩逻辑。

#### 9. `run_pipeline(model,N,output)`
- **定义位置**：第 134 行
- **完整签名**：`run_pipeline(model,N,output)`
- **多线程并发**：单线程执行（潜在多核并发盲区）
- **内存特征**：存在显式数组/字典内存分配
- **关键逻辑概要**：实现相关算符矩阵元、张量装配或投影收缩逻辑。

#### 10. `measured(f,label)`
- **定义位置**：第 137 行
- **完整签名**：`measured(f,label)`
- **多线程并发**：单线程执行（潜在多核并发盲区）
- **内存特征**：存在显式数组/字典内存分配
- **关键逻辑概要**：实现相关算符矩阵元、张量装配或投影收缩逻辑。

#### 11. `saved(s,key;filename=key)`
- **定义位置**：第 149 行
- **完整签名**：`saved(s,key;filename=key)`
- **多线程并发**：单线程执行（潜在多核并发盲区）
- **内存特征**：存在显式数组/字典内存分配
- **关键逻辑概要**：实现相关算符矩阵元、张量装配或投影收缩逻辑。

#### 12. `ope(a,b)`
- **定义位置**：第 184 行
- **完整签名**：`ope(a,b)`
- **多线程并发**：单线程执行（潜在多核并发盲区）
- **内存特征**：就地变换/低分配操作
- **关键逻辑概要**：实现相关算符矩阵元、张量装配或投影收缩逻辑。

#### 13. `matched_projection(r)`
- **定义位置**：第 186 行
- **完整签名**：`matched_projection(r)`
- **多线程并发**：单线程执行（潜在多核并发盲区）
- **内存特征**：就地变换/低分配操作
- **关键逻辑概要**：实现相关算符矩阵元、张量装配或投影收缩逻辑。

#### 14. `groups(x,ids)`
- **定义位置**：第 220 行
- **完整签名**：`groups(x,ids)`
- **多线程并发**：单线程执行（潜在多核并发盲区）
- **内存特征**：存在显式数组/字典内存分配
- **源码注释**：Only pair equal-size energy clusters within the same Casimir channel.
- **关键逻辑概要**：实现相关算符矩阵元、张量装配或投影收缩逻辑。

### 文件：`experiments/n8_reuse.jl`

*该文件主要包含常量定义、结构体声明或全局 include 语句。*

### 文件：`experiments/o5_conformal.jl`

*该文件主要包含常量定义、结构体声明或全局 include 语句。*

### 文件：`experiments/o5_n8_rbm_refine.jl`

共定义 **3** 个核心函数：

#### 1. `refine_o5_rbm(input,output)`
- **定义位置**：第 5 行
- **完整签名**：`refine_o5_rbm(input,output)`
- **多线程并发**：单线程执行（潜在多核并发盲区）
- **内存特征**：存在显式数组/字典内存分配
- **关键逻辑概要**：实现相关算符矩阵元、张量装配或投影收缩逻辑。

#### 2. `point(u,h)`
- **定义位置**：第 27 行
- **完整签名**：`point(u,h)`
- **多线程并发**：单线程执行（潜在多核并发盲区）
- **内存特征**：存在显式数组/字典内存分配
- **关键逻辑概要**：实现相关算符矩阵元、张量装配或投影收缩逻辑。

#### 3. `length(ARGS)`
- **定义位置**：第 57 行
- **完整签名**：`length(ARGS)`
- **多线程并发**：单线程执行（潜在多核并发盲区）
- **内存特征**：就地变换/低分配操作
- **关键逻辑概要**：实现相关算符矩阵元、张量装配或投影收缩逻辑。

### 文件：`experiments/raw_coordinates.jl`

共定义 **6** 个核心函数：

#### 1. `_raw_config(config,key)`
- **定义位置**：第 4 行
- **完整签名**：`_raw_config(config,key)`
- **多线程并发**：单线程执行（潜在多核并发盲区）
- **内存特征**：存在显式数组/字典内存分配
- **关键逻辑概要**：实现相关算符矩阵元、张量装配或投影收缩逻辑。

#### 2. `raw_basis(config)`
- **定义位置**：第 10 行
- **完整签名**：`raw_basis(config)`
- **多线程并发**：单线程执行（潜在多核并发盲区）
- **内存特征**：存在显式数组/字典内存分配
- **关键逻辑概要**：实现相关算符矩阵元、张量装配或投影收缩逻辑。

#### 3. `_raw_sector(sector)`
- **定义位置**：第 28 行
- **完整签名**：`_raw_sector(sector)`
- **多线程并发**：单线程执行（潜在多核并发盲区）
- **内存特征**：存在显式数组/字典内存分配
- **关键逻辑概要**：实现相关算符矩阵元、张量装配或投影收缩逻辑。

#### 4. `raw_prepare(config,sector,seed)`
- **定义位置**：第 35 行
- **完整签名**：`raw_prepare(config,sector,seed)`
- **多线程并发**：单线程执行（潜在多核并发盲区）
- **内存特征**：存在显式数组/字典内存分配
- **关键逻辑概要**：实现相关算符矩阵元、张量装配或投影收缩逻辑。

#### 5. `raw_coordinates(p,model)`
- **定义位置**：第 59 行
- **完整签名**：`raw_coordinates(p,model)`
- **多线程并发**：单线程执行（潜在多核并发盲区）
- **内存特征**：存在显式数组/字典内存分配
- **关键逻辑概要**：实现相关算符矩阵元、张量装配或投影收缩逻辑。

#### 6. `raw_restore(config,c,seed)`
- **定义位置**：第 76 行
- **完整签名**：`raw_restore(config,c,seed)`
- **多线程并发**：单线程执行（潜在多核并发盲区）
- **内存特征**：存在显式数组/字典内存分配
- **关键逻辑概要**：实现相关算符矩阵元、张量装配或投影收缩逻辑。

### 文件：`experiments/raw_helpers.jl`

共定义 **5** 个核心函数：

#### 1. `labelled(states,C2,H;atol=5e-7)`
- **定义位置**：第 4 行
- **完整签名**：`labelled(states,C2,H;atol=5e-7)`
- **多线程并发**：单线程执行（潜在多核并发盲区）
- **内存特征**：就地变换/低分配操作
- **关键逻辑概要**：实现相关算符矩阵元、张量装配或投影收缩逻辑。

#### 2. `channel(s,c)`
- **定义位置**：第 33 行
- **完整签名**：`channel(s,c)`
- **多线程并发**：单线程执行（潜在多核并发盲区）
- **内存特征**：存在显式数组/字典内存分配
- **关键逻辑概要**：实现相关算符矩阵元、张量装配或投影收缩逻辑。

#### 3. `take_states(s,ids;info=s.info)`
- **定义位置**：第 35 行
- **完整签名**：`take_states(s,ids;info=s.info)`
- **多线程并发**：单线程执行（潜在多核并发盲区）
- **内存特征**：存在显式数组/字典内存分配
- **关键逻辑概要**：实现相关算符矩阵元、张量装配或投影收缩逻辑。

#### 4. `physical_candidates(model,source,target)`
- **定义位置**：第 40 行
- **完整签名**：`physical_candidates(model,source,target)`
- **多线程并发**：单线程执行（潜在多核并发盲区）
- **内存特征**：存在显式数组/字典内存分配
- **关键逻辑概要**：实现相关算符矩阵元、张量装配或投影收缩逻辑。

#### 5. `vector_insertion(model,source,vector)`
- **定义位置**：第 48 行
- **完整签名**：`vector_insertion(model,source,vector)`
- **多线程并发**：单线程执行（潜在多核并发盲区）
- **内存特征**：存在显式数组/字典内存分配
- **关键逻辑概要**：实现相关算符矩阵元、张量装配或投影收缩逻辑。

### 文件：`experiments/raw_pipeline.jl`

共定义 **8** 个核心函数：

#### 1. `rawfile(c, parts...)`
- **定义位置**：第 8 行
- **完整签名**：`rawfile(c, parts...)`
- **多线程并发**：单线程执行（潜在多核并发盲区）
- **内存特征**：存在显式数组/字典内存分配
- **关键逻辑概要**：实现相关算符矩阵元、张量装配或投影收缩逻辑。

#### 2. `rawtheta(c)`
- **定义位置**：第 9 行
- **完整签名**：`rawtheta(c)`
- **多线程并发**：单线程执行（潜在多核并发盲区）
- **内存特征**：存在显式数组/字典内存分配
- **关键逻辑概要**：实现相关算符矩阵元、张量装配或投影收缩逻辑。

#### 3. `save_raw(path, value)`
- **定义位置**：第 11 行
- **完整签名**：`save_raw(path, value)`
- **多线程并发**：单线程执行（潜在多核并发盲区）
- **内存特征**：存在显式数组/字典内存分配
- **关键逻辑概要**：实现相关算符矩阵元、张量装配或投影收缩逻辑。

#### 4. `raw_manifest(c, name; fields...)`
- **定义位置**：第 17 行
- **完整签名**：`raw_manifest(c, name; fields...)`
- **多线程并发**：单线程执行（潜在多核并发盲区）
- **内存特征**：存在显式数组/字典内存分配
- **关键逻辑概要**：实现相关算符矩阵元、张量装配或投影收缩逻辑。

#### 5. `raw_window(H, c; resume=nothing, on_solved=identity)`
- **定义位置**：第 35 行
- **完整签名**：`raw_window(H, c; resume=nothing, on_solved=identity)`
- **多线程并发**：单线程执行（潜在多核并发盲区）
- **内存特征**：就地变换/低分配操作
- **关键逻辑概要**：实现相关算符矩阵元、张量装配或投影收缩逻辑。

#### 6. `raw_sector(c, name)`
- **定义位置**：第 71 行
- **完整签名**：`raw_sector(c, name)`
- **多线程并发**：单线程执行（潜在多核并发盲区）
- **内存特征**：就地变换/低分配操作
- **关键逻辑概要**：实现相关算符矩阵元、张量装配或投影收缩逻辑。

#### 7. `raw_transition(c, name)`
- **定义位置**：第 109 行
- **完整签名**：`raw_transition(c, name)`
- **多线程并发**：单线程执行（潜在多核并发盲区）
- **内存特征**：存在显式数组/字典内存分配
- **关键逻辑概要**：实现相关算符矩阵元、张量装配或投影收缩逻辑。

#### 8. `run_raw_stage(config, stage, item="")`
- **定义位置**：第 144 行
- **完整签名**：`run_raw_stage(config, stage, item="")`
- **多线程并发**：单线程执行（潜在多核并发盲区）
- **内存特征**：就地变换/低分配操作
- **关键逻辑概要**：实现相关算符矩阵元、张量装配或投影收缩逻辑。

### 文件：`experiments/rbm_scan.jl`

共定义 **4** 个核心函数：

#### 1. `timed_repetitions(f; repeats=3)`
- **定义位置**：第 6 行
- **完整签名**：`timed_repetitions(f; repeats=3)`
- **多线程并发**：单线程执行（潜在多核并发盲区）
- **内存特征**：就地变换/低分配操作
- **源码注释**：Three warmed repetitions are intentionally modest: this is a small scientific experiment, not a claim about production-size performance.
- **关键逻辑概要**：实现相关算符矩阵元、张量装配或投影收缩逻辑。

#### 2. `solve(t; count=nev)`
- **定义位置**：第 24 行
- **完整签名**：`solve(t; count=nev)`
- **多线程并发**：单线程执行（潜在多核并发盲区）
- **内存特征**：存在显式数组/字典内存分配
- **关键逻辑概要**：实现相关算符矩阵元、张量装配或投影收缩逻辑。

#### 3. `build()`
- **定义位置**：第 25 行
- **完整签名**：`build()`
- **多线程并发**：单线程执行（潜在多核并发盲区）
- **内存特征**：存在显式数组/字典内存分配
- **关键逻辑概要**：实现相关算符矩阵元、张量装配或投影收缩逻辑。

#### 4. `run_rbm_scan(; models=("dqcp","o5")`
- **定义位置**：第 66 行
- **完整签名**：`run_rbm_scan(; models=("dqcp","o5")`
- **多线程并发**：单线程执行（潜在多核并发盲区）
- **内存特征**：存在显式数组/字典内存分配
- **关键逻辑概要**：实现相关算符矩阵元、张量装配或投影收缩逻辑。

### 文件：`experiments/review_n9_parallel_consistency.jl`

共定义 **3** 个核心函数：

#### 1. `files(g)`
- **定义位置**：第 9 行
- **完整签名**：`files(g)`
- **多线程并发**：单线程执行（潜在多核并发盲区）
- **内存特征**：存在显式数组/字典内存分配
- **关键逻辑概要**：实现相关算符矩阵元、张量装配或投影收缩逻辑。

#### 2. `length(fs)`
- **定义位置**：第 18 行
- **完整签名**：`length(fs)`
- **多线程并发**：单线程执行（潜在多核并发盲区）
- **内存特征**：存在显式数组/字典内存分配
- **关键逻辑概要**：实现相关算符矩阵元、张量装配或投影收缩逻辑。

#### 3. `get(counts,(r,j),0)`
- **定义位置**：第 44 行
- **完整签名**：`get(counts,(r,j),0)`
- **多线程并发**：单线程执行（潜在多核并发盲区）
- **内存特征**：存在显式数组/字典内存分配
- **关键逻辑概要**：实现相关算符矩阵元、张量装配或投影收缩逻辑。

### 文件：`experiments/review_o5_rbm_coverage.jl`

共定义 **2** 个核心函数：

#### 1. `main()`
- **定义位置**：第 6 行
- **完整签名**：`main()`
- **多线程并发**：单线程执行（潜在多核并发盲区）
- **内存特征**：存在显式数组/字典内存分配
- **源码注释**：Fixed two-dimensional coverage chosen before this run. No validation point is a snapshot. The first four points are prior repair diagnostics; the last two are new verification points, not used in selecting the coverage geometry.
- **关键逻辑概要**：实现相关算符矩阵元、张量装配或投影收缩逻辑。

#### 2. `point(u,h)`
- **定义位置**：第 13 行
- **完整签名**：`point(u,h)`
- **多线程并发**：单线程执行（潜在多核并发盲区）
- **内存特征**：存在显式数组/字典内存分配
- **关键逻辑概要**：实现相关算符矩阵元、张量装配或投影收缩逻辑。

### 文件：`experiments/single_job_bench.jl`

共定义 **9** 个核心函数：

#### 1. `bench_cpu()`
- **定义位置**：第 9 行
- **完整签名**：`bench_cpu()`
- **多线程并发**：单线程执行（潜在多核并发盲区）
- **内存特征**：存在显式数组/字典内存分配
- **关键逻辑概要**：实现相关算符矩阵元、张量装配或投影收缩逻辑。

#### 2. `ccall(:clock_gettime,Cint,(Cint,Ref{BenchClock}),2,t)`
- **定义位置**：第 11 行
- **完整签名**：`ccall(:clock_gettime,Cint,(Cint,Ref{BenchClock}),2,t)`
- **多线程并发**：单线程执行（潜在多核并发盲区）
- **内存特征**：存在显式数组/字典内存分配
- **关键逻辑概要**：实现相关算符矩阵元、张量装配或投影收缩逻辑。

#### 3. `bench_timed(f)`
- **定义位置**：第 14 行
- **完整签名**：`bench_timed(f)`
- **多线程并发**：单线程执行（潜在多核并发盲区）
- **内存特征**：存在显式数组/字典内存分配
- **关键逻辑概要**：实现相关算符矩阵元、张量装配或投影收缩逻辑。

#### 4. `bench_median(v)`
- **定义位置**：第 20 行
- **完整签名**：`bench_median(v)`
- **多线程并发**：单线程执行（潜在多核并发盲区）
- **内存特征**：存在显式数组/字典内存分配
- **关键逻辑概要**：实现相关算符矩阵元、张量装配或投影收缩逻辑。

#### 5. `bench_numa_pages()`
- **定义位置**：第 21 行
- **完整签名**：`bench_numa_pages()`
- **多线程并发**：单线程执行（潜在多核并发盲区）
- **内存特征**：存在显式数组/字典内存分配
- **关键逻辑概要**：实现相关算符矩阵元、张量装配或投影收缩逻辑。

#### 6. `bench_save(out,data)`
- **定义位置**：第 33 行
- **完整签名**：`bench_save(out,data)`
- **多线程并发**：单线程执行（潜在多核并发盲区）
- **内存特征**：存在显式数组/字典内存分配
- **关键逻辑概要**：实现相关算符矩阵元、张量装配或投影收缩逻辑。

#### 7. `bench_prepare(model,N,path)`
- **定义位置**：第 37 行
- **完整签名**：`bench_prepare(model,N,path)`
- **多线程并发**：单线程执行（潜在多核并发盲区）
- **内存特征**：存在显式数组/字典内存分配
- **关键逻辑概要**：实现相关算符矩阵元、张量装配或投影收缩逻辑。

#### 8. `bench_solve(H,nev,ortho)`
- **定义位置**：第 52 行
- **完整签名**：`bench_solve(H,nev,ortho)`
- **多线程并发**：单线程执行（潜在多核并发盲区）
- **内存特征**：存在显式数组/字典内存分配
- **关键逻辑概要**：实现相关算符矩阵元、张量装配或投影收缩逻辑。

#### 9. `bench_run(model,N,path,out,label,sector,ortho)`
- **定义位置**：第 59 行
- **完整签名**：`bench_run(model,N,path,out,label,sector,ortho)`
- **多线程并发**：单线程执行（潜在多核并发盲区）
- **内存特征**：存在显式数组/字典内存分配
- **关键逻辑概要**：实现相关算符矩阵元、张量装配或投影收缩逻辑。

### 文件：`experiments/spectrum.jl`

共定义 **3** 个核心函数：

#### 1. `save_result(name,data)`
- **定义位置**：第 9 行
- **完整签名**：`save_result(name,data)`
- **多线程并发**：单线程执行（潜在多核并发盲区）
- **内存特征**：存在显式数组/字典内存分配
- **关键逻辑概要**：实现相关算符矩阵元、张量装配或投影收缩逻辑。

#### 2. `basic_result(s)`
- **定义位置**：第 17 行
- **完整签名**：`basic_result(s)`
- **多线程并发**：单线程执行（潜在多核并发盲区）
- **内存特征**：存在显式数组/字典内存分配
- **关键逻辑概要**：实现相关算符矩阵元、张量装配或投影收缩逻辑。

#### 3. `matrix_data(M)`
- **定义位置**：第 22 行
- **完整签名**：`matrix_data(M)`
- **多线程并发**：单线程执行（潜在多核并发盲区）
- **内存特征**：存在显式数组/字典内存分配
- **关键逻辑概要**：实现相关算符矩阵元、张量装配或投影收缩逻辑。

### 文件：`models/O5Vector/src/O5Vector.jl`

共定义 **6** 个核心函数：

#### 1. `Sector(q1=0, q2=0, parity=0, ry=1)`
- **定义位置**：第 16 行
- **完整签名**：`Sector(q1=0, q2=0, parity=0, ry=1)`
- **多线程并发**：单线程执行（潜在多核并发盲区）
- **内存特征**：存在显式数组/字典内存分配
- **关键逻辑概要**：实现相关算符矩阵元、张量装配或投影收缩逻辑。

#### 2. `Base.length(space::Space)`
- **定义位置**：第 28 行
- **完整签名**：`Base.length(space::Space)`
- **多线程并发**：单线程执行（潜在多核并发盲区）
- **内存特征**：存在显式数组/字典内存分配
- **关键逻辑概要**：实现相关算符矩阵元、张量装配或投影收缩逻辑。

#### 3. `matrix_unit(i, j)`
- **定义位置**：第 30 行
- **完整签名**：`matrix_unit(i, j)`
- **多线程并发**：单线程执行（潜在多核并发盲区）
- **内存特征**：存在显式数组/字典内存分配
- **关键逻辑概要**：实现相关算符矩阵元、张量装配或投影收缩逻辑。

#### 4. `model_terms(N::Integer)`
- **定义位置**：第 42 行
- **完整签名**：`model_terms(N::Integer)`
- **多线程并发**：单线程执行（潜在多核并发盲区）
- **内存特征**：存在显式数组/字典内存分配
- **关键逻辑概要**：实现相关算符矩阵元、张量装配或投影收缩逻辑。

#### 5. `sparse_operator(source, target, terms; hermitian=false, num_th=1)`
- **定义位置**：第 81 行
- **完整签名**：`sparse_operator(source, target, terms; hermitian=false, num_th=1)`
- **多线程并发**：单线程执行（潜在多核并发盲区）
- **内存特征**：存在显式数组/字典内存分配
- **源码注释**：FuzzifiED stores the lower Hermitian triangle. Expand once for the generic sparse backend; never densify the many-body Hamiltonian during assembly.
- **关键逻辑概要**：实现相关算符矩阵元、张量装配或投影收缩逻辑。

#### 6. `affine_hamiltonian(space::Space; terms=model_terms(space.N)`
- **定义位置**：第 96 行
- **完整签名**：`affine_hamiltonian(space::Space; terms=model_terms(space.N)`
- **多线程并发**：单线程执行（潜在多核并发盲区）
- **内存特征**：就地变换/低分配操作
- **关键逻辑概要**：实现相关算符矩阵元、张量装配或投影收缩逻辑。

### 文件：`models/O5Vector/src/arena.jl`

共定义 **3** 个核心函数：

#### 1. `ColumnArena()`
- **定义位置**：第 21 行
- **完整签名**：`ColumnArena()`
- **多线程并发**：单线程执行（潜在多核并发盲区）
- **内存特征**：存在显式数组/字典内存分配
- **关键逻辑概要**：实现相关算符矩阵元、张量装配或投影收缩逻辑。

#### 2. `worker_arenas!(orb, workers::Int)`
- **定义位置**：第 34 行
- **完整签名**：`worker_arenas!(orb, workers::Int)`
- **多线程并发**：单线程执行（潜在多核并发盲区）
- **内存特征**：存在显式数组/字典内存分配
- **源码注释**：Per-worker arena pool hanging off the Orbit (one ExactLContext <=> one Orbit). Grown serially before any worker starts; afterwards each worker only touches its own entry. Not safe for concurrent assemblies sharing one Orbit, which the ExactLContext caches already rule out.
- **关键逻辑概要**：实现相关算符矩阵元、张量装配或投影收缩逻辑。

#### 3. `_arena_to_csc(arena::ColumnArena, colcounts, m, n, firstcol, astart)`
- **定义位置**：第 44 行
- **完整签名**：`_arena_to_csc(arena::ColumnArena, colcounts, m, n, firstcol, astart)`
- **多线程并发**：单线程执行（潜在多核并发盲区）
- **内存特征**：存在显式数组/字典内存分配
- **源码注释**：Materialize SparseMatrixCSC from arena content covering global columns firstcol:firstcol+n-1, stored contiguously from arena position astart.
- **关键逻辑概要**：实现相关算符矩阵元、张量装配或投影收缩逻辑。

### 文件：`models/O5Vector/src/conformal.jl`

共定义 **8** 个核心函数：

#### 1. `resolve_quantum_numbers(states, observables; energy_atol=1e-9)`
- **定义位置**：第 7 行
- **完整签名**：`resolve_quantum_numbers(states, observables; energy_atol=1e-9)`
- **多线程并发**：单线程执行（潜在多核并发盲区）
- **内存特征**：就地变换/低分配操作
- **关键逻辑概要**：实现相关算符矩阵元、张量装配或投影收缩逻辑。

#### 2. `generator_candidates(source::Space,target::Space;terms=model_terms(source.N)`
- **定义位置**：第 28 行
- **完整签名**：`generator_candidates(source::Space,target::Space;terms=model_terms(source.N)`
- **多线程并发**：单线程执行（潜在多核并发盲区）
- **内存特征**：就地变换/低分配操作
- **关键逻辑概要**：实现相关算符矩阵元、张量装配或投影收缩逻辑。

#### 3. `_channel(states,L2,C2)`
- **定义位置**：第 38 行
- **完整签名**：`_channel(states,L2,C2)`
- **多线程并发**：单线程执行（潜在多核并发盲区）
- **内存特征**：就地变换/低分配操作
- **关键逻辑概要**：实现相关算符矩阵元、张量装配或投影收缩逻辑。

#### 4. `_phase_row(values)`
- **定义位置**：第 41 行
- **完整签名**：`_phase_row(values)`
- **多线程并发**：单线程执行（潜在多核并发盲区）
- **内存特征**：就地变换/低分配操作
- **关键逻辑概要**：实现相关算符矩阵元、张量装配或投影收缩逻辑。

#### 5. `length(source_states.E)`
- **定义位置**：第 58 行
- **完整签名**：`length(source_states.E)`
- **多线程并发**：单线程执行（潜在多核并发盲区）
- **内存特征**：存在显式数组/字典内存分配
- **关键逻辑概要**：实现相关算符矩阵元、张量装配或投影收缩逻辑。

#### 6. `length(target_states.E)`
- **定义位置**：第 59 行
- **完整签名**：`length(target_states.E)`
- **多线程并发**：单线程执行（潜在多核并发盲区）
- **内存特征**：存在显式数组/字典内存分配
- **关键逻辑概要**：实现相关算符矩阵元、张量装配或投影收缩逻辑。

#### 7. `project(L)`
- **定义位置**：第 103 行
- **完整签名**：`project(L)`
- **多线程并发**：单线程执行（潜在多核并发盲区）
- **内存特征**：就地变换/低分配操作
- **关键逻辑概要**：实现相关算符矩阵元、张量装配或投影收缩逻辑。

#### 8. `singlet_ope_ratio(O,vacuum,singlet,phi)`
- **定义位置**：第 125 行
- **完整签名**：`singlet_ope_ratio(O,vacuum,singlet,phi)`
- **多线程并发**：单线程执行（潜在多核并发盲区）
- **内存特征**：就地变换/低分配操作
- **关键逻辑概要**：实现相关算符矩阵元、张量装配或投影收缩逻辑。

### 文件：`models/O5Vector/src/exact_l.jl`

共定义 **59** 个核心函数：

#### 1. `Orbit(N)`
- **定义位置**：第 32 行
- **完整签名**：`Orbit(N)`
- **多线程并发**：单线程执行（潜在多核并发盲区）
- **内存特征**：存在显式数组/字典内存分配
- **关键逻辑概要**：实现相关算符矩阵元、张量装配或投影收缩逻辑。

#### 2. `block_dim(orb,n,M)`
- **定义位置**：第 35 行
- **完整签名**：`block_dim(orb,n,M)`
- **多线程并发**：单线程执行（潜在多核并发盲区）
- **内存特征**：存在显式数组/字典内存分配
- **关键逻辑概要**：实现相关算符矩阵元、张量装配或投影收缩逻辑。

#### 3. `apply_ops(state::Int, ops)`
- **定义位置**：第 37 行
- **完整签名**：`apply_ops(state::Int, ops)`
- **多线程并发**：单线程执行（潜在多核并发盲区）
- **内存特征**：存在显式数组/字典内存分配
- **源码注释**：Function-level adaptation: O5ExactLAngular.jl :: apply_ops
- **关键逻辑概要**：实现相关算符矩阵元、张量装配或投影收缩逻辑。

#### 4. `blocks(orb::Orbit, n::Int)`
- **定义位置**：第 52 行
- **完整签名**：`blocks(orb::Orbit, n::Int)`
- **多线程并发**：单线程执行（潜在多核并发盲区）
- **内存特征**：存在显式数组/字典内存分配
- **源码注释**：Function-level adaptation: O5ExactLAngular.jl :: blocks
- **关键逻辑概要**：实现相关算符矩阵元、张量装配或投影收缩逻辑。

#### 5. `block_operator(orb::Orbit, terms, n_in, two_M_in, n_out, two_M_out)`
- **定义位置**：第 82 行
- **完整签名**：`block_operator(orb::Orbit, terms, n_in, two_M_in, n_out, two_M_out)`
- **多线程并发**：单线程执行（潜在多核并发盲区）
- **内存特征**：存在显式数组/字典内存分配
- **源码注释**：Function-level adaptation: O5ExactLAngular.jl :: block_operator
- **关键逻辑概要**：实现相关算符矩阵元、张量装配或投影收缩逻辑。

#### 6. `robust_nullspace(A::Matrix{Float64})`
- **定义位置**：第 101 行
- **完整签名**：`robust_nullspace(A::Matrix{Float64})`
- **多线程并发**：单线程执行（潜在多核并发盲区）
- **内存特征**：存在显式数组/字典内存分配
- **源码注释**：Function-level adaptation: O5ExactLAngular.jl :: robust_nullspace
- **关键逻辑概要**：实现相关算符矩阵元、张量装配或投影收缩逻辑。

#### 7. `_hw_value(orb::Orbit, n::Int)`
- **定义位置**：第 119 行
- **完整签名**：`_hw_value(orb::Orbit, n::Int)`
- **多线程并发**：单线程执行（潜在多核并发盲区）
- **内存特征**：存在显式数组/字典内存分配
- **源码注释**：Function-level adaptation: O5ExactLAngular.jl :: hw _hw_value is the pure per-n computation; hw memoizes it. The split lets the parallel assembly prewarm missing n through the bounded-concurrency sharded fill before workers read the shared cache.
- **关键逻辑概要**：实现相关算符矩阵元、张量装配或投影收缩逻辑。

#### 8. `length(states)`
- **定义位置**：第 125 行
- **完整签名**：`length(states)`
- **多线程并发**：单线程执行（潜在多核并发盲区）
- **内存特征**：存在显式数组/字典内存分配
- **关键逻辑概要**：实现相关算符矩阵元、张量装配或投影收缩逻辑。

#### 9. `hw(orb::Orbit, n::Int)`
- **定义位置**：第 139 行
- **完整签名**：`hw(orb::Orbit, n::Int)`
- **多线程并发**：单线程执行（潜在多核并发盲区）
- **内存特征**：存在显式数组/字典内存分配
- **关键逻辑概要**：实现相关算符矩阵元、张量装配或投影收缩逻辑。

#### 10. `t_terms(N, two_lam, two_mu)`
- **定义位置**：第 147 行
- **完整签名**：`t_terms(N, two_lam, two_mu)`
- **多线程并发**：单线程执行（潜在多核并发盲区）
- **内存特征**：存在显式数组/字典内存分配
- **源码注释**：Function-level adaptation: O5ExactLAngular.jl :: t_terms
- **关键逻辑概要**：实现相关算符矩阵元、张量装配或投影收缩逻辑。

#### 11. `pair_create_terms(N, two_J0, two_mu)`
- **定义位置**：第 164 行
- **完整签名**：`pair_create_terms(N, two_J0, two_mu)`
- **多线程并发**：单线程执行（潜在多核并发盲区）
- **内存特征**：存在显式数组/字典内存分配
- **源码注释**：Function-level adaptation: O5ExactLAngular.jl :: pair_create_terms
- **关键逻辑概要**：实现相关算符矩阵元、张量装配或投影收缩逻辑。

#### 12. `pair_y_terms(N, two_J0, two_nu)`
- **定义位置**：第 180 行
- **完整签名**：`pair_y_terms(N, two_J0, two_nu)`
- **多线程并发**：单线程执行（潜在多核并发盲区）
- **内存特征**：存在显式数组/字典内存分配
- **源码注释**：Function-level adaptation: O5ExactLAngular.jl :: pair_y_terms
- **关键逻辑概要**：实现相关算符矩阵元、张量装配或投影收缩逻辑。

#### 13. `stretched(orb::Orbit, terms, n_in, two_J, n_out, two_Jp, two_k)`
- **定义位置**：第 198 行
- **完整签名**：`stretched(orb::Orbit, terms, n_in, two_J, n_out, two_Jp, two_k)`
- **多线程并发**：单线程执行（潜在多核并发盲区）
- **内存特征**：存在显式数组/字典内存分配
- **源码注释**：Function-level adaptation: O5ExactLAngular.jl :: stretched
- **关键逻辑概要**：实现相关算符矩阵元、张量装配或投影收缩逻辑。

#### 14. `t_coefficient_matrix(N, two_lam, two_mu)`
- **定义位置**：第 211 行
- **完整签名**：`t_coefficient_matrix(N, two_lam, two_mu)`
- **多线程并发**：单线程执行（潜在多核并发盲区）
- **内存特征**：存在显式数组/字典内存分配
- **源码注释**：Function-level adaptation: O5ExactLAngular.jl :: t_coefficient_matrix
- **关键逻辑概要**：实现相关算符矩阵元、张量装配或投影收缩逻辑。

#### 15. `multiplets(orb,n)`
- **定义位置**：第 220 行
- **完整签名**：`multiplets(orb,n)`
- **多线程并发**：单线程执行（潜在多核并发盲区）
- **内存特征**：存在显式数组/字典内存分配
- **关键逻辑概要**：实现相关算符矩阵元、张量装配或投影收缩逻辑。

#### 16. `_local_rme_value(orb,kind,n,k,jo,ji)`
- **定义位置**：第 224 行
- **完整签名**：`_local_rme_value(orb,kind,n,k,jo,ji)`
- **多线程并发**：单线程执行（潜在多核并发盲区）
- **内存特征**：就地变换/低分配操作
- **源码注释**：_local_rme_value is the pure computation behind local_rme; the parallel assembly fills the rmes cache through it in worker-private storages.
- **关键逻辑概要**：实现相关算符矩阵元、张量装配或投影收缩逻辑。

#### 17. `local_rme(orb,kind,n,k,jo,ji)`
- **定义位置**：第 246 行
- **完整签名**：`local_rme(orb,kind,n,k,jo,ji)`
- **多线程并发**：单线程执行（潜在多核并发盲区）
- **内存特征**：就地变换/低分配操作
- **关键逻辑概要**：实现相关算符矩阵元、张量装配或投影收缩逻辑。

#### 18. `occupations(N,q1,q2,parity)`
- **定义位置**：第 259 行
- **完整签名**：`occupations(N,q1,q2,parity)`
- **多线程并发**：单线程执行（潜在多核并发盲区）
- **内存特征**：就地变换/低分配操作
- **关键逻辑概要**：实现相关算符矩阵元、张量装配或投影收缩逻辑。

#### 19. `paths(orb,L,q1,q2,parity)`
- **定义位置**：第 269 行
- **完整签名**：`paths(orb,L,q1,q2,parity)`
- **多线程并发**：单线程执行（潜在多核并发盲区）
- **内存特征**：就地变换/低分配操作
- **关键逻辑概要**：实现相关算符矩阵元、张量装配或投影收缩逻辑。

#### 20. `decode(term)`
- **定义位置**：第 287 行
- **完整签名**：`decode(term)`
- **多线程并发**：单线程执行（潜在多核并发盲区）
- **内存特征**：存在显式数组/字典内存分配
- **关键逻辑概要**：实现相关算符矩阵元、张量装配或投影收缩逻辑。

#### 21. `_nonempty_flavours(term)`
- **定义位置**：第 297 行
- **完整签名**：`_nonempty_flavours(term)`
- **多线程并发**：单线程执行（潜在多核并发盲区）
- **内存特征**：存在显式数组/字典内存分配
- **关键逻辑概要**：实现相关算符矩阵元、张量装配或投影收缩逻辑。

#### 22. `_pair_slots(N::Int)`
- **定义位置**：第 299 行
- **完整签名**：`_pair_slots(N::Int)`
- **多线程并发**：单线程执行（潜在多核并发盲区）
- **内存特征**：存在显式数组/字典内存分配
- **源码注释**：Function-level adaptation: O5NativeExactLFullCPU.jl :: _pair_slots
- **关键逻辑概要**：实现相关算符矩阵元、张量装配或投影收缩逻辑。

#### 23. `_pair_vector(N::Int, terms, index)`
- **定义位置**：第 316 行
- **完整签名**：`_pair_vector(N::Int, terms, index)`
- **多线程并发**：单线程执行（潜在多核并发盲区）
- **内存特征**：存在显式数组/字典内存分配
- **源码注释**：Function-level adaptation: O5NativeExactLFullCPU.jl :: _pair_vector
- **关键逻辑概要**：实现相关算符矩阵元、张量装配或投影收缩逻辑。

#### 24. `length(ops)`
- **定义位置**：第 319 行
- **完整签名**：`length(ops)`
- **多线程并发**：单线程执行（潜在多核并发盲区）
- **内存特征**：就地变换/低分配操作
- **关键逻辑概要**：实现相关算符矩阵元、张量装配或投影收缩逻辑。

#### 25. `_raw_local_slot(N::Int, kind::Symbol, ops)`
- **定义位置**：第 350 行
- **完整签名**：`_raw_local_slot(N::Int, kind::Symbol, ops)`
- **多线程并发**：单线程执行（潜在多核并发盲区）
- **内存特征**：存在显式数组/字典内存分配
- **源码注释**：Function-level adaptation: O5NativeRankOne.jl :: _raw_local_slot
- **关键逻辑概要**：实现相关算符矩阵元、张量装配或投影收缩逻辑。

#### 26. `length(ops)`
- **定义位置**：第 352 行
- **完整签名**：`length(ops)`
- **多线程并发**：单线程执行（潜在多核并发盲区）
- **内存特征**：存在显式数组/字典内存分配
- **关键逻辑概要**：实现相关算符矩阵元、张量装配或投影收缩逻辑。

#### 27. `length(ops)`
- **定义位置**：第 356 行
- **完整签名**：`length(ops)`
- **多线程并发**：单线程执行（潜在多核并发盲区）
- **内存特征**：存在显式数组/字典内存分配
- **关键逻辑概要**：实现相关算符矩阵元、张量装配或投影收缩逻辑。

#### 28. `length(ops)`
- **定义位置**：第 360 行
- **完整签名**：`length(ops)`
- **多线程并发**：单线程执行（潜在多核并发盲区）
- **内存特征**：存在显式数组/字典内存分配
- **关键逻辑概要**：实现相关算符矩阵元、张量装配或投影收缩逻辑。

#### 29. `_channel_target(N::Int, decoded, signature)`
- **定义位置**：第 367 行
- **完整签名**：`_channel_target(N::Int, decoded, signature)`
- **多线程并发**：单线程执行（潜在多核并发盲区）
- **内存特征**：存在显式数组/字典内存分配
- **源码注释**：Function-level adaptation: O5NativeRankOne.jl :: _channel_target
- **关键逻辑概要**：实现相关算符矩阵元、张量装配或投影收缩逻辑。

#### 30. `_channel_signature(term)`
- **定义位置**：第 374 行
- **完整签名**：`_channel_signature(term)`
- **多线程并发**：单线程执行（潜在多核并发盲区）
- **内存特征**：就地变换/低分配操作
- **关键逻辑概要**：实现相关算符矩阵元、张量装配或投影收缩逻辑。

#### 31. `length(slots)`
- **定义位置**：第 383 行
- **完整签名**：`length(slots)`
- **多线程并发**：单线程执行（潜在多核并发盲区）
- **内存特征**：存在显式数组/字典内存分配
- **关键逻辑概要**：实现相关算符矩阵元、张量装配或投影收缩逻辑。

#### 32. `_local_component(N::Int, kind::Symbol, two_k::Int, two_q::Int)`
- **定义位置**：第 402 行
- **完整签名**：`_local_component(N::Int, kind::Symbol, two_k::Int, two_q::Int)`
- **多线程并发**：单线程执行（潜在多核并发盲区）
- **内存特征**：存在显式数组/字典内存分配
- **源码注释**：Function-level adaptation: O5NativeRankOne.jl :: _local_component
- **关键逻辑概要**：实现相关算符矩阵元、张量装配或投影收缩逻辑。

#### 33. `_destination_occupation(input::NTuple{NF,Int}, signature)`
- **定义位置**：第 438 行
- **完整签名**：`_destination_occupation(input::NTuple{NF,Int}, signature)`
- **多线程并发**：单线程执行（潜在多核并发盲区）
- **内存特征**：就地变换/低分配操作
- **源码注释**：Function-level adaptation: O5NativeRankOne.jl :: _destination_occupation
- **关键逻辑概要**：实现相关算符矩阵元、张量装配或投影收缩逻辑。

#### 34. `_channel_signature(term)`
- **定义位置**：第 446 行
- **完整签名**：`_channel_signature(term)`
- **多线程并发**：单线程执行（潜在多核并发盲区）
- **内存特征**：就地变换/低分配操作
- **关键逻辑概要**：实现相关算符矩阵元、张量装配或投影收缩逻辑。

#### 35. `node_profiles(leaf,rank)`
- **定义位置**：第 451 行
- **完整签名**：`node_profiles(leaf,rank)`
- **多线程并发**：单线程执行（潜在多核并发盲区）
- **内存特征**：存在显式数组/字典内存分配
- **关键逻辑概要**：实现相关算符矩阵元、张量装配或投影收缩逻辑。

#### 36. `tree_weight(leaf,nodes,qs,mu)`
- **定义位置**：第 460 行
- **完整签名**：`tree_weight(leaf,nodes,qs,mu)`
- **多线程并发**：单线程执行（潜在多核并发盲区）
- **内存特征**：存在显式数组/字典内存分配
- **关键逻辑概要**：实现相关算符矩阵元、张量装配或投影收缩逻辑。

#### 37. `profile_vector(N,signature,leaf,nodes,mu)`
- **定义位置**：第 470 行
- **完整签名**：`profile_vector(N,signature,leaf,nodes,mu)`
- **多线程并发**：单线程执行（潜在多核并发盲区）
- **内存特征**：存在显式数组/字典内存分配
- **关键逻辑概要**：实现相关算符矩阵元、张量装配或投影收缩逻辑。

#### 38. `sum(aq)`
- **定义位置**：第 474 行
- **完整签名**：`sum(aq)`
- **多线程并发**：单线程执行（潜在多核并发盲区）
- **内存特征**：存在显式数组/字典内存分配
- **关键逻辑概要**：实现相关算符矩阵元、张量装配或投影收缩逻辑。

#### 39. `project_channel(N,decoded,signature,rank,mu)`
- **定义位置**：第 485 行
- **完整签名**：`project_channel(N,decoded,signature,rank,mu)`
- **多线程并发**：单线程执行（潜在多核并发盲区）
- **内存特征**：存在显式数组/字典内存分配
- **关键逻辑概要**：实现相关算符矩阵元、张量装配或投影收缩逻辑。

#### 40. `project_terms(orb,terms,rank;mu=0)`
- **定义位置**：第 507 行
- **完整签名**：`project_terms(orb,terms,rank;mu=0)`
- **多线程并发**：单线程执行（潜在多核并发盲区）
- **内存特征**：存在显式数组/字典内存分配
- **关键逻辑概要**：实现相关算符矩阵元、张量装配或投影收缩逻辑。

#### 41. `all(Tuple(first.(ops))`
- **定义位置**：第 528 行
- **完整签名**：`all(Tuple(first.(ops))`
- **多线程并发**：单线程执行（潜在多核并发盲区）
- **内存特征**：就地变换/低分配操作
- **关键逻辑概要**：实现相关算符矩阵元、张量装配或投影收缩逻辑。

#### 42. `node_factor(cache,a,b,c,d,e,f,g,h,i)`
- **定义位置**：第 551 行
- **完整签名**：`node_factor(cache,a,b,c,d,e,f,g,h,i)`
- **多线程并发**：单线程执行（潜在多核并发盲区）
- **内存特征**：就地变换/低分配操作
- **关键逻辑概要**：实现相关算符矩阵元、张量装配或投影收缩逻辑。

#### 43. `angular(cache,out,input,leaf,nodes,active,Li,Lo)`
- **定义位置**：第 562 行
- **完整签名**：`angular(cache,out,input,leaf,nodes,active,Li,Lo)`
- **多线程并发**：单线程执行（潜在多核并发盲区）
- **内存特征**：就地变换/低分配操作
- **关键逻辑概要**：实现相关算符矩阵元、张量装配或投影收缩逻辑。

#### 44. `signature(state,active)`
- **定义位置**：第 584 行
- **完整签名**：`signature(state,active)`
- **多线程并发**：单线程执行（潜在多核并发盲区）
- **内存特征**：就地变换/低分配操作
- **关键逻辑概要**：实现相关算符矩阵元、张量装配或投影收缩逻辑。

#### 45. `assemble(orb,cache,source,target,projected,Li,Lo,Mi,Mo)`
- **定义位置**：第 628 行
- **完整签名**：`assemble(orb,cache,source,target,projected,Li,Lo,Mi,Mo)`
- **多线程并发**：单线程执行（潜在多核并发盲区）
- **内存特征**：存在显式数组/字典内存分配
- **关键逻辑概要**：实现相关算符矩阵元、张量装配或投影收缩逻辑。

#### 46. `node_factor(cache::AssemblyNodeCache,a,b,c,d,e,f,g,h,i)`
- **定义位置**：第 650 行
- **完整签名**：`node_factor(cache::AssemblyNodeCache,a,b,c,d,e,f,g,h,i)`
- **多线程并发**：单线程执行（潜在多核并发盲区）
- **内存特征**：存在显式数组/字典内存分配
- **关键逻辑概要**：实现相关算符矩阵元、张量装配或投影收缩逻辑。

#### 47. `_shared_parallel_fill!(merge_into::Dict,compute,items::Vector,workers::Int)`
- **定义位置**：第 666 行
- **完整签名**：`_shared_parallel_fill!(merge_into::Dict,compute,items::Vector,workers::Int)`
- **多线程并发**：单线程执行（潜在多核并发盲区）
- **内存特征**：存在显式数组/字典内存分配
- **关键逻辑概要**：实现相关算符矩阵元、张量装配或投影收缩逻辑。

#### 48. `_channel_work(channel,index)`
- **定义位置**：第 692 行
- **完整签名**：`_channel_work(channel,index)`
- **多线程并发**：单线程执行（潜在多核并发盲区）
- **内存特征**：存在显式数组/字典内存分配
- **源码注释**：Per-channel constants for the column loop: occupation deltas and the JW-parity flavour mask, avoiding per-column closures and re-computation.
- **关键逻辑概要**：实现相关算符矩阵元、张量装配或投影收缩逻辑。

#### 49. `assembly_inputs(orb,source,target,projected;num_th=Threads.nthreads()`
- **定义位置**：第 707 行
- **完整签名**：`assembly_inputs(orb,source,target,projected;num_th=Threads.nthreads()`
- **多线程并发**：单线程执行（潜在多核并发盲区）
- **内存特征**：存在显式数组/字典内存分配
- **关键逻辑概要**：实现相关算符矩阵元、张量装配或投影收缩逻辑。

#### 50. `assemble_parallel(orb,cache,source,target,projected,Li,Lo,Mi,Mo;num_th=Threads.nthreads()`
- **定义位置**：第 923 行
- **完整签名**：`assemble_parallel(orb,cache,source,target,projected,Li,Lo,Mi,Mo;num_th=Threads.nthreads()`
- **多线程并发**：单线程执行（潜在多核并发盲区）
- **内存特征**：存在显式数组/字典内存分配
- **关键逻辑概要**：实现相关算符矩阵元、张量装配或投影收缩逻辑。

#### 51. `ExactLContext(N::Integer;terms=model_terms(N))`
- **定义位置**：第 999 行
- **完整签名**：`ExactLContext(N::Integer;terms=model_terms(N))`
- **多线程并发**：单线程执行（潜在多核并发盲区）
- **内存特征**：存在显式数组/字典内存分配
- **关键逻辑概要**：实现相关算符矩阵元、张量装配或投影收缩逻辑。

#### 52. `Base.length(space::ExactLSpace)`
- **定义位置**：第 1010 行
- **完整签名**：`Base.length(space::ExactLSpace)`
- **多线程并发**：单线程执行（潜在多核并发盲区）
- **内存特征**：就地变换/低分配操作
- **关键逻辑概要**：实现相关算符矩阵元、张量装配或投影收缩逻辑。

#### 53. `_generator_observable(source::ExactLSpace,k::Integer;terms=source.context.terms)`
- **定义位置**：第 1067 行
- **完整签名**：`_generator_observable(source::ExactLSpace,k::Integer;terms=source.context.terms)`
- **多线程并发**：单线程执行（潜在多核并发盲区）
- **内存特征**：就地变换/低分配操作
- **源码注释**：Observable of the k-th Lambda_z generator candidate (k=1,2,3), built on demand so streaming callers never hold all three at once.
- **关键逻辑概要**：实现相关算符矩阵元、张量装配或投影收缩逻辑。

#### 54. `_tower_component(orb,n,j,m)`
- **定义位置**：第 1111 行
- **完整签名**：`_tower_component(orb,n,j,m)`
- **多线程并发**：单线程执行（潜在多核并发盲区）
- **内存特征**：就地变换/低分配操作
- **源码注释**：Explicit magnetic expansion is an oracle/interoperability tool only. Native H and tensor assembly above never constructs it and never constructs an M basis.
- **关键逻辑概要**：实现相关算符矩阵元、张量装配或投影收缩逻辑。

#### 55. `_path_components(state,L,M)`
- **定义位置**：第 1124 行
- **完整签名**：`_path_components(state,L,M)`
- **多线程并发**：单线程执行（潜在多核并发盲区）
- **内存特征**：就地变换/低分配操作
- **关键逻辑概要**：实现相关算符矩阵元、张量装配或投影收缩逻辑。

#### 56. `pairs(x,y,z)`
- **定义位置**：第 1126 行
- **完整签名**：`pairs(x,y,z)`
- **多线程并发**：单线程执行（潜在多核并发盲区）
- **内存特征**：就地变换/低分配操作
- **关键逻辑概要**：实现相关算符矩阵元、张量装配或投影收缩逻辑。

#### 57. `_interleaved_configuration(masks,N)`
- **定义位置**：第 1139 行
- **完整签名**：`_interleaved_configuration(masks,N)`
- **多线程并发**：单线程执行（潜在多核并发盲区）
- **内存特征**：存在显式数组/字典内存分配
- **关键逻辑概要**：实现相关算符矩阵元、张量装配或投影收缩逻辑。

#### 58. `exact_l_isometry(space::ExactLSpace,basis::FuzzifiED.Basis)`
- **定义位置**：第 1154 行
- **完整签名**：`exact_l_isometry(space::ExactLSpace,basis::FuzzifiED.Basis)`
- **多线程并发**：单线程执行（潜在多核并发盲区）
- **内存特征**：存在显式数组/字典内存分配
- **关键逻辑概要**：实现相关算符矩阵元、张量装配或投影收缩逻辑。

#### 59. `exact_l_isometry(space::ExactLSpace,mscheme::Space)`
- **定义位置**：第 1178 行
- **完整签名**：`exact_l_isometry(space::ExactLSpace,mscheme::Space)`
- **多线程并发**：单线程执行（潜在多核并发盲区）
- **内存特征**：就地变换/低分配操作
- **关键逻辑概要**：实现相关算符矩阵元、张量装配或投影收缩逻辑。

### 文件：`models/O5Vector/src/flavor_hw.jl`

共定义 **5** 个核心函数：

#### 1. `_flavour_generator_basis()`
- **定义位置**：第 28 行
- **完整签名**：`_flavour_generator_basis()`
- **多线程并发**：单线程执行（潜在多核并发盲区）
- **内存特征**：存在显式数组/字典内存分配
- **关键逻辑概要**：实现相关算符矩阵元、张量装配或投影收缩逻辑。

#### 2. `_flavour_root_matrices()`
- **定义位置**：第 36 行
- **完整签名**：`_flavour_root_matrices()`
- **多线程并发**：单线程执行（潜在多核并发盲区）
- **内存特征**：存在显式数组/字典内存分配
- **关键逻辑概要**：实现相关算符矩阵元、张量装配或投影收缩逻辑。

#### 3. `length(roots)`
- **定义位置**：第 57 行
- **完整签名**：`length(roots)`
- **多线程并发**：单线程执行（潜在多核并发盲区）
- **内存特征**：存在显式数组/字典内存分配
- **关键逻辑概要**：实现相关算符矩阵元、张量装配或投影收缩逻辑。

#### 4. `flavour_root_matrix(alpha::NTuple{2,Int})`
- **定义位置**：第 65 行
- **完整签名**：`flavour_root_matrix(alpha::NTuple{2,Int})`
- **多线程并发**：单线程执行（潜在多核并发盲区）
- **内存特征**：存在显式数组/字典内存分配
- **关键逻辑概要**：实现相关算符矩阵元、张量装配或投影收缩逻辑。

#### 5. `flavour_raising_terms(N::Integer, alpha::NTuple{2,Int})`
- **定义位置**：第 68 行
- **完整签名**：`flavour_raising_terms(N::Integer, alpha::NTuple{2,Int})`
- **多线程并发**：单线程执行（潜在多核并发盲区）
- **内存特征**：存在显式数组/字典内存分配
- **关键逻辑概要**：实现相关算符矩阵元、张量装配或投影收缩逻辑。

### 文件：`models/O5Vector/src/flavor_hw_iter.jl`

共定义 **10** 个核心函数：

#### 1. `_spmm!(Y::AbstractMatrix, A::SparseMatrixCSC, X::AbstractMatrix)`
- **定义位置**：第 21 行
- **完整签名**：`_spmm!(Y::AbstractMatrix, A::SparseMatrixCSC, X::AbstractMatrix)`
- **多线程并发**：`Threads.@threads` 并行化
- **内存特征**：存在显式数组/字典内存分配
- **关键逻辑概要**：实现相关算符矩阵元、张量装配或投影收缩逻辑。

#### 2. `_spmm(A::SparseMatrixCSC, X::AbstractMatrix)`
- **定义位置**：第 32 行
- **完整签名**：`_spmm(A::SparseMatrixCSC, X::AbstractMatrix)`
- **多线程并发**：单线程执行（潜在多核并发盲区）
- **内存特征**：存在显式数组/字典内存分配
- **关键逻辑概要**：实现相关算符矩阵元、张量装配或投影收缩逻辑。

#### 3. `_upper_spectral_bound(A; iterations=24, rng=MersenneTwister(3)`
- **定义位置**：第 36 行
- **完整签名**：`_upper_spectral_bound(A; iterations=24, rng=MersenneTwister(3)`
- **多线程并发**：单线程执行（潜在多核并发盲区）
- **内存特征**：就地变换/低分配操作
- **关键逻辑概要**：实现相关算符矩阵元、张量装配或投影收缩逻辑。

#### 4. `_chebyshev_apply(A, B, center, lo, hi, degree)`
- **定义位置**：第 50 行
- **完整签名**：`_chebyshev_apply(A, B, center, lo, hi, degree)`
- **多线程并发**：单线程执行（潜在多核并发盲区）
- **内存特征**：就地变换/低分配操作
- **关键逻辑概要**：实现相关算符矩阵元、张量装配或投影收缩逻辑。

#### 5. `SubspaceAction(parent, W::AbstractMatrix)`
- **定义位置**：第 134 行
- **完整签名**：`SubspaceAction(parent, W::AbstractMatrix)`
- **多线程并发**：单线程执行（潜在多核并发盲区）
- **内存特征**：存在显式数组/字典内存分配
- **关键逻辑概要**：实现相关算符矩阵元、张量装配或投影收缩逻辑。

#### 6. `Base.size(S::SubspaceAction)`
- **定义位置**：第 138 行
- **完整签名**：`Base.size(S::SubspaceAction)`
- **多线程并发**：单线程执行（潜在多核并发盲区）
- **内存特征**：存在显式数组/字典内存分配
- **关键逻辑概要**：实现相关算符矩阵元、张量装配或投影收缩逻辑。

#### 7. `Base.size(S::SubspaceAction, d::Int)`
- **定义位置**：第 139 行
- **完整签名**：`Base.size(S::SubspaceAction, d::Int)`
- **多线程并发**：单线程执行（潜在多核并发盲区）
- **内存特征**：存在显式数组/字典内存分配
- **关键逻辑概要**：实现相关算符矩阵元、张量装配或投影收缩逻辑。

#### 8. `LinearAlgebra.mul!(y::AbstractVector, S::SubspaceAction, x::AbstractVector)`
- **定义位置**：第 141 行
- **完整签名**：`LinearAlgebra.mul!(y::AbstractVector, S::SubspaceAction, x::AbstractVector)`
- **多线程并发**：单线程执行（潜在多核并发盲区）
- **内存特征**：存在显式数组/字典内存分配
- **关键逻辑概要**：实现相关算符矩阵元、张量装配或投影收缩逻辑。

#### 9. `apply!(Y::AbstractMatrix, S::SubspaceAction, X::AbstractMatrix)`
- **定义位置**：第 148 行
- **完整签名**：`apply!(Y::AbstractMatrix, S::SubspaceAction, X::AbstractMatrix)`
- **多线程并发**：单线程执行（潜在多核并发盲区）
- **内存特征**：存在显式数组/字典内存分配
- **关键逻辑概要**：实现相关算符矩阵元、张量装配或投影收缩逻辑。

#### 10. `action_workspace(S::SubspaceAction)`
- **定义位置**：第 154 行
- **完整签名**：`action_workspace(S::SubspaceAction)`
- **多线程并发**：单线程执行（潜在多核并发盲区）
- **内存特征**：就地变换/低分配操作
- **关键逻辑概要**：实现相关算符矩阵元、张量装配或投影收缩逻辑。

### 文件：`models/SO5DQCP/src/SO5DQCP.jl`

共定义 **2** 个核心函数：

#### 1. `build_lazy_sector(N::Int; two_L::Int=0,q1::Int=0,q2::Int=0,tower=Tower(N)`
- **定义位置**：第 10 行
- **完整签名**：`build_lazy_sector(N::Int; two_L::Int=0,q1::Int=0,q2::Int=0,tower=Tower(N)`
- **多线程并发**：单线程执行（潜在多核并发盲区）
- **内存特征**：存在显式数组/字典内存分配
- **关键逻辑概要**：实现相关算符矩阵元、张量装配或投影收缩逻辑。

#### 2. `build_sector(N::Int;kwargs...)`
- **定义位置**：第 27 行
- **完整签名**：`build_sector(N::Int;kwargs...)`
- **多线程并发**：单线程执行（潜在多核并发盲区）
- **内存特征**：就地变换/低分配操作
- **关键逻辑概要**：实现相关算符矩阵元、张量装配或投影收缩逻辑。

### 文件：`models/SO5DQCP/src/action.jl`

共定义 **25** 个核心函数：

#### 1. `action_bins(costs, count=Threads.nthreads()`
- **定义位置**：第 15 行
- **完整签名**：`action_bins(costs, count=Threads.nthreads()`
- **多线程并发**：单线程执行（潜在多核并发盲区）
- **内存特征**：存在显式数组/字典内存分配
- **源码注释**：Largest-cost-first bins are constructed once, outside the hot action.
- **关键逻辑概要**：实现相关算符矩阵元、张量装配或投影收缩逻辑。

#### 2. `Base.size(A::BlockAction)`
- **定义位置**：第 41 行
- **完整签名**：`Base.size(A::BlockAction)`
- **多线程并发**：单线程执行（潜在多核并发盲区）
- **内存特征**：就地变换/低分配操作
- **关键逻辑概要**：实现相关算符矩阵元、张量装配或投影收缩逻辑。

#### 3. `LinearAlgebra.issymmetric(::BlockAction)`
- **定义位置**：第 42 行
- **完整签名**：`LinearAlgebra.issymmetric(::BlockAction)`
- **多线程并发**：单线程执行（潜在多核并发盲区）
- **内存特征**：就地变换/低分配操作
- **关键逻辑概要**：实现相关算符矩阵元、张量装配或投影收缩逻辑。

#### 4. `LinearAlgebra.ishermitian(::BlockAction)`
- **定义位置**：第 43 行
- **完整签名**：`LinearAlgebra.ishermitian(::BlockAction)`
- **多线程并发**：单线程执行（潜在多核并发盲区）
- **内存特征**：就地变换/低分配操作
- **关键逻辑概要**：实现相关算符矩阵元、张量装配或投影收缩逻辑。

#### 5. `add(t,coef,reverse=false)`
- **定义位置**：第 71 行
- **完整签名**：`add(t,coef,reverse=false)`
- **多线程并发**：单线程执行（潜在多核并发盲区）
- **内存特征**：存在显式数组/字典内存分配
- **关键逻辑概要**：实现相关算符矩阵元、张量装配或投影收缩逻辑。

#### 6. `gather!(A::BlockAction,x)`
- **定义位置**：第 84 行
- **完整签名**：`gather!(A::BlockAction,x)`
- **多线程并发**：单线程执行（潜在多核并发盲区）
- **内存特征**：就地变换/低分配操作
- **关键逻辑概要**：实现相关算符矩阵元、张量装配或投影收缩逻辑。

#### 7. `gather_layout!(matrices,sector,x,groups=eachindex(sector.groups)`
- **定义位置**：第 85 行
- **完整签名**：`gather_layout!(matrices,sector,x,groups=eachindex(sector.groups)`
- **多线程并发**：单线程执行（潜在多核并发盲区）
- **内存特征**：就地变换/低分配操作
- **关键逻辑概要**：实现相关算符矩阵元、张量装配或投影收缩逻辑。

#### 8. `contract_owner!(A,gi)`
- **定义位置**：第 93 行
- **完整签名**：`contract_owner!(A,gi)`
- **多线程并发**：`Threads.@threads` 并行化
- **内存特征**：存在显式数组/字典内存分配
- **关键逻辑概要**：实现相关算符矩阵元、张量装配或投影收缩逻辑。

#### 9. `contract_tile!(A,tile::OwnerTile)`
- **定义位置**：第 101 行
- **完整签名**：`contract_tile!(A,tile::OwnerTile)`
- **多线程并发**：`Threads.@threads` 并行化
- **内存特征**：存在显式数组/字典内存分配
- **源码注释**：Tiles of one owner use disjoint rows of every shared scratch matrix.
- **关键逻辑概要**：实现相关算符矩阵元、张量装配或投影收缩逻辑。

#### 10. `length(rows)`
- **定义位置**：第 103 行
- **完整签名**：`length(rows)`
- **多线程并发**：`Threads.@threads` 并行化
- **内存特征**：存在显式数组/字典内存分配
- **关键逻辑概要**：实现相关算符矩阵元、张量装配或投影收缩逻辑。

#### 11. `LinearAlgebra.mul!(y::AbstractVector{Float64},A::BlockAction,x::AbstractVector{Float64})`
- **定义位置**：第 111 行
- **完整签名**：`LinearAlgebra.mul!(y::AbstractVector{Float64},A::BlockAction,x::AbstractVector{Float64})`
- **多线程并发**：`Threads.@threads` 并行化
- **内存特征**：存在显式数组/字典内存分配
- **关键逻辑概要**：实现相关算符矩阵元、张量装配或投影收缩逻辑。

#### 12. `length(x)`
- **定义位置**：第 112 行
- **完整签名**：`length(x)`
- **多线程并发**：`Threads.@threads` 并行化
- **内存特征**：就地变换/低分配操作
- **关键逻辑概要**：实现相关算符矩阵元、张量装配或投影收缩逻辑。

#### 13. `scatter_layout!(y,sector,matrices,groups=eachindex(sector.groups)`
- **定义位置**：第 138 行
- **完整签名**：`scatter_layout!(y,sector,matrices,groups=eachindex(sector.groups)`
- **多线程并发**：单线程执行（潜在多核并发盲区）
- **内存特征**：存在显式数组/字典内存分配
- **关键逻辑概要**：实现相关算符矩阵元、张量装配或投影收缩逻辑。

#### 14. `CompactAction(A::BlockAction,U::OrbitIsometry;orbit_parallel_work=DEFAULT_ORBIT_PARALLEL_WORK)`
- **定义位置**：第 163 行
- **完整签名**：`CompactAction(A::BlockAction,U::OrbitIsometry;orbit_parallel_work=DEFAULT_ORBIT_PARALLEL_WORK)`
- **多线程并发**：单线程执行（潜在多核并发盲区）
- **内存特征**：存在显式数组/字典内存分配
- **关键逻辑概要**：实现相关算符矩阵元、张量装配或投影收缩逻辑。

#### 15. `Base.size(A::CompactAction)`
- **定义位置**：第 170 行
- **完整签名**：`Base.size(A::CompactAction)`
- **多线程并发**：`Threads.@threads` 并行化
- **内存特征**：存在显式数组/字典内存分配
- **关键逻辑概要**：实现相关算符矩阵元、张量装配或投影收缩逻辑。

#### 16. `LinearAlgebra.issymmetric(::CompactAction)`
- **定义位置**：第 171 行
- **完整签名**：`LinearAlgebra.issymmetric(::CompactAction)`
- **多线程并发**：`Threads.@threads` 并行化
- **内存特征**：存在显式数组/字典内存分配
- **关键逻辑概要**：实现相关算符矩阵元、张量装配或投影收缩逻辑。

#### 17. `LinearAlgebra.ishermitian(::CompactAction)`
- **定义位置**：第 172 行
- **完整签名**：`LinearAlgebra.ishermitian(::CompactAction)`
- **多线程并发**：`Threads.@threads` 并行化
- **内存特征**：存在显式数组/字典内存分配
- **关键逻辑概要**：实现相关算符矩阵元、张量装配或投影收缩逻辑。

#### 18. `lift_orbit!(A,x,oi)`
- **定义位置**：第 173 行
- **完整签名**：`lift_orbit!(A,x,oi)`
- **多线程并发**：`Threads.@threads` 并行化
- **内存特征**：存在显式数组/字典内存分配
- **关键逻辑概要**：实现相关算符矩阵元、张量装配或投影收缩逻辑。

#### 19. `restrict_orbit!(y,A,oi)`
- **定义位置**：第 180 行
- **完整签名**：`restrict_orbit!(y,A,oi)`
- **多线程并发**：`Threads.@threads` 并行化
- **内存特征**：存在显式数组/字典内存分配
- **关键逻辑概要**：实现相关算符矩阵元、张量装配或投影收缩逻辑。

#### 20. `LinearAlgebra.mul!(y::AbstractVector{Float64},A::CompactAction,x::AbstractVector{Float64})`
- **定义位置**：第 187 行
- **完整签名**：`LinearAlgebra.mul!(y::AbstractVector{Float64},A::CompactAction,x::AbstractVector{Float64})`
- **多线程并发**：`Threads.@threads` 并行化
- **内存特征**：存在显式数组/字典内存分配
- **关键逻辑概要**：实现相关算符矩阵元、张量装配或投影收缩逻辑。

#### 21. `length(x)`
- **定义位置**：第 188 行
- **完整签名**：`length(x)`
- **多线程并发**：`Threads.@threads` 并行化
- **内存特征**：存在显式数组/字典内存分配
- **关键逻辑概要**：实现相关算符矩阵元、张量装配或投影收缩逻辑。

#### 22. `affine_family(s::BlockLazySector;compact=false,parallel=false,isometry=nothing)`
- **定义位置**：第 224 行
- **完整签名**：`affine_family(s::BlockLazySector;compact=false,parallel=false,isometry=nothing)`
- **多线程并发**：单线程执行（潜在多核并发盲区）
- **内存特征**：存在显式数组/字典内存分配
- **关键逻辑概要**：实现相关算符矩阵元、张量装配或投影收缩逻辑。

#### 23. `at(f::DQCPFamily,V0)`
- **定义位置**：第 230 行
- **完整签名**：`at(f::DQCPFamily,V0)`
- **多线程并发**：单线程执行（潜在多核并发盲区）
- **内存特征**：存在显式数组/字典内存分配
- **关键逻辑概要**：实现相关算符矩阵元、张量装配或投影收缩逻辑。

#### 24. `action_workspace(A::BlockAction)`
- **定义位置**：第 233 行
- **完整签名**：`action_workspace(A::BlockAction)`
- **多线程并发**：单线程执行（潜在多核并发盲区）
- **内存特征**：存在显式数组/字典内存分配
- **关键逻辑概要**：实现相关算符矩阵元、张量装配或投影收缩逻辑。

#### 25. `action_workspace(A::CompactAction)`
- **定义位置**：第 239 行
- **完整签名**：`action_workspace(A::CompactAction)`
- **多线程并发**：单线程执行（潜在多核并发盲区）
- **内存特征**：就地变换/低分配操作
- **关键逻辑概要**：实现相关算符矩阵元、张量装配或投影收缩逻辑。

### 文件：`models/SO5DQCP/src/angular.jl`

*该文件主要包含常量定义、结构体声明或全局 include 语句。*

### 文件：`models/SO5DQCP/src/blocks.jl`

共定义 **7** 个核心函数：

#### 1. `cluster_layout_key(c::ClusterState)`
- **定义位置**：第 36 行
- **完整签名**：`cluster_layout_key(c::ClusterState)`
- **多线程并发**：单线程执行（潜在多核并发盲区）
- **内存特征**：存在显式数组/字典内存分配
- **关键逻辑概要**：实现相关算符矩阵元、张量装配或投影收缩逻辑。

#### 2. `build_cluster_layouts(channels)`
- **定义位置**：第 38 行
- **完整签名**：`build_cluster_layouts(channels)`
- **多线程并发**：单线程执行（潜在多核并发盲区）
- **内存特征**：存在显式数组/字典内存分配
- **关键逻辑概要**：实现相关算符矩阵元、张量装配或投影收缩逻辑。

#### 3. `build_coupled_groups(channels,layouts)`
- **定义位置**：第 56 行
- **完整签名**：`build_coupled_groups(channels,layouts)`
- **多线程并发**：单线程执行（潜在多核并发盲区）
- **内存特征**：存在显式数组/字典内存分配
- **关键逻辑概要**：实现相关算符矩阵元、张量装配或投影收缩逻辑。

#### 4. `sum(g.dim13*g.dim24 for g in groups)`
- **定义位置**：第 74 行
- **完整签名**：`sum(g.dim13*g.dim24 for g in groups)`
- **多线程并发**：单线程执行（潜在多核并发盲区）
- **内存特征**：存在显式数组/字典内存分配
- **关键逻辑概要**：实现相关算符矩阵元、张量装配或投影收缩逻辑。

#### 5. `cluster_layout_key(output)`
- **定义位置**：第 91 行
- **完整签名**：`cluster_layout_key(output)`
- **多线程并发**：单线程执行（潜在多核并发盲区）
- **内存特征**：存在显式数组/字典内存分配
- **关键逻辑概要**：实现相关算符矩阵元、张量装配或投影收缩逻辑。

#### 6. `build_block_lazy_sector(N::Int;two_L::Int=0,q1::Int=0,q2::Int=0,tower=Tower(N)`
- **定义位置**：第 99 行
- **完整签名**：`build_block_lazy_sector(N::Int;two_L::Int=0,q1::Int=0,q2::Int=0,tower=Tower(N)`
- **多线程并发**：单线程执行（潜在多核并发盲区）
- **内存特征**：存在显式数组/字典内存分配
- **关键逻辑概要**：实现相关算符矩阵元、张量装配或投影收缩逻辑。

#### 7. `block(outkey,inkey,kind;lam=0,active=:a)`
- **定义位置**：第 110 行
- **完整签名**：`block(outkey,inkey,kind;lam=0,active=:a)`
- **多线程并发**：单线程执行（潜在多核并发盲区）
- **内存特征**：存在显式数组/字典内存分配
- **关键逻辑概要**：实现相关算符矩阵元、张量装配或投影收缩逻辑。

### 文件：`models/SO5DQCP/src/channels.jl`

共定义 **13** 个核心函数：

#### 1. `channel_key(c::FourChannel)`
- **定义位置**：第 9 行
- **完整签名**：`channel_key(c::FourChannel)`
- **多线程并发**：`Threads.@threads` 并行化
- **内存特征**：就地变换/低分配操作
- **关键逻辑概要**：实现相关算符矩阵元、张量装配或投影收缩逻辑。

#### 2. `channel_size(c::FourChannel)`
- **定义位置**：第 11 行
- **完整签名**：`channel_size(c::FourChannel)`
- **多线程并发**：`Threads.@threads` 并行化
- **内存特征**：就地变换/低分配操作
- **关键逻辑概要**：实现相关算符矩阵元、张量装配或投影收缩逻辑。

#### 3. `m13(c)`
- **定义位置**：第 12 行
- **完整签名**：`m13(c)`
- **多线程并发**：`Threads.@threads` 并行化
- **内存特征**：就地变换/低分配操作
- **关键逻辑概要**：实现相关算符矩阵元、张量装配或投影收缩逻辑。

#### 4. `cluster13(c)`
- **定义位置**：第 17 行
- **完整签名**：`cluster13(c)`
- **多线程并发**：`Threads.@threads` 并行化
- **内存特征**：就地变换/低分配操作
- **关键逻辑概要**：实现相关算符矩阵元、张量装配或投影收缩逻辑。

#### 5. `cluster24(c)`
- **定义位置**：第 18 行
- **完整签名**：`cluster24(c)`
- **多线程并发**：`Threads.@threads` 并行化
- **内存特征**：就地变换/低分配操作
- **关键逻辑概要**：实现相关算符矩阵元、张量装配或投影收缩逻辑。

#### 6. `cluster_key(c::ClusterState)`
- **定义位置**：第 19 行
- **完整签名**：`cluster_key(c::ClusterState)`
- **多线程并发**：`Threads.@threads` 并行化
- **内存特征**：就地变换/低分配操作
- **关键逻辑概要**：实现相关算符矩阵元、张量装配或投影收缩逻辑。

#### 7. `four_channels(t::Tower,two_L::Int,q1::Int,q2::Int)`
- **定义位置**：第 21 行
- **完整签名**：`four_channels(t::Tower,two_L::Int,q1::Int,q2::Int)`
- **多线程并发**：`Threads.@threads` 并行化
- **内存特征**：就地变换/低分配操作
- **关键逻辑概要**：实现相关算符矩阵元、张量装配或投影收缩逻辑。

#### 8. `cluster_density(t::Tower,o::ClusterState,i::ClusterState,k::Int,active::Symbol)`
- **定义位置**：第 49 行
- **完整签名**：`cluster_density(t::Tower,o::ClusterState,i::ClusterState,k::Int,active::Symbol)`
- **多线程并发**：单线程执行（潜在多核并发盲区）
- **内存特征**：存在显式数组/字典内存分配
- **关键逻辑概要**：实现相关算符矩阵元、张量装配或投影收缩逻辑。

#### 9. `cluster_pair_create(t::Tower,o::ClusterState,i::ClusterState,K::Int)`
- **定义位置**：第 75 行
- **完整签名**：`cluster_pair_create(t::Tower,o::ClusterState,i::ClusterState,K::Int)`
- **多线程并发**：单线程执行（潜在多核并发盲区）
- **内存特征**：存在显式数组/字典内存分配
- **关键逻辑概要**：实现相关算符矩阵元、张量装配或投影收缩逻辑。

#### 10. `cluster_pair_annih(t::Tower,low::ClusterState,top::ClusterState,K::Int)`
- **定义位置**：第 90 行
- **完整签名**：`cluster_pair_annih(t::Tower,low::ClusterState,top::ClusterState,K::Int)`
- **多线程并发**：单线程执行（潜在多核并发盲区）
- **内存特征**：存在显式数组/字典内存分配
- **关键逻辑概要**：实现相关算符矩阵元、张量装配或投影收缩逻辑。

#### 11. `cluster_pair_scalar(t::Tower,o::ClusterState,i::ClusterState,K::Int)`
- **定义位置**：第 95 行
- **完整签名**：`cluster_pair_scalar(t::Tower,o::ClusterState,i::ClusterState,K::Int)`
- **多线程并发**：单线程执行（潜在多核并发盲区）
- **内存特征**：存在显式数组/字典内存分配
- **关键逻辑概要**：实现相关算符矩阵元、张量装配或投影收缩逻辑。

#### 12. `t_coefficient_matrix(N,lam,mu)`
- **定义位置**：第 116 行
- **完整签名**：`t_coefficient_matrix(N,lam,mu)`
- **多线程并发**：`Threads.@threads` 并行化
- **内存特征**：存在显式数组/字典内存分配
- **源码注释**：Pandya projection for the four cross-cluster density pairs.
- **关键逻辑概要**：实现相关算符矩阵元、张量装配或投影收缩逻辑。

#### 13. `pandya_coefficients(N::Int,K::Int)`
- **定义位置**：第 122 行
- **完整签名**：`pandya_coefficients(N::Int,K::Int)`
- **多线程并发**：`Threads.@threads` 并行化
- **内存特征**：存在显式数组/字典内存分配
- **关键逻辑概要**：实现相关算符矩阵元、张量装配或投影收缩逻辑。

### 文件：`models/SO5DQCP/src/observables.jl`

共定义 **24** 个核心函数：

#### 1. `observable_sector(source::BlockLazySector;two_L=source.two_L,q1=source.q1,q2=source.q2)`
- **定义位置**：第 12 行
- **完整签名**：`observable_sector(source::BlockLazySector;two_L=source.two_L,q1=source.q1,q2=source.q2)`
- **多线程并发**：单线程执行（潜在多核并发盲区）
- **内存特征**：存在显式数组/字典内存分配
- **关键逻辑概要**：实现相关算符矩阵元、张量装配或投影收缩逻辑。

#### 2. `_leaf_observable(t,nout,Jout,nin,Jin,kind)`
- **定义位置**：第 22 行
- **完整签名**：`_leaf_observable(t,nout,Jout,nin,Jin,kind)`
- **多线程并发**：单线程执行（潜在多核并发盲区）
- **内存特征**：存在显式数组/字典内存分配
- **关键逻辑概要**：实现相关算符矩阵元、张量装配或投影收缩逻辑。

#### 3. `_cluster_bilinear(t,o,i,ka,kb,k)`
- **定义位置**：第 38 行
- **完整签名**：`_cluster_bilinear(t,o,i,ka,kb,k)`
- **多线程并发**：单线程执行（潜在多核并发盲区）
- **内存特征**：存在显式数组/字典内存分配
- **关键逻辑概要**：实现相关算符矩阵元、张量装配或投影收缩逻辑。

#### 4. `_flavour_bilinear(source,target,f,g,k,scale;parallel=false)`
- **定义位置**：第 47 行
- **完整签名**：`_flavour_bilinear(source,target,f,g,k,scale;parallel=false)`
- **多线程并发**：单线程执行（潜在多核并发盲区）
- **内存特征**：存在显式数组/字典内存分配
- **关键逻辑概要**：实现相关算符矩阵元、张量装配或投影收缩逻辑。

#### 5. `block(ok,ik,ka,kb,r)`
- **定义位置**：第 59 行
- **完整签名**：`block(ok,ik,ka,kb,r)`
- **多线程并发**：单线程执行（潜在多核并发盲区）
- **内存特征**：存在显式数组/字典内存分配
- **关键逻辑概要**：实现相关算符矩阵元、张量装配或投影收缩逻辑。

#### 6. `Base.size(A::ObservableSum)`
- **定义位置**：第 95 行
- **完整签名**：`Base.size(A::ObservableSum)`
- **多线程并发**：单线程执行（潜在多核并发盲区）
- **内存特征**：存在显式数组/字典内存分配
- **关键逻辑概要**：实现相关算符矩阵元、张量装配或投影收缩逻辑。

#### 7. `LinearAlgebra.mul!(y::AbstractVector,A::ObservableSum,x::AbstractVector)`
- **定义位置**：第 96 行
- **完整签名**：`LinearAlgebra.mul!(y::AbstractVector,A::ObservableSum,x::AbstractVector)`
- **多线程并发**：单线程执行（潜在多核并发盲区）
- **内存特征**：存在显式数组/字典内存分配
- **关键逻辑概要**：实现相关算符矩阵元、张量装配或投影收缩逻辑。

#### 8. `action_workspace(A::ObservableSum)`
- **定义位置**：第 106 行
- **完整签名**：`action_workspace(A::ObservableSum)`
- **多线程并发**：单线程执行（潜在多核并发盲区）
- **内存特征**：存在显式数组/字典内存分配
- **关键逻辑概要**：实现相关算符矩阵元、张量装配或投影收缩逻辑。

#### 9. `size(F)`
- **定义位置**：第 114 行
- **完整签名**：`size(F)`
- **多线程并发**：单线程执行（潜在多核并发盲区）
- **内存特征**：就地变换/低分配操作
- **关键逻辑概要**：实现相关算符矩阵元、张量装配或投影收缩逻辑。

#### 10. `flavour_charge(source,target,F;parallel=false)`
- **定义位置**：第 132 行
- **完整签名**：`flavour_charge(source,target,F;parallel=false)`
- **多线程并发**：单线程执行（潜在多核并发盲区）
- **内存特征**：存在显式数组/字典内存分配
- **关键逻辑概要**：实现相关算符矩阵元、张量装配或投影收缩逻辑。

#### 11. `vector_tensor(source,target,component=2;kwargs...)`
- **定义位置**：第 137 行
- **完整签名**：`vector_tensor(source,target,component=2;kwargs...)`
- **多线程并发**：单线程执行（潜在多核并发盲区）
- **内存特征**：存在显式数组/字典内存分配
- **关键逻辑概要**：实现相关算符矩阵元、张量装配或投影收缩逻辑。

#### 12. `Base.size(A::SO5Casimir)`
- **定义位置**：第 144 行
- **完整签名**：`Base.size(A::SO5Casimir)`
- **多线程并发**：单线程执行（潜在多核并发盲区）
- **内存特征**：存在显式数组/字典内存分配
- **关键逻辑概要**：实现相关算符矩阵元、张量装配或投影收缩逻辑。

#### 13. `LinearAlgebra.ishermitian(::SO5Casimir)`
- **定义位置**：第 145 行
- **完整签名**：`LinearAlgebra.ishermitian(::SO5Casimir)`
- **多线程并发**：单线程执行（潜在多核并发盲区）
- **内存特征**：存在显式数组/字典内存分配
- **关键逻辑概要**：实现相关算符矩阵元、张量装配或投影收缩逻辑。

#### 14. `LinearAlgebra.mul!(y::AbstractVector,A::SO5Casimir,x::AbstractVector)`
- **定义位置**：第 146 行
- **完整签名**：`LinearAlgebra.mul!(y::AbstractVector,A::SO5Casimir,x::AbstractVector)`
- **多线程并发**：单线程执行（潜在多核并发盲区）
- **内存特征**：存在显式数组/字典内存分配
- **关键逻辑概要**：实现相关算符矩阵元、张量装配或投影收缩逻辑。

#### 15. `action_workspace(A::SO5Casimir)`
- **定义位置**：第 152 行
- **完整签名**：`action_workspace(A::SO5Casimir)`
- **多线程并发**：单线程执行（潜在多核并发盲区）
- **内存特征**：存在显式数组/字典内存分配
- **关键逻辑概要**：实现相关算符矩阵元、张量装配或投影收缩逻辑。

#### 16. `so5_casimir(source::BlockLazySector;parallel=false)`
- **定义位置**：第 155 行
- **完整签名**：`so5_casimir(source::BlockLazySector;parallel=false)`
- **多线程并发**：单线程执行（潜在多核并发盲区）
- **内存特征**：存在显式数组/字典内存分配
- **关键逻辑概要**：实现相关算符矩阵元、张量装配或投影收缩逻辑。

#### 17. `_pair_moment(K,Mout,Min)`
- **定义位置**：第 178 行
- **完整签名**：`_pair_moment(K,Mout,Min)`
- **多线程并发**：单线程执行（潜在多核并发盲区）
- **内存特征**：存在显式数组/字典内存分配
- **源码注释**：Spherical first moment of a spin-J coherent-state projector. In the convention ∫dΩ h(Ω)=H, ∫dΩ cosθ h(Ω) inserts Jz/(J+1). The ±1 components are spherical J±/sqrt(2), retaining their relative rotation signs.
- **关键逻辑概要**：实现相关算符矩阵元、张量装配或投影收缩逻辑。

#### 18. `_cluster_pair_moment(t,o,i,K)`
- **定义位置**：第 186 行
- **完整签名**：`_cluster_pair_moment(t,o,i,K)`
- **多线程并发**：单线程执行（潜在多核并发盲区）
- **内存特征**：存在显式数组/字典内存分配
- **关键逻辑概要**：实现相关算符矩阵元、张量装配或投影收缩逻辑。

#### 19. `_moment_pandya(N)`
- **定义位置**：第 209 行
- **完整签名**：`_moment_pandya(N)`
- **多线程并发**：单线程执行（潜在多核并发盲区）
- **内存特征**：存在显式数组/字典内存分配
- **关键逻辑概要**：实现相关算符矩阵元、张量装配或投影收缩逻辑。

#### 20. `_contact_moment(source,target,kind;two_M_source=source.two_L,two_M_target=target.two_L,parallel=false)`
- **定义位置**：第 235 行
- **完整签名**：`_contact_moment(source,target,kind;two_M_source=source.two_L,two_M_target=target.two_L,parallel=false)`
- **多线程并发**：单线程执行（潜在多核并发盲区）
- **内存特征**：存在显式数组/字典内存分配
- **关键逻辑概要**：实现相关算符矩阵元、张量装配或投影收缩逻辑。

#### 21. `block(ok,ik,op,rank=0,active=:a)`
- **定义位置**：第 241 行
- **完整签名**：`block(ok,ik,op,rank=0,active=:a)`
- **多线程并发**：单线程执行（潜在多核并发盲区）
- **内存特征**：存在显式数组/字典内存分配
- **关键逻辑概要**：实现相关算符矩阵元、张量装配或投影收缩逻辑。

#### 22. `cluster_key(o)`
- **定义位置**：第 247 行
- **完整签名**：`cluster_key(o)`
- **多线程并发**：单线程执行（潜在多核并发盲区）
- **内存特征**：存在显式数组/字典内存分配
- **关键逻辑概要**：实现相关算符矩阵元、张量装配或投影收缩逻辑。

#### 23. `add(oi,ii,c,R13,R24,k13,k24)`
- **定义位置**：第 256 行
- **完整签名**：`add(oi,ii,c,R13,R24,k13,k24)`
- **多线程并发**：单线程执行（潜在多核并发盲区）
- **内存特征**：存在显式数组/字典内存分配
- **关键逻辑概要**：实现相关算符矩阵元、张量装配或投影收缩逻辑。

#### 24. `hamiltonian_density_moment(source::BlockLazySector,target::BlockLazySector,V0::Real;kwargs...)`
- **定义位置**：第 328 行
- **完整签名**：`hamiltonian_density_moment(source::BlockLazySector,target::BlockLazySector,V0::Real;kwargs...)`
- **多线程并发**：单线程执行（潜在多核并发盲区）
- **内存特征**：就地变换/低分配操作
- **关键逻辑概要**：实现相关算符矩阵元、张量装配或投影收缩逻辑。

### 文件：`models/SO5DQCP/src/symmetry.jl`

共定义 **25** 个核心函数：

#### 1. `compose(after::SignedTransform, before::SignedTransform)`
- **定义位置**：第 9 行
- **完整签名**：`compose(after::SignedTransform, before::SignedTransform)`
- **多线程并发**：单线程执行（潜在多核并发盲区）
- **内存特征**：就地变换/低分配操作
- **关键逻辑概要**：实现相关算符矩阵元、张量装配或投影收缩逻辑。

#### 2. `dqcp_generators(N::Int)`
- **定义位置**：第 21 行
- **完整签名**：`dqcp_generators(N::Int)`
- **多线程并发**：单线程执行（潜在多核并发盲区）
- **内存特征**：就地变换/低分配操作
- **关键逻辑概要**：实现相关算符矩阵元、张量装配或投影收缩逻辑。

#### 3. `mapflavour(p)`
- **定义位置**：第 22 行
- **完整签名**：`mapflavour(p)`
- **多线程并发**：单线程执行（潜在多核并发盲区）
- **内存特征**：就地变换/低分配操作
- **关键逻辑概要**：实现相关算符矩阵元、张量装配或投影收缩逻辑。

#### 4. `signed_apply(g::SignedTransform,state::Int)`
- **定义位置**：第 35 行
- **完整签名**：`signed_apply(g::SignedTransform,state::Int)`
- **多线程并发**：单线程执行（潜在多核并发盲区）
- **内存特征**：就地变换/低分配操作
- **关键逻辑概要**：实现相关算符矩阵元、张量装配或投影收缩逻辑。

#### 5. `local_apply(g::SignedTransform,N::Int,source_flavour::Int,state::Int)`
- **定义位置**：第 46 行
- **完整签名**：`local_apply(g::SignedTransform,N::Int,source_flavour::Int,state::Int)`
- **多线程并发**：单线程执行（潜在多核并发盲区）
- **内存特征**：存在显式数组/字典内存分配
- **关键逻辑概要**：实现相关算符矩阵元、张量装配或投影收缩逻辑。

#### 6. `Base.size(A::CompactGenerator)`
- **定义位置**：第 73 行
- **完整签名**：`Base.size(A::CompactGenerator)`
- **多线程并发**：单线程执行（潜在多核并发盲区）
- **内存特征**：存在显式数组/字典内存分配
- **关键逻辑概要**：实现相关算符矩阵元、张量装配或投影收缩逻辑。

#### 7. `orbit_isometry(generators::Tuple)`
- **定义位置**：第 102 行
- **完整签名**：`orbit_isometry(generators::Tuple)`
- **多线程并发**：`Threads.@threads` 并行化
- **内存特征**：存在显式数组/字典内存分配
- **关键逻辑概要**：实现相关算符矩阵元、张量装配或投影收缩逻辑。

#### 8. `channel_labels(c)`
- **定义位置**：第 170 行
- **完整签名**：`channel_labels(c)`
- **多线程并发**：单线程执行（潜在多核并发盲区）
- **内存特征**：存在显式数组/字典内存分配
- **关键逻辑概要**：实现相关算符矩阵元、张量装配或投影收缩逻辑。

#### 9. `treecg(c,ms,two_L)`
- **定义位置**：第 175 行
- **完整签名**：`treecg(c,ms,two_L)`
- **多线程并发**：单线程执行（潜在多核并发盲区）
- **内存特征**：存在显式数组/字典内存分配
- **关键逻辑概要**：实现相关算符矩阵元、张量装配或投影收缩逻辑。

#### 10. `angular_overlap(source,target,source_for_target,two_L)`
- **定义位置**：第 183 行
- **完整签名**：`angular_overlap(source,target,source_for_target,two_L)`
- **多线程并发**：单线程执行（潜在多核并发盲区）
- **内存特征**：存在显式数组/字典内存分配
- **关键逻辑概要**：实现相关算符矩阵元、张量装配或投影收缩逻辑。

#### 11. `tree_cross_phase(t::Tower,g::SignedTransform,source)`
- **定义位置**：第 197 行
- **完整签名**：`tree_cross_phase(t::Tower,g::SignedTransform,source)`
- **多线程并发**：单线程执行（潜在多核并发盲区）
- **内存特征**：存在显式数组/字典内存分配
- **关键逻辑概要**：实现相关算符矩阵元、张量装配或投影收缩逻辑。

#### 12. `transformed_channel(source,g::SignedTransform,N::Int,lookup)`
- **定义位置**：第 214 行
- **完整签名**：`transformed_channel(source,g::SignedTransform,N::Int,lookup)`
- **多线程并发**：单线程执行（潜在多核并发盲区）
- **内存特征**：存在显式数组/字典内存分配
- **关键逻辑概要**：实现相关算符矩阵元、张量装配或投影收缩逻辑。

#### 13. `local_indices(index::Int,dims)`
- **定义位置**：第 232 行
- **完整签名**：`local_indices(index::Int,dims)`
- **多线程并发**：单线程执行（潜在多核并发盲区）
- **内存特征**：存在显式数组/字典内存分配
- **关键逻辑概要**：实现相关算符矩阵元、张量装配或投影收缩逻辑。

#### 14. `routed_leaf_block(blocks,source,target,source_for_target)`
- **定义位置**：第 247 行
- **完整签名**：`routed_leaf_block(blocks,source,target,source_for_target)`
- **多线程并发**：单线程执行（潜在多核并发盲区）
- **内存特征**：存在显式数组/字典内存分配
- **关键逻辑概要**：实现相关算符矩阵元、张量装配或投影收缩逻辑。

#### 15. `generator_action(sector,g::SignedTransform,name::Symbol)`
- **定义位置**：第 266 行
- **完整签名**：`generator_action(sector,g::SignedTransform,name::Symbol)`
- **多线程并发**：单线程执行（潜在多核并发盲区）
- **内存特征**：存在显式数组/字典内存分配
- **关键逻辑概要**：实现相关算符矩阵元、张量装配或投影收缩逻辑。

#### 16. `build_cd8(sector)`
- **定义位置**：第 307 行
- **完整签名**：`build_cd8(sector)`
- **多线程并发**：单线程执行（潜在多核并发盲区）
- **内存特征**：存在显式数组/字典内存分配
- **关键逻辑概要**：实现相关算符矩阵元、张量装配或投影收缩逻辑。

#### 17. `compact_projector(actions)`
- **定义位置**：第 312 行
- **完整签名**：`compact_projector(actions)`
- **多线程并发**：单线程执行（潜在多核并发盲区）
- **内存特征**：存在显式数组/字典内存分配
- **关键逻辑概要**：实现相关算符矩阵元、张量装配或投影收缩逻辑。

#### 18. `LinearAlgebra.mul!(y::AbstractVector{Float64},g::CompactGenerator,x::AbstractVector{Float64})`
- **定义位置**：第 315 行
- **完整签名**：`LinearAlgebra.mul!(y::AbstractVector{Float64},g::CompactGenerator,x::AbstractVector{Float64})`
- **多线程并发**：单线程执行（潜在多核并发盲区）
- **内存特征**：存在显式数组/字典内存分配
- **源码注释**：Generator application uses its channel routing directly, with no temporary products.
- **关键逻辑概要**：实现相关算符矩阵元、张量装配或投影收缩逻辑。

#### 19. `length(x)`
- **定义位置**：第 316 行
- **完整签名**：`length(x)`
- **多线程并发**：单线程执行（潜在多核并发盲区）
- **内存特征**：存在显式数组/字典内存分配
- **关键逻辑概要**：实现相关算符矩阵元、张量装配或投影收缩逻辑。

#### 20. `orbit_isometry(P::CompactProjector)`
- **定义位置**：第 328 行
- **完整签名**：`orbit_isometry(P::CompactProjector)`
- **多线程并发**：单线程执行（潜在多核并发盲区）
- **内存特征**：存在显式数组/字典内存分配
- **关键逻辑概要**：实现相关算符矩阵元、张量装配或投影收缩逻辑。

#### 21. `Base.size(U::OrbitIsometry)`
- **定义位置**：第 332 行
- **完整签名**：`Base.size(U::OrbitIsometry)`
- **多线程并发**：单线程执行（潜在多核并发盲区）
- **内存特征**：存在显式数组/字典内存分配
- **关键逻辑概要**：实现相关算符矩阵元、张量装配或投影收缩逻辑。

#### 22. `LinearAlgebra.mul!(y::AbstractVector,U::OrbitIsometry,x::AbstractVector)`
- **定义位置**：第 333 行
- **完整签名**：`LinearAlgebra.mul!(y::AbstractVector,U::OrbitIsometry,x::AbstractVector)`
- **多线程并发**：单线程执行（潜在多核并发盲区）
- **内存特征**：存在显式数组/字典内存分配
- **关键逻辑概要**：实现相关算符矩阵元、张量装配或投影收缩逻辑。

#### 23. `length(y)`
- **定义位置**：第 334 行
- **完整签名**：`length(y)`
- **多线程并发**：单线程执行（潜在多核并发盲区）
- **内存特征**：存在显式数组/字典内存分配
- **关键逻辑概要**：实现相关算符矩阵元、张量装配或投影收缩逻辑。

#### 24. `LinearAlgebra.mul!(y::AbstractVector,A::Adjoint{Float64,OrbitIsometry},x::AbstractVector)`
- **定义位置**：第 349 行
- **完整签名**：`LinearAlgebra.mul!(y::AbstractVector,A::Adjoint{Float64,OrbitIsometry},x::AbstractVector)`
- **多线程并发**：单线程执行（潜在多核并发盲区）
- **内存特征**：存在显式数组/字典内存分配
- **关键逻辑概要**：实现相关算符矩阵元、张量装配或投影收缩逻辑。

#### 25. `length(x)`
- **定义位置**：第 351 行
- **完整签名**：`length(x)`
- **多线程并发**：单线程执行（潜在多核并发盲区）
- **内存特征**：存在显式数组/字典内存分配
- **关键逻辑概要**：实现相关算符矩阵元、张量装配或投影收缩逻辑。

### 文件：`models/SO5DQCP/src/tensors.jl`

共定义 **13** 个核心函数：

#### 1. `Base.size(A::DensityTensor)`
- **定义位置**：第 13 行
- **完整签名**：`Base.size(A::DensityTensor)`
- **多线程并发**：`Threads.@threads` 并行化
- **内存特征**：存在显式数组/字典内存分配
- **关键逻辑概要**：实现相关算符矩阵元、张量装配或投影收缩逻辑。

#### 2. `LinearAlgebra.mul!(y::AbstractVector{Float64},A::DensityTensor,x::AbstractVector{Float64})`
- **定义位置**：第 14 行
- **完整签名**：`LinearAlgebra.mul!(y::AbstractVector{Float64},A::DensityTensor,x::AbstractVector{Float64})`
- **多线程并发**：`Threads.@threads` 并行化
- **内存特征**：存在显式数组/字典内存分配
- **关键逻辑概要**：实现相关算符矩阵元、张量装配或投影收缩逻辑。

#### 3. `length(x)`
- **定义位置**：第 15 行
- **完整签名**：`length(x)`
- **多线程并发**：`Threads.@threads` 并行化
- **内存特征**：存在显式数组/字典内存分配
- **关键逻辑概要**：实现相关算符矩阵元、张量装配或投影收缩逻辑。

#### 4. `action_workspace(A::DensityTensor)`
- **定义位置**：第 27 行
- **完整签名**：`action_workspace(A::DensityTensor)`
- **多线程并发**：单线程执行（潜在多核并发盲区）
- **内存特征**：存在显式数组/字典内存分配
- **关键逻辑概要**：实现相关算符矩阵元、张量装配或投影收缩逻辑。

#### 5. `_density_reduced(source,target,two_rank,weights,scale,parallel)`
- **定义位置**：第 33 行
- **完整签名**：`_density_reduced(source,target,two_rank,weights,scale,parallel)`
- **多线程并发**：单线程执行（潜在多核并发盲区）
- **内存特征**：存在显式数组/字典内存分配
- **关键逻辑概要**：实现相关算符矩阵元、张量装配或投影收缩逻辑。

#### 6. `length(weights)`
- **定义位置**：第 36 行
- **完整签名**：`length(weights)`
- **多线程并发**：单线程执行（潜在多核并发盲区）
- **内存特征**：存在显式数组/字典内存分配
- **关键逻辑概要**：实现相关算符矩阵元、张量装配或投影收缩逻辑。

#### 7. `block(ok,ik,active)`
- **定义位置**：第 46 行
- **完整签名**：`block(ok,ik,active)`
- **多线程并发**：单线程执行（潜在多核并发盲区）
- **内存特征**：存在显式数组/字典内存分配
- **关键逻辑概要**：实现相关算符矩阵元、张量装配或投影收缩逻辑。

#### 8. `eye(n)`
- **定义位置**：第 59 行
- **完整签名**：`eye(n)`
- **多线程并发**：单线程执行（潜在多核并发盲区）
- **内存特征**：存在显式数组/字典内存分配
- **关键逻辑概要**：实现相关算符矩阵元、张量装配或投影收缩逻辑。

#### 9. `add(oi,ii,coefficient,R13,R24)`
- **定义位置**：第 60 行
- **完整签名**：`add(oi,ii,coefficient,R13,R24)`
- **多线程并发**：单线程执行（潜在多核并发盲区）
- **内存特征**：存在显式数组/字典内存分配
- **关键逻辑概要**：实现相关算符矩阵元、张量装配或投影收缩逻辑。

#### 10. `tensor_from_blocks(source::BlockLazySector,target::BlockLazySector,blocks;two_rank::Int,parallel=false)`
- **定义位置**：第 108 行
- **完整签名**：`tensor_from_blocks(source::BlockLazySector,target::BlockLazySector,blocks;two_rank::Int,parallel=false)`
- **多线程并发**：单线程执行（潜在多核并发盲区）
- **内存特征**：存在显式数组/字典内存分配
- **关键逻辑概要**：实现相关算符矩阵元、张量装配或投影收缩逻辑。

#### 11. `size(b.R13)`
- **定义位置**：第 117 行
- **完整签名**：`size(b.R13)`
- **多线程并发**：单线程执行（潜在多核并发盲区）
- **内存特征**：存在显式数组/字典内存分配
- **关键逻辑概要**：实现相关算符矩阵元、张量装配或投影收缩逻辑。

#### 12. `coupled_tensor(source::BlockLazySector,target::BlockLazySector,blocks;two_rank::Int,parallel=false)`
- **定义位置**：第 127 行
- **完整签名**：`coupled_tensor(source::BlockLazySector,target::BlockLazySector,blocks;two_rank::Int,parallel=false)`
- **多线程并发**：单线程执行（潜在多核并发盲区）
- **内存特征**：存在显式数组/字典内存分配
- **关键逻辑概要**：实现相关算符矩阵元、张量装配或投影收缩逻辑。

#### 13. `Base.adjoint(A::DensityTensor)`
- **定义位置**：第 141 行
- **完整签名**：`Base.adjoint(A::DensityTensor)`
- **多线程并发**：单线程执行（潜在多核并发盲区）
- **内存特征**：存在显式数组/字典内存分配
- **关键逻辑概要**：实现相关算符矩阵元、张量装配或投影收缩逻辑。

### 文件：`models/SO5DQCP/src/tower.jl`

共定义 **15** 个核心函数：

#### 1. `apply_ops(state::Int, ops)`
- **定义位置**：第 2 行
- **完整签名**：`apply_ops(state::Int, ops)`
- **多线程并发**：单线程执行（潜在多核并发盲区）
- **内存特征**：存在显式数组/字典内存分配
- **源码注释**：Selected mathematical functions from e55410c FourTowerDQCP.jl; see docs/dqcp-migration.md.
- **关键逻辑概要**：实现相关算符矩阵元、张量装配或投影收缩逻辑。

#### 2. `Tower(N)`
- **定义位置**：第 23 行
- **完整签名**：`Tower(N)`
- **多线程并发**：单线程执行（潜在多核并发盲区）
- **内存特征**：存在显式数组/字典内存分配
- **关键逻辑概要**：实现相关算符矩阵元、张量装配或投影收缩逻辑。

#### 3. `_cached_compute(f,cache,key,lck::ReentrantLock)`
- **定义位置**：第 38 行
- **完整签名**：`_cached_compute(f,cache,key,lck::ReentrantLock)`
- **多线程并发**：单线程执行（潜在多核并发盲区）
- **内存特征**：存在显式数组/字典内存分配
- **关键逻辑概要**：实现相关算符矩阵元、张量装配或投影收缩逻辑。

#### 4. `blocks(t::Tower,n::Int)`
- **定义位置**：第 48 行
- **完整签名**：`blocks(t::Tower,n::Int)`
- **多线程并发**：单线程执行（潜在多核并发盲区）
- **内存特征**：存在显式数组/字典内存分配
- **关键逻辑概要**：实现相关算符矩阵元、张量装配或投影收缩逻辑。

#### 5. `blockdim(t,n,M)`
- **定义位置**：第 67 行
- **完整签名**：`blockdim(t,n,M)`
- **多线程并发**：单线程执行（潜在多核并发盲区）
- **内存特征**：存在显式数组/字典内存分配
- **关键逻辑概要**：实现相关算符矩阵元、张量装配或投影收缩逻辑。

#### 6. `block_operator(t::Tower,terms,nin,Min,nout,Mout)`
- **定义位置**：第 69 行
- **完整签名**：`block_operator(t::Tower,terms,nin,Min,nout,Mout)`
- **多线程并发**：单线程执行（潜在多核并发盲区）
- **内存特征**：存在显式数组/字典内存分配
- **关键逻辑概要**：实现相关算符矩阵元、张量装配或投影收缩逻辑。

#### 7. `robust_nullspace(A::Matrix{Float64})`
- **定义位置**：第 79 行
- **完整签名**：`robust_nullspace(A::Matrix{Float64})`
- **多线程并发**：单线程执行（潜在多核并发盲区）
- **内存特征**：存在显式数组/字典内存分配
- **关键逻辑概要**：实现相关算符矩阵元、张量装配或投影收缩逻辑。

#### 8. `highest_weights(t::Tower,n::Int)`
- **定义位置**：第 85 行
- **完整签名**：`highest_weights(t::Tower,n::Int)`
- **多线程并发**：单线程执行（潜在多核并发盲区）
- **内存特征**：存在显式数组/字典内存分配
- **关键逻辑概要**：实现相关算符矩阵元、张量装配或投影收缩逻辑。

#### 9. `multiplets(t,n)`
- **定义位置**：第 101 行
- **完整签名**：`multiplets(t,n)`
- **多线程并发**：单线程执行（潜在多核并发盲区）
- **内存特征**：存在显式数组/字典内存分配
- **关键逻辑概要**：实现相关算符矩阵元、张量装配或投影收缩逻辑。

#### 10. `t_terms(N,lam,mu)`
- **定义位置**：第 103 行
- **完整签名**：`t_terms(N,lam,mu)`
- **多线程并发**：单线程执行（潜在多核并发盲区）
- **内存特征**：存在显式数组/字典内存分配
- **关键逻辑概要**：实现相关算符矩阵元、张量装配或投影收缩逻辑。

#### 11. `stretched(t::Tower,terms,nin,Jin,nout,Jout,k)`
- **定义位置**：第 114 行
- **完整签名**：`stretched(t::Tower,terms,nin,Jin,nout,Jout,k)`
- **多线程并发**：单线程执行（潜在多核并发盲区）
- **内存特征**：就地变换/低分配操作
- **关键逻辑概要**：实现相关算符矩阵元、张量装配或投影收缩逻辑。

#### 12. `rme_t(t::Tower,n,lam,Jout,Jin)`
- **定义位置**：第 124 行
- **完整签名**：`rme_t(t::Tower,n,lam,Jout,Jin)`
- **多线程并发**：单线程执行（潜在多核并发盲区）
- **内存特征**：就地变换/低分配操作
- **关键逻辑概要**：实现相关算符矩阵元、张量装配或投影收缩逻辑。

#### 13. `rme_create1(t::Tower,n,Jout,Jin)`
- **定义位置**：第 130 行
- **完整签名**：`rme_create1(t::Tower,n,Jout,Jin)`
- **多线程并发**：单线程执行（潜在多核并发盲区）
- **内存特征**：就地变换/低分配操作
- **关键逻辑概要**：实现相关算符矩阵元、张量装配或投影收缩逻辑。

#### 14. `leaf_states(t::Tower,n,J,M)`
- **定义位置**：第 138 行
- **完整签名**：`leaf_states(t::Tower,n,J,M)`
- **多线程并发**：单线程执行（潜在多核并发盲区）
- **内存特征**：存在显式数组/字典内存分配
- **关键逻辑概要**：实现相关算符矩阵元、张量装配或投影收缩逻辑。

#### 15. `leaf_product_global(N,s1,s3,s2,s4)`
- **定义位置**：第 157 行
- **完整签名**：`leaf_product_global(N,s1,s3,s2,s4)`
- **多线程并发**：单线程执行（潜在多核并发盲区）
- **内存特征**：存在显式数组/字典内存分配
- **源码注释**：----------------------------------------------------------------------------- Four-tower channels and cluster RMEs -----------------------------------------------------------------------------
- **关键逻辑概要**：实现相关算符矩阵元、张量装配或投影收缩逻辑。

### 文件：`models/SO5DQCP/src/transitions.jl`

共定义 **1** 个核心函数：

#### 1. `cluster_transition_tables(t::Tower,channels,K,p_lam)`
- **定义位置**：第 22 行
- **完整签名**：`cluster_transition_tables(t::Tower,channels,K,p_lam)`
- **多线程并发**：`Threads.@threads` 并行化
- **内存特征**：存在显式数组/字典内存分配
- **关键逻辑概要**：实现相关算符矩阵元、张量装配或投影收缩逻辑。

### 文件：`packages/FuzzySphereCore/src/FuzzySphereCore.jl`

*该文件主要包含常量定义、结构体声明或全局 include 语句。*

### 文件：`packages/FuzzySphereCore/src/angular_momentum.jl`

共定义 **9** 个核心函数：

#### 1. `phase(n::Integer)`
- **定义位置**：第 6 行
- **完整签名**：`phase(n::Integer)`
- **多线程并发**：单线程执行（潜在多核并发盲区）
- **内存特征**：就地变换/低分配操作
- **关键逻辑概要**：实现相关算符矩阵元、张量装配或投影收缩逻辑。

#### 2. `triangle(a, b, c)`
- **定义位置**：第 7 行
- **完整签名**：`triangle(a, b, c)`
- **多线程并发**：单线程执行（潜在多核并发盲区）
- **内存特征**：就地变换/低分配操作
- **关键逻辑概要**：实现相关算符矩阵元、张量装配或投影收缩逻辑。

#### 3. `_cached(f,cache,key)`
- **定义位置**：第 14 行
- **完整签名**：`_cached(f,cache,key)`
- **多线程并发**：单线程执行（潜在多核并发盲区）
- **内存特征**：就地变换/低分配操作
- **关键逻辑概要**：实现相关算符矩阵元、张量装配或投影收缩逻辑。

#### 4. `logfact(n::Integer)`
- **定义位置**：第 16 行
- **完整签名**：`logfact(n::Integer)`
- **多线程并发**：单线程执行（潜在多核并发盲区）
- **内存特征**：就地变换/低分配操作
- **关键逻辑概要**：实现相关算符矩阵元、张量装配或投影收缩逻辑。

#### 5. `wigner3j(j1, j2, j3, m1, m2, m3)`
- **定义位置**：第 27 行
- **完整签名**：`wigner3j(j1, j2, j3, m1, m2, m3)`
- **多线程并发**：单线程执行（潜在多核并发盲区）
- **内存特征**：存在显式数组/字典内存分配
- **关键逻辑概要**：实现相关算符矩阵元、张量装配或投影收缩逻辑。

#### 6. `cg(j1,m1,j2,m2,J,M)`
- **定义位置**：第 49 行
- **完整签名**：`cg(j1,m1,j2,m2,J,M)`
- **多线程并发**：单线程执行（潜在多核并发盲区）
- **内存特征**：存在显式数组/字典内存分配
- **关键逻辑概要**：实现相关算符矩阵元、张量装配或投影收缩逻辑。

#### 7. `sixj(j1,j2,j3,j4,j5,j6)`
- **定义位置**：第 57 行
- **完整签名**：`sixj(j1,j2,j3,j4,j5,j6)`
- **多线程并发**：单线程执行（潜在多核并发盲区）
- **内存特征**：就地变换/低分配操作
- **关键逻辑概要**：实现相关算符矩阵元、张量装配或投影收缩逻辑。

#### 8. `ninej(a,b,c,d,e,f,g,h,i)`
- **定义位置**：第 80 行
- **完整签名**：`ninej(a,b,c,d,e,f,g,h,i)`
- **多线程并发**：单线程执行（潜在多核并发盲区）
- **内存特征**：就地变换/低分配操作
- **关键逻辑概要**：实现相关算符矩阵元、张量装配或投影收缩逻辑。

#### 9. `scalar_coef(j1o,j2o,j1i,j2i,L,k)`
- **定义位置**：第 87 行
- **完整签名**：`scalar_coef(j1o,j2o,j1i,j2i,L,k)`
- **多线程并发**：单线程执行（潜在多核并发盲区）
- **内存特征**：就地变换/低分配操作
- **关键逻辑概要**：实现相关算符矩阵元、张量装配或投影收缩逻辑。

### 文件：`packages/FuzzySphereCore/src/conformal.jl`

共定义 **8** 个核心函数：

#### 1. `fit_coefficients(A, b; weights=ones(length(b)`
- **定义位置**：第 6 行
- **完整签名**：`fit_coefficients(A, b; weights=ones(length(b)`
- **多线程并发**：单线程执行（潜在多核并发盲区）
- **内存特征**：就地变换/低分配操作
- **关键逻辑概要**：实现相关算符矩阵元、张量装配或投影收缩逻辑。

#### 2. `size(A, 1)`
- **定义位置**：第 8 行
- **完整签名**：`size(A, 1)`
- **多线程并发**：单线程执行（潜在多核并发盲区）
- **内存特征**：就地变换/低分配操作
- **关键逻辑概要**：实现相关算符矩阵元、张量装配或投影收缩逻辑。

#### 3. `lowering_matrix(transition, target_energies, source_energies; atol=1e-10)`
- **定义位置**：第 25 行
- **完整签名**：`lowering_matrix(transition, target_energies, source_energies; atol=1e-10)`
- **多线程并发**：单线程执行（潜在多核并发盲区）
- **内存特征**：就地变换/低分配操作
- **关键逻辑概要**：实现相关算符矩阵元、张量装配或投影收缩逻辑。

#### 4. `size(transition)`
- **定义位置**：第 26 行
- **完整签名**：`size(transition)`
- **多线程并发**：单线程执行（潜在多核并发盲区）
- **内存特征**：就地变换/低分配操作
- **关键逻辑概要**：实现相关算符矩阵元、张量装配或投影收缩逻辑。

#### 5. `k2_operator(components; weights)`
- **定义位置**：第 33 行
- **完整签名**：`k2_operator(components; weights)`
- **多线程并发**：单线程执行（潜在多核并发盲区）
- **内存特征**：就地变换/低分配操作
- **关键逻辑概要**：实现相关算符矩阵元、张量装配或投影收缩逻辑。

#### 6. `!isempty(components) && length(components)`
- **定义位置**：第 34 行
- **完整签名**：`!isempty(components) && length(components)`
- **多线程并发**：单线程执行（潜在多核并发盲区）
- **内存特征**：就地变换/低分配操作
- **关键逻辑概要**：实现相关算符矩阵元、张量装配或投影收缩逻辑。

#### 7. `project_small_k(H, K2; threshold)`
- **定义位置**：第 46 行
- **完整签名**：`project_small_k(H, K2; threshold)`
- **多线程并发**：单线程执行（潜在多核并发盲区）
- **内存特征**：就地变换/低分配操作
- **关键逻辑概要**：实现相关算符矩阵元、张量装配或投影收缩逻辑。

#### 8. `size(H)`
- **定义位置**：第 47 行
- **完整签名**：`size(H)`
- **多线程并发**：单线程执行（潜在多核并发盲区）
- **内存特征**：就地变换/低分配操作
- **关键逻辑概要**：实现相关算符矩阵元、张量装配或投影收缩逻辑。

### 文件：`packages/FuzzySphereCore/src/execution.jl`

共定义 **1** 个核心函数：

#### 1. `bounded_map(f, jobs; workers=Threads.nthreads()`
- **定义位置**：第 6 行
- **完整签名**：`bounded_map(f, jobs; workers=Threads.nthreads()`
- **多线程并发**：单线程执行（潜在多核并发盲区）
- **内存特征**：存在显式数组/字典内存分配
- **关键逻辑概要**：实现相关算符矩阵元、张量装配或投影收缩逻辑。

### 文件：`packages/FuzzySphereCore/src/operators.jl`

共定义 **24** 个核心函数：

#### 1. `AffineFamily(terms, coefficients)`
- **定义位置**：第 5 行
- **完整签名**：`AffineFamily(terms, coefficients)`
- **多线程并发**：单线程执行（潜在多核并发盲区）
- **内存特征**：存在显式数组/字典内存分配
- **关键逻辑概要**：实现相关算符矩阵元、张量装配或投影收缩逻辑。

#### 2. `all(H -> size(H)`
- **定义位置**：第 8 行
- **完整签名**：`all(H -> size(H)`
- **多线程并发**：单线程执行（潜在多核并发盲区）
- **内存特征**：存在显式数组/字典内存分配
- **关键逻辑概要**：实现相关算符矩阵元、张量装配或投影收缩逻辑。

#### 3. `action_workspace(H)`
- **定义位置**：第 14 行
- **完整签名**：`action_workspace(H)`
- **多线程并发**：单线程执行（潜在多核并发盲区）
- **内存特征**：存在显式数组/字典内存分配
- **关键逻辑概要**：实现相关算符矩阵元、张量装配或投影收缩逻辑。

#### 4. `at(family::AffineFamily, theta)`
- **定义位置**：第 21 行
- **完整签名**：`at(family::AffineFamily, theta)`
- **多线程并发**：单线程执行（潜在多核并发盲区）
- **内存特征**：存在显式数组/字典内存分配
- **关键逻辑概要**：实现相关算符矩阵元、张量装配或投影收缩逻辑。

#### 5. `length(a)`
- **定义位置**：第 23 行
- **完整签名**：`length(a)`
- **多线程并发**：单线程执行（潜在多核并发盲区）
- **内存特征**：存在显式数组/字典内存分配
- **关键逻辑概要**：实现相关算符矩阵元、张量装配或投影收缩逻辑。

#### 6. `Base.size(H::AffineAction)`
- **定义位置**：第 28 行
- **完整签名**：`Base.size(H::AffineAction)`
- **多线程并发**：单线程执行（潜在多核并发盲区）
- **内存特征**：存在显式数组/字典内存分配
- **关键逻辑概要**：实现相关算符矩阵元、张量装配或投影收缩逻辑。

#### 7. `Base.size(H::AffineAction, d::Int)`
- **定义位置**：第 29 行
- **完整签名**：`Base.size(H::AffineAction, d::Int)`
- **多线程并发**：单线程执行（潜在多核并发盲区）
- **内存特征**：存在显式数组/字典内存分配
- **关键逻辑概要**：实现相关算符矩阵元、张量装配或投影收缩逻辑。

#### 8. `LinearAlgebra.mul!(y::AbstractVector, H::AffineAction, x::AbstractVector)`
- **定义位置**：第 30 行
- **完整签名**：`LinearAlgebra.mul!(y::AbstractVector, H::AffineAction, x::AbstractVector)`
- **多线程并发**：单线程执行（潜在多核并发盲区）
- **内存特征**：存在显式数组/字典内存分配
- **关键逻辑概要**：实现相关算符矩阵元、张量装配或投影收缩逻辑。

#### 9. `action_workspace(H::AffineAction{T})`
- **定义位置**：第 42 行
- **完整签名**：`action_workspace(H::AffineAction{T})`
- **多线程并发**：单线程执行（潜在多核并发盲区）
- **内存特征**：存在显式数组/字典内存分配
- **关键逻辑概要**：实现相关算符矩阵元、张量装配或投影收缩逻辑。

#### 10. `apply(H, X::AbstractMatrix)`
- **定义位置**：第 49 行
- **完整签名**：`apply(H, X::AbstractMatrix)`
- **多线程并发**：单线程执行（潜在多核并发盲区）
- **内存特征**：存在显式数组/字典内存分配
- **关键逻辑概要**：实现相关算符矩阵元、张量装配或投影收缩逻辑。

#### 11. `apply(H, x::AbstractVector)`
- **定义位置**：第 57 行
- **完整签名**：`apply(H, x::AbstractVector)`
- **多线程并发**：单线程执行（潜在多核并发盲区）
- **内存特征**：存在显式数组/字典内存分配
- **关键逻辑概要**：实现相关算符矩阵元、张量装配或投影收缩逻辑。

#### 12. `apply!(Y::AbstractMatrix,H,X::AbstractMatrix)`
- **定义位置**：第 60 行
- **完整签名**：`apply!(Y::AbstractMatrix,H,X::AbstractMatrix)`
- **多线程并发**：单线程执行（潜在多核并发盲区）
- **内存特征**：存在显式数组/字典内存分配
- **关键逻辑概要**：实现相关算符矩阵元、张量装配或投影收缩逻辑。

#### 13. `apply!(Y::AbstractMatrix,H::StridedMatrix,X::AbstractMatrix)`
- **定义位置**：第 70 行
- **完整签名**：`apply!(Y::AbstractMatrix,H::StridedMatrix,X::AbstractMatrix)`
- **多线程并发**：单线程执行（潜在多核并发盲区）
- **内存特征**：存在显式数组/字典内存分配
- **关键逻辑概要**：实现相关算符矩阵元、张量装配或投影收缩逻辑。

#### 14. `matrix_elements(O, source, target)`
- **定义位置**：第 73 行
- **完整签名**：`matrix_elements(O, source, target)`
- **多线程并发**：单线程执行（潜在多核并发盲区）
- **内存特征**：存在显式数组/字典内存分配
- **关键逻辑概要**：实现相关算符矩阵元、张量装配或投影收缩逻辑。

#### 15. `RowSparseAction(A::SparseMatrixCSC; workers=Threads.nthreads()`
- **定义位置**：第 85 行
- **完整签名**：`RowSparseAction(A::SparseMatrixCSC; workers=Threads.nthreads()`
- **多线程并发**：单线程执行（潜在多核并发盲区）
- **内存特征**：存在显式数组/字典内存分配
- **关键逻辑概要**：实现相关算符矩阵元、张量装配或投影收缩逻辑。

#### 16. `Base.size(A::RowSparseAction)`
- **定义位置**：第 96 行
- **完整签名**：`Base.size(A::RowSparseAction)`
- **多线程并发**：单线程执行（潜在多核并发盲区）
- **内存特征**：存在显式数组/字典内存分配
- **关键逻辑概要**：实现相关算符矩阵元、张量装配或投影收缩逻辑。

#### 17. `Base.size(A::RowSparseAction,d::Int)`
- **定义位置**：第 97 行
- **完整签名**：`Base.size(A::RowSparseAction,d::Int)`
- **多线程并发**：单线程执行（潜在多核并发盲区）
- **内存特征**：存在显式数组/字典内存分配
- **关键逻辑概要**：实现相关算符矩阵元、张量装配或投影收缩逻辑。

#### 18. `_rowmul!(y,A,x,rows)`
- **定义位置**：第 98 行
- **完整签名**：`_rowmul!(y,A,x,rows)`
- **多线程并发**：单线程执行（潜在多核并发盲区）
- **内存特征**：存在显式数组/字典内存分配
- **关键逻辑概要**：实现相关算符矩阵元、张量装配或投影收缩逻辑。

#### 19. `LinearAlgebra.mul!(y::AbstractVector,A::RowSparseAction,x::AbstractVector)`
- **定义位置**：第 108 行
- **完整签名**：`LinearAlgebra.mul!(y::AbstractVector,A::RowSparseAction,x::AbstractVector)`
- **多线程并发**：单线程执行（潜在多核并发盲区）
- **内存特征**：存在显式数组/字典内存分配
- **关键逻辑概要**：实现相关算符矩阵元、张量装配或投影收缩逻辑。

#### 20. `_rowblock_add!(Y,A,X,rows,a)`
- **定义位置**：第 123 行
- **完整签名**：`_rowblock_add!(Y,A,X,rows,a)`
- **多线程并发**：单线程执行（潜在多核并发盲区）
- **内存特征**：存在显式数组/字典内存分配
- **源码注释**：One row owner traverses sparse coefficients for all RHS columns. No copy of the sparse operator, full output, or Krylov space is made for a worker.
- **关键逻辑概要**：实现相关算符矩阵元、张量装配或投影收缩逻辑。

#### 21. `apply!(Y::AbstractMatrix,A::RowSparseAction,X::AbstractMatrix)`
- **定义位置**：第 135 行
- **完整签名**：`apply!(Y::AbstractMatrix,A::RowSparseAction,X::AbstractMatrix)`
- **多线程并发**：单线程执行（潜在多核并发盲区）
- **内存特征**：存在显式数组/字典内存分配
- **关键逻辑概要**：实现相关算符矩阵元、张量装配或投影收缩逻辑。

#### 22. `rows!(rows)`
- **定义位置**：第 136 行
- **完整签名**：`rows!(rows)`
- **多线程并发**：单线程执行（潜在多核并发盲区）
- **内存特征**：存在显式数组/字典内存分配
- **关键逻辑概要**：实现相关算符矩阵元、张量装配或投影收缩逻辑。

#### 23. `apply!(Y::AbstractMatrix,H::AffineAction,X::AbstractMatrix)`
- **定义位置**：第 148 行
- **完整签名**：`apply!(Y::AbstractMatrix,H::AffineAction,X::AbstractMatrix)`
- **多线程并发**：单线程执行（潜在多核并发盲区）
- **内存特征**：存在显式数组/字典内存分配
- **关键逻辑概要**：实现相关算符矩阵元、张量装配或投影收缩逻辑。

#### 24. `rows!(rows)`
- **定义位置**：第 155 行
- **完整签名**：`rows!(rows)`
- **多线程并发**：单线程执行（潜在多核并发盲区）
- **内存特征**：就地变换/低分配操作
- **关键逻辑概要**：实现相关算符矩阵元、张量装配或投影收缩逻辑。

### 文件：`packages/FuzzySphereCore/src/projection.jl`

共定义 **7** 个核心函数：

#### 1. `IsometryAction(operator, source, target=source)`
- **定义位置**：第 11 行
- **完整签名**：`IsometryAction(operator, source, target=source)`
- **多线程并发**：单线程执行（潜在多核并发盲区）
- **内存特征**：存在显式数组/字典内存分配
- **关键逻辑概要**：实现相关算符矩阵元、张量装配或投影收缩逻辑。

#### 2. `size(operator)`
- **定义位置**：第 12 行
- **完整签名**：`size(operator)`
- **多线程并发**：单线程执行（潜在多核并发盲区）
- **内存特征**：存在显式数组/字典内存分配
- **关键逻辑概要**：实现相关算符矩阵元、张量装配或投影收缩逻辑。

#### 3. `Base.size(A::IsometryAction)`
- **定义位置**：第 18 行
- **完整签名**：`Base.size(A::IsometryAction)`
- **多线程并发**：单线程执行（潜在多核并发盲区）
- **内存特征**：存在显式数组/字典内存分配
- **关键逻辑概要**：实现相关算符矩阵元、张量装配或投影收缩逻辑。

#### 4. `Base.size(A::IsometryAction,d::Int)`
- **定义位置**：第 19 行
- **完整签名**：`Base.size(A::IsometryAction,d::Int)`
- **多线程并发**：单线程执行（潜在多核并发盲区）
- **内存特征**：存在显式数组/字典内存分配
- **关键逻辑概要**：实现相关算符矩阵元、张量装配或投影收缩逻辑。

#### 5. `LinearAlgebra.mul!(y::AbstractVector,A::IsometryAction,x::AbstractVector)`
- **定义位置**：第 20 行
- **完整签名**：`LinearAlgebra.mul!(y::AbstractVector,A::IsometryAction,x::AbstractVector)`
- **多线程并发**：单线程执行（潜在多核并发盲区）
- **内存特征**：存在显式数组/字典内存分配
- **关键逻辑概要**：实现相关算符矩阵元、张量装配或投影收缩逻辑。

#### 6. `action_workspace(A::IsometryAction)`
- **定义位置**：第 34 行
- **完整签名**：`action_workspace(A::IsometryAction)`
- **多线程并发**：单线程执行（潜在多核并发盲区）
- **内存特征**：就地变换/低分配操作
- **关键逻辑概要**：实现相关算符矩阵元、张量装配或投影收缩逻辑。

#### 7. `Base.adjoint(A::IsometryAction)`
- **定义位置**：第 35 行
- **完整签名**：`Base.adjoint(A::IsometryAction)`
- **多线程并发**：单线程执行（潜在多核并发盲区）
- **内存特征**：就地变换/低分配操作
- **关键逻辑概要**：实现相关算符矩阵元、张量装配或投影收缩逻辑。

### 文件：`packages/FuzzySphereCore/src/reduced.jl`

共定义 **6** 个核心函数：

#### 1. `_snapshot_basis(X; drop_tol=1e-10)`
- **定义位置**：第 9 行
- **完整签名**：`_snapshot_basis(X; drop_tol=1e-10)`
- **多线程并发**：单线程执行（潜在多核并发盲区）
- **内存特征**：存在显式数组/字典内存分配
- **关键逻辑概要**：实现相关算符矩阵元、张量装配或投影收缩逻辑。

#### 2. `reduced_basis(family, snapshots; drop_tol=1e-10)`
- **定义位置**：第 27 行
- **完整签名**：`reduced_basis(family, snapshots; drop_tol=1e-10)`
- **多线程并发**：单线程执行（潜在多核并发盲区）
- **内存特征**：存在显式数组/字典内存分配
- **关键逻辑概要**：实现相关算符矩阵元、张量装配或投影收缩逻辑。

#### 3. `reduced_states(rb::ReducedBasis, theta; nev=1)`
- **定义位置**：第 37 行
- **完整签名**：`reduced_states(rb::ReducedBasis, theta; nev=1)`
- **多线程并发**：单线程执行（潜在多核并发盲区）
- **内存特征**：就地变换/低分配操作
- **关键逻辑概要**：实现相关算符矩阵元、张量装配或投影收缩逻辑。

#### 4. `length(c)`
- **定义位置**：第 40 行
- **完整签名**：`length(c)`
- **多线程并发**：单线程执行（潜在多核并发盲区）
- **内存特征**：就地变换/低分配操作
- **关键逻辑概要**：实现相关算符矩阵元、张量装配或投影收缩逻辑。

#### 5. `reduce_operator(O, target::ReducedBasis, source::ReducedBasis)`
- **定义位置**：第 54 行
- **完整签名**：`reduce_operator(O, target::ReducedBasis, source::ReducedBasis)`
- **多线程并发**：单线程执行（潜在多核并发盲区）
- **内存特征**：就地变换/低分配操作
- **关键逻辑概要**：实现相关算符矩阵元、张量装配或投影收缩逻辑。

#### 6. `greedy_basis(family, candidates; initial=first(candidates)`
- **定义位置**：第 63 行
- **完整签名**：`greedy_basis(family, candidates; initial=first(candidates)`
- **多线程并发**：单线程执行（潜在多核并发盲区）
- **内存特征**：就地变换/低分配操作
- **关键逻辑概要**：实现相关算符矩阵元、张量装配或投影收缩逻辑。

### 文件：`packages/FuzzySphereCore/src/solvers.jl`

共定义 **9** 个核心函数：

#### 1. `StateSet(E,V,residuals; info=(method=:unspecified,))`
- **定义位置**：第 8 行
- **完整签名**：`StateSet(E,V,residuals; info=(method=:unspecified,))`
- **多线程并发**：单线程执行（潜在多核并发盲区）
- **内存特征**：存在显式数组/字典内存分配
- **关键逻辑概要**：实现相关算符矩阵元、张量装配或投影收缩逻辑。

#### 2. `_residuals(H,E,V)`
- **定义位置**：第 11 行
- **完整签名**：`_residuals(H,E,V)`
- **多线程并发**：单线程执行（潜在多核并发盲区）
- **内存特征**：就地变换/低分配操作
- **关键逻辑概要**：实现相关算符矩阵元、张量装配或投影收缩逻辑。

#### 3. `_append_orthogonal!(Q,W,k,X; threshold=1e-12)`
- **定义位置**：第 19 行
- **完整签名**：`_append_orthogonal!(Q,W,k,X; threshold=1e-12)`
- **多线程并发**：单线程执行（潜在多核并发盲区）
- **内存特征**：就地变换/低分配操作
- **源码注释**：Twice modified Gram-Schmidt: preserve new directions after restart/deflation.
- **关键逻辑概要**：实现相关算符矩阵元、张量装配或投影收缩逻辑。

#### 4. `_append_block_orthogonal!(Q,W,C,k,X; threshold=1e-12)`
- **定义位置**：第 38 行
- **完整签名**：`_append_block_orthogonal!(Q,W,C,k,X; threshold=1e-12)`
- **多线程并发**：单线程执行（潜在多核并发盲区）
- **内存特征**：就地变换/低分配操作
- **源码注释**：BLAS3 CGS2 removes the old space before a thin SVD reveals independent block directions. Check their actual old-space overlap after normalization, since a small singular direction can amplify projection roundoff. Only when needed, normalized CGS2 and Householder QR correct that overlap.
- **关键逻辑概要**：实现相关算符矩阵元、张量装配或投影收缩逻辑。

#### 5. `_select_orthogonalization(strategy,n,width)`
- **定义位置**：第 95 行
- **完整签名**：`_select_orthogonalization(strategy,n,width)`
- **多线程并发**：单线程执行（潜在多核并发盲区）
- **内存特征**：就地变换/低分配操作
- **源码注释**：Resolve orthogonalization=:auto once per solve, before any workspace is allocated, so every iteration uses a fixed path at negligible cost. Measured crossovers (see packages benchmark notes): at n=30011 with ~140 incoming directions the CGS2+SVD block path wins decisively, while a full 768-dimensional solve shows no stable gain, so the gate is deliberately conservative -- both the matrix and the incoming block must be large. More BLAS threads lower the matrix threshold because the BLAS3 block kernels parallelize better than the BLAS1 MGS loops.
- **关键逻辑概要**：实现相关算符矩阵元、张量装配或投影收缩逻辑。

#### 6. `size(H,2)`
- **定义位置**：第 126 行
- **完整签名**：`size(H,2)`
- **多线程并发**：单线程执行（潜在多核并发盲区）
- **内存特征**：存在显式数组/字典内存分配
- **关键逻辑概要**：实现相关算符矩阵元、张量装配或投影收缩逻辑。

#### 7. `append!(basis,k,X)`
- **定义位置**：第 166 行
- **完整签名**：`append!(basis,k,X)`
- **多线程并发**：单线程执行（潜在多核并发盲区）
- **内存特征**：存在显式数组/字典内存分配
- **关键逻辑概要**：实现相关算符矩阵元、张量装配或投影收缩逻辑。

#### 8. `SpectrumCache(family)`
- **定义位置**：第 283 行
- **完整签名**：`SpectrumCache(family)`
- **多线程并发**：单线程执行（潜在多核并发盲区）
- **内存特征**：存在显式数组/字典内存分配
- **关键逻辑概要**：实现相关算符矩阵元、张量装配或投影收缩逻辑。

#### 9. `cached_lowest!(cache::SpectrumCache,theta;nev=6,tol=1e-9,atol=Inf,kwargs...)`
- **定义位置**：第 284 行
- **完整签名**：`cached_lowest!(cache::SpectrumCache,theta;nev=6,tol=1e-9,atol=Inf,kwargs...)`
- **多线程并发**：单线程执行（潜在多核并发盲区）
- **内存特征**：就地变换/低分配操作
- **关键逻辑概要**：实现相关算符矩阵元、张量装配或投影收缩逻辑。

### 文件：`packages/FuzzySphereCore/src/tracking.jl`

共定义 **3** 个核心函数：

#### 1. `align_subspace(reference::AbstractMatrix, current::AbstractMatrix)`
- **定义位置**：第 2 行
- **完整签名**：`align_subspace(reference::AbstractMatrix, current::AbstractMatrix)`
- **多线程并发**：单线程执行（潜在多核并发盲区）
- **内存特征**：存在显式数组/字典内存分配
- **关键逻辑概要**：实现相关算符矩阵元、张量装配或投影收缩逻辑。

#### 2. `size(reference)`
- **定义位置**：第 3 行
- **完整签名**：`size(reference)`
- **多线程并发**：单线程执行（潜在多核并发盲区）
- **内存特征**：存在显式数组/字典内存分配
- **关键逻辑概要**：实现相关算符矩阵元、张量装配或投影收缩逻辑。

#### 3. `track_subspaces(reference::StateSet, current::StateSet, clusters)`
- **定义位置**：第 21 行
- **完整签名**：`track_subspaces(reference::StateSet, current::StateSet, clusters)`
- **多线程并发**：单线程执行（潜在多核并发盲区）
- **内存特征**：存在显式数组/字典内存分配
- **关键逻辑概要**：实现相关算符矩阵元、张量装配或投影收缩逻辑。

## 3. 物理优化总结与暴跌瓶颈定位

### 1. 取得的物理进展
- 在 $O(5)$ 模型中建立了解析与迭代并行的最高权搜索链条（`exact_l.jl` + `flavor_hw.jl`）；
- 在 $SO(5)$ DQCP 模型中确立了双角动量团簇分解（Cluster 13 与 Cluster 24）架构。

### 2. 遗留的致命性能死穴
- **张量组装单线程瓶颈**：在 `build_block_lazy_sector` 中对 `groups` 的嵌套遍历完全单线程，在 $N \ge 10$ 时耗时超过千秒，CPU 利用率断崖跌至 1c；
- **全量常驻内存黑洞**：在 `observables.jl` 中构造 Casimir 时，仍通过 `observable_sector` 尝试一次性展开所有伴随扇区，未建立通道级流式释放机制，为后续 $N=11$ 内存崩溃埋下祸根。
