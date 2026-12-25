# 已保存 initial_cache 的求解器统计

只读反序列化生产 results/n10/{scalar,stress,descendant}_initial_cache.jls；未运行新求解。读取日期2026-09-22。

| 扇区 | 求解态数 | 方法 | 迭代 | matvec计数 | restart | H作用秒 | 正交化秒 | Rayleigh–Ritz秒 |
|---|---:|---|---:|---:|---:|---:|---:|---:|
|scalar|12|block_ritz|79|896|6|391.036675534|12.861855565|7.683530339|
|stress|12|block_ritz|112|1267|8|9210.760741728|54.761350441|27.703401865|
|descendant|48|block_ritz|212|5260|15|11347.700655477|2456.216095525|209.618804758|

生产 stage_summary：prepare_stress=464.714392900秒；initial_stress=9875.494544983秒；prepare_descendant=404.707416058秒；initial_descendant=14492.811521053秒。initial阶段还含求解后的标记、全空间残差和保存等，不能要求三个求解器计时之和严格等于initial计时。

stress H作用占initial阶段93.27%，平均7.27秒/计数；descendant H作用占78.30%，平均2.16秒/计数，正交化占16.95%。没有旧版同口径matvec计数与分阶段时间，因此不能进一步定量归因于单次乘法、收敛算法或硬件各占多少。

源码路径：新版models/SO5DQCP/src/action.jl的CompactAction.mul!逐次lift、BlockAction收集/张量收缩/散布、restrict；packages/FuzzySphereCore/src/solvers.jl采用block_ritz。旧版project/dqcp_analysis/dqcp_zero_state_cache_20260905.jl第171–176行构建OpMat并调用GetEigensystem求50态，确实执行求解，不是只读旧缓存。新版小维空间不等于已经装配好的廉价小矩阵乘法；当前明确热点是重复H作用，descendant另有较大正交化成本。尚未做匹配微基准，不能宣称线程数越多导致本次变慢。
