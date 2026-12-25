# 2026-09-04/05 原始 FuzzifiED DQCP 作业源码核查

2026-09-22，只读检查；没有修改部署或提交计算。远端来源 `/nfs/work/researcher/fuzzy_sphere_so5_dqcp_20260830`。检查 launch.meta、exit.meta、部署清单、实际源码及结果 CSV。两个 20260905 部署清单逐项校验通过。不能由这些文件推断提交时的 Git branch/commit。

|作业|入口|实际工作|原基底维数|
|---|---|---|---:|
|94|dqcp_zero_state_cache_20260905.jl，sector1|零权重、Lz=0、离散偶扇区，求50态并保存；包含scalar/stress|10999976|
|96|同上，sector2|与sector1的RotY符号相反，求50态并保存；包含L=1 descendant|10969048|
|68|so5_dqcp_ope_block_clusterseu_20260903.jl，stage=sector，sector7|weight11、Lz=0、离散扇区，求50态，保存候选和全部态|36368656|
|120|dqcp_cached_projected_ope_20260905_v3.jl|读取11份态缓存，执行生成元拟合、低能K†K投影和OPE；不重新求H本征态|使用多份不同扇区缓存|

实际入口 SHA256：

- 94/96: `47f00ab09adc9ebafb4a427ef747a99803d9907dacb6fc3638008f27fe8e5c9a`
- 68: `3102d5d3d579637c25696a794f733d17758cbf17f39785466fbb57665a6a8e0e`
- 120: `5e87c2a3a778aa251d5fdfe8d4a4178a44660697ec27761a147dedc8d8264c96`

这些哈希与各作业 launch.meta 一致。94/96真正入口并非通用so5_dqcp_sector_task.jl；先前只检索通用worker不足以确认作业身份。

## 数值路径

94/96/68：Confs(粒子数,Lz,权重约束) → Basis(离散对称性) → OpMat(Operator(basis,Hterms)) → GetEigensystem → H残差 → L²/C2识别 → 保存本征态。生产参数 N=10,U0=1,V0=-0.9437,50态,tol=1e-8,ncv=110。均申请256物理核，但配置FuzzifiED/OpenMP48线程，Julia1、BLAS1，不得把申请核数当利用率。

这些作业未采用先构造固定L的exact-L基，也未预先投影到单一SO5不可约表示。94包含L0与L2，96包含奇L；标签不代表只有一个L。

FuzzifiED1.3.0 / FuzzifiED_jll1.2.4+0。OpMat以CSC形式保存非零值和索引，Hermitian/symmetric只存下三角。GetEigensystem把该数组交给编译库的实对称求解接口；库依赖Arpack_jll。Hv重复使用已装配矩阵，不在每次迭代重新收缩多体算符。求解后释放H，再依次构造并释放L²/C2，减小峰值。

68保存的h_nnz=6531439219，为OpMat的存储元素数（对称三角存储），不是完整矩阵的独立双三角计数。94/96的CSV没有记录H非零数，本核查不编造。94最大H残差4.439565e-8，96为2.690313e-9；旧显式绝对H验收阈值5e-7，与近期新路线2e-8不相同。

120的v3包装器通过v2/base调用缓存分析，实现state_index身份保持和使用时能量排序修复。读取zero1/2/13和weight11的1..8，共11份缓存。按L/C2筛选低能态，通过Operator直接作用得到转移矩阵元，在低能态数目大小的K†K矩阵中进行稠密对角化及主态投影，重组态后计算OPE。这不等于完整多体目标矩阵的稠密装配。旧尺度首先使用alpha=2/(Ecurrent-E0)，不能未换算直接和以stress定标的量比较。

## 对现有结论的限制

旧94/96/68快的证据是整个已记录工作流，不是单独ARPACK耗时；120为缓存后处理，不含缓存生产。当前SO5目标矩阵的Julia SparseArrays CSC实测不是旧FuzzifiED对称三角/OpenMP实现的直接基准，不能据此声称已经测试并否定了旧内核。

本核查不修改方案、不重新建基、不提交任务；后续实现须经用户审核。
