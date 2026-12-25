# beta_v0.3.0：联合量子数构造与共享约化递推

从 alpha_0.2.0_forecast_fresh 的29135b7建立独立工作树与beta_v0.3.0分支。继承内存优化、并行优化、生产调度及全部已提交研究证据；旧目录、未跟踪的局部基底文件及集群任务均保留。FuzzySphereCore/SO5DQCP包版本为0.3.0。版本名称不代表新约化算法已通过完整物理验收。

## 保留的工作流

- 原生产compact流程继续保留，入口与耦合不改。
- research/so5_reduced_20260921：最高权/约化原型。
- research/so5_pair_basis_20260921：辛配对、Young及关系验证。
- research/so5_standalone_20260921：占据数singlet→L约化；2691 N8未通过991/987完整谱gate，且时间与内存退化。
- research/so5_coupled_20260921：直接CG耦合；2692串行和2693并行32态N8成本实验保留。
- research/so5_shared_20260921：新增共享父态约化重叠与按需耦合递推，仍有坐标展开，不冒充完整CFP矩阵元实现。

后续默认N8、并行算法、32物理核、独占节点，记录实际wall/RSS/CPU及物理残差。旧工作流不删除或覆盖。未跟踪二进制本地基底另保留副本和SHA256清单research/preserved_local_artifacts.json。

旧README完整保存（原路径 `docs/README_alpha020_inherited.md`）。历史通过记录不能替代本版本新增路线验收。N8四态差异仍待解释，新增路线完整H/KK/OPE未完成。

开发接手入口：[详细交割与测试清单](../../25-ed-development/exact-l/docs/beta_v0.3.0_%E4%B8%80%E6%AD%A5%E5%88%B0%E4%BD%8D%E5%AD%90%E7%A9%BA%E9%97%B4%E5%BC%80%E5%8F%91_%E8%AF%A6%E7%BB%86%E4%BA%A4%E5%89%B2%E4%B8%8E%E6%B5%8B%E8%AF%95%E6%B8%85%E5%8D%95_20260921.md)。2694候选试验已完成，时间改善但峰值上升，详见该文档。
