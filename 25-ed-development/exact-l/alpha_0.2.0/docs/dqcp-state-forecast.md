# 从已有N预测初始谱预算

已验收N8/N9的最大物理窗（scalar/descendant取扩展窗）为：

|扇区|N8保留态+guard|N9保留态+guard|N10预求态数|
|---|---:|---:|---:|
|scalar|8+4|8+4|12|
|stress|3+9|3+9|12|
|descendant|34+14|33+15|48|
|vector|7+5|7+5|12|

配置见experiments/dqcp_initial_budget.toml。采用最近两N保留态数的线性外推加至少2个guard，与历史已求态数的最大值比较，向上取12的倍数。本次即12/12/48/12。历史耦合分别为-0.8904/-0.915，N10为-0.9437；预算只是工作量预测，不是能量或物理完备性的外推结论。

新initial入口按预算求态；stress仍只求12态，避免因为扩大锚点计算而拖慢其他任务。当前已运行的initial不热修改：descendant可在原initial结束后用单独prefetch作业读取原始缓存，提前求到48态，保存独立的descendant_prefetch_cache.jls和完整残差。原initial缓存不覆盖。

window优先读取已完成的prefetch缓存，再使用实际stress能量和原有简并/guard规则选择与扩展能窗。若48态仍不够，按既有cached_window机制继续补算；上限和物理阈值不变。预求作业不需要stress锚点，正式window仍依赖锚点。

与单纯等待相比，可能增加算符重建和预测过量计算；收益必须看最终wall和CPU秒，不能以CPU更忙直接认定加速。

验证：N4预求/续算/完整分析与分段基线能量、KK/OPE差0，guard一致。另以N6检验非平凡缓存增长与完整H/C2残差，结果记录于实施台账。
