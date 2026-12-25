# 三路 DMRG 的只读验收

复用 cal14 和 calibration 中的目标态定义、能隙归一化、导数、局部切线和分项展开。只处理半填充同一 N、同一 g 的真空和 S 双根、J、T。求解器默认值、集群调度和张量存档均不变。测量口径见[同点报告](../../results_cluster/spectral_control/README.md)。

## 运行

在仓库根目录使用带 NumPy 和 SciPy 的 Python。重绘需要 Matplotlib 和 calibration/figures.py 支持的中文字体。

```powershell
$p = "v0.4.0/scripts/spectral_control"
$r = "v0.4.0/results_cluster/calibration_n12/dmrg"
python -B "$p/test_control.py"
python -B "$p/report.py"
python -B "$p/inspect_point.py" "$r/finalp/pair" "$r/finalj/current" "$r/finalt/stress" --raised "$r/stablep/pair" "$r/widerj/current" "$r/widert/stress"
python -B "$p/plot.py"
```

- `inspect_point.py` 按双根、J、T 顺序读取已结束的三个 worker 目录。每个目录含 result.json、round-1.json 等，父目录有 plan.json。核对计划哈希、系统、来源、目标扇区、惩罚、档位和逐轮读数。可以跨作业目录组合，三路必须同源。可选的 `--raised` 接受同源的升档组。输出每路 SHA-256 方便上游保存。它不验证张量文件内容，也不负责判断两个独立作业是否共用初态。
- `checks` 是独立数值诊断。必须三路都合格，生产记录自身也宣告 finish 和 stable，才提供 `measured`。结果不全时 `matched` 为 null，不能作未匹配负例。只有实测 |R|≤10⁻⁴ 才通过谱匹配。非奇异时额外给出 `tangent_only`，它不参与停扫。两个有效档位的差异用高档减低档。
- `report.py` 从仓库内固定输入复算四表并逐字节比对。`--write` 仅创建缺失的表。N=14 档位跨版本，需要专门用检查点来源比对，走 evidence.py 而非放宽通用工具。同一快照的中途诊断只能作历史信息。inputs.py 的采集入口专为已有的指定日志准备，离线复核无需调用。
- `test_control.py` 覆盖坏的父态标记、显式失败记录、噪声、错误去惩罚、单站点、错档与错 g、零斜率、错误根序、标签超差、共同能量平移、44 位独立代数复核等情形。

## 判据如何使用

一次完整往返含两扫。判据比较同一名义键维 M 下相邻的两个双站点往返，前一往返的终点无噪声，最后一往返两扫都无噪声。最大逐根能量漂移 ≤5×10⁻⁵，量子数期望值误差均需严格小于 0.01。双根按能量从低到高排列。按生产约定，目标 (L²,C₂) 分别为真空和 S 的 (0,0)、J 的 (2,3)、T 的 (6,0)。双根内部单态的 C₂ 在专用重复试验中由构造保证。辅助能量加过 8C₂ 时不代入物理能隙。

|action|建议检查或后续操作|
|---|---|
|next_cap|仍在预定低档，不能用作高档结果|
|strict_return|缺少满足同档、双站点、噪声限制的可比往返|
|repeat|标签通过但能量还在漂移|
|track_target|能量和目标态都未稳定，先检查初猜与根序|
|check_sector|内部扇区不符或角动量污染太大，先核对选态|
|check_cap|能量平稳但角动量未通过，建议固定初态比较更高键维|
|eligible|本路通过同档诊断，仍须检查另外两路及跨档偏移|

定 Lz，目标角动量取 l=|Lz|。归一化态若有权重 w 在更大的 L 上，则 ⟨L²⟩≥l(l+1)+2(l+1)w。因此 `leak_limit` 为 [⟨L²⟩−l(l+1)]/[2(l+1)] 截至 1。它只限制大于 l 的总占比。L 相同的错根、变分误差和有限尺寸效应另行判断。建议均不自动触发计算。
