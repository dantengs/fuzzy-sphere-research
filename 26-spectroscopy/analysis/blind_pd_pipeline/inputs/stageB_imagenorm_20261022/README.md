`imgnorm_v2.csv` 由集群脚本 `/nfs/work/researcher/Tcc_v0.0.1_20261011/review/a1_bound_20261022/imgnorm_v2.jl` 生成（2026-10-22），只从已有的 Stage B OPE 边检查点（`stageB/{half,11}/N*/edges/*.ckpt`）读出 image_gram 和 overlaps，没有做任何新计算。

每一行对应一个源列：
- G：该源列在整个 Hilbert 空间上的像 Gram 矩阵；
- C：同一 Gram 矩阵限制在已保存目标模式上的值；
- `ckpt_sha256`：所读边检查点的哈希。

用途：盲分析 v0.3.2 用它计算截断收缩的严格误差界（审计项 A1）。

集群上的文件 sha256：
- csv：41cfa2cd6fc797d6439823cca15f6cb73eee632e42c47b77e90dd97d75a39c59
- jl：ed5ff9483a4e30c7c2d16a6abfd371fce919d2e3e79a85e5292981722837777b
