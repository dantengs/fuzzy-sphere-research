# 守恒流 J 的隔离试验

本目录保留 [N=6、8、10 的冻结计划](PLAN.md)、实现、[全程测量](../../docs/Spin5守恒流实测.md)与[原始收据](../../results_cluster/spin5_j/README.md)。生产求解、联合约化、N=12 和 14 的程序都不加载这里的模块。最后一组压缩试验虽然降低了用时，N=10 进程峰值仍是双 SU(2) 对照的 2.25 倍。只有守恒流试验在独立目录显式使用这套实现。

## 迁移与复核

旧仓库的冻结提交 `126cd41de43de03a713dda2f99a5b3f8280134b7` 对应本仓库导入对象 `770c94798879f6142c9d5fd0871b0e877bc44dd2`。历史记录中的提交号、清单、Slurm 命令和文件路径均保持原样。新分支基于 `5cebf653389240666e36616aeaaa58fc7f540c24`。导入对象仅用来追溯，下面的检查不依赖旧仓库或迁移引用。

在本仓库根目录运行以下命令即可复核归档和现行源码的装配。这里不提交作业，不导入 block2，也不求解物理模型。

```sh
python -B v0.4.0/scripts/spin5_j/test_migration.py
```

[迁移测试](test_migration.py)调用 [summarize.py](summarize.py) 检查 163 条文件散列、24 个作业的调度终态、核绑定、检查点历史和末态身份。它从已有数据计算 [23 份测量](../../results_cluster/spin5_j/summary.csv)、[成对结果](../../results_cluster/spin5_j/comparisons.csv)、[逐扫中央切口](../../results_cluster/spin5_j/centers.csv)，再对照原表字节。作业 44699 是额外的局部张量检查。未过物理窗口的 44636 原样保留。测试会在本目录的临时子目录写出和重读隔离快照，结束即清理。二进制波函数未打包，测试不加载原始波函数。

Linux 上具备 NumPy、SciPy、psutil 等 Python 依赖时，加 `--imports` 即可分进程检查生产与隔离快照的导入、单根选项、联合约化接口和 ED 入口禁用状态。迁移时在 WSL 的 Python 3.12、NumPy 2.0.2、SciPy 1.13.1 和 psutil 7.2.2 下通过。动态库只在实际物理计算中调用，本次迁移没有测算。合并前后的新仓库验收按[分支说明](../../../../calibration-n12/docs/branches.md)另行记录。

## 独立装配

[snapshot.py](snapshot.py) 按原始 4dc7ece 输入清单（原附件 4dc7ece.sha256）逐个校验源码。共 40 份 Python、批脚本和计划文件。10 个与生产有差异的模块位于 [overlay/spin_dmrg](overlay/spin_dmrg)，其余 30 项直接复用主线已有文件与本目录的历史入口。早期 `channels.py` 仅接受公开尺寸到 N=10，这项限制留在实验副本里。若主线以后更改了共用文件，装配检测到内容不同会停止，先核对差异和冻结来源再做适配。

```sh
python -B v0.4.0/scripts/spin5_j/snapshot.py
python -B v0.4.0/scripts/spin5_j/snapshot.py --export /path/to/new-j-directory
```

第一行只查源码。第二行要求目标不存在且父目录已存在。它生成独立的 `4dc7ece/v0.4.0/spin_dmrg`、`4dc7ece/v0.3.0/fsdmrg`、原批脚本和原生绑定，不写主线包，也不修改全局导入路径。不要把 `overlay` 加入生产的 `PYTHONPATH`。不同实验即便用了同名模块，也应分别装配、分进程运行。T 的磁投影反射读出与 J 的右端伴随读出有不同限制，不交换它们的内部量子数、检查点或核验模块。

归档快照的运行环境为集群 CPython 3.9、block2 0.5.4、NumPy 2.0.2 和 SciPy 1.13.1。动态库由对应工具链准备，导出不包含它们。`native/_native_gemm.so` 对应 [native_gemm.cpp](../../../../../main/v0.3.0/tests/native_gemm.cpp)，`4dc7ece/v0.4.0/tools/verify_native/join.so` 对应 [join.cpp](../../../../../main/v0.4.0/tools/verify_native/join.cpp) 和 [build.py](../../../../../main/v0.4.0/tools/verify_native/build.py)。仅在两个文件也与冻结指纹一致时原批脚本才能执行。不同构建使用独立的版本、输入清单和输出；不改写历史文件。

## 版本与测试

每个版本可在原始 `logs/<job>.final` 的 `SubmitLine` 中查到。下表标记原运行输入及导入时的 Git 对象。迁移时对照七个清单的 257 个源码条目，各版本中反复出现的路径分开计数。两个原生库只核对历史构建指纹，没有重新构建。

| 旧提交 | 导入对象 | 用途 |
|---|---|---|
| `4d7639c` | `c80f552` | 早期小尺寸对照 |
| `2bac905` | `55d0f0b` | 分组复用双 SU(2) 的环境 |
| `775c837` | `d270e88` | N=8 检查及物理窗口 |
| `3731f69` | `9c24dac` | 两列 QR、物理漂移和斜率 |
| `418db34` | `e1786f9` | N=10 基准 |
| `1b715c5` | `bc1da5b` | 局部张量恒等式 |
| `4dc7ece` | `c33bad8` | 仅从第二扫起压缩中央切口 |

[bench.py](bench.py) 分别在求解和独立核验进程中使用右辅助 10 维伴随表示，读取物理最高权后测量原算符。`extra=0` 保留完整两站局部空间，`extra>0` 指定中央切口每侧允许新增的残差方向数。一次单向扫对应一个键维参数。`replay` 仅能重载原目录中白名单内的小尺寸检查点。[terminal.py](terminal.py) 做显式末站张量恒等式检查。两者都禁用按整链扇区构基和 ED 自动核验。实验原批脚本仅适用于装配后的目录，旧作业号和历史重放入口不作为新仓库的合并验收。
