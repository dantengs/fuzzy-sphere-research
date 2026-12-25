# 应力张量 T 的 Spin(5) 单根试验

这是一条独立的 DMRG 冷启动路径。只试过半填充的 N=6、8、10 各一个耦合，未切换生产定标。先看[原始结果和失效尝试](../../results_cluster/spin5_t/README.md)与[试验设计](PLAN.md)。

## 物理量与启用范围

T 是内部 Spin(5) 单态，轨道总角动量 L=2。两条路径都固定轴向磁投影 Lz=2。AB 用两个 SU(2) 子群约化，解 H+8C₂，其中 H 为物理哈密顿量，C₂ 是内部二次 Casimir 算符。Spin 路径直接保留内部单态，在右端增加粒子数为零、内部为单态、2Lz=−4 的辅助标签。物理部分的 2Lz=4，故可以复用总投影为零的张量收缩。此空间上 C₂ 恒为零，变分算符为 H。两种表示都要测 ⟨L²⟩，目标值为 6。轨道方向只利用 U(1) 对称性，完整 SO(3) 联合约化尚未测试。

[cal14 计划](../cal14/plans.py)记录 L² 与 C₂ 罚系数各 8，分别用于真空/S 和 AB 的 T，J 解物理 H。[换点器](../fastg/move.py)用父态及罚系数核对身份，AB 的 T 要求 0 < λ ≤ 8。**不能将 λ 设成 0 来启用此分支**。单根 Spin 路径需要独立的表示、边界标签、读数和恢复身份。其检查点不能传给 AB、双根或联合约化程序。尚未验证跨点热启和四态定标收益，也未扩展 N=12、14。生产 [channels.py](../../spin_dmrg/channels.py) 和双根默认配置保持原样。

| 尺寸与耦合 g | 已测的冷启动选择 | 耗时口径 |
|---|---|---|
| 6，0.8614354464649371 | 保留 AB | 历史首次同时达标为 AB 1.554 秒、普通 Spin 1.707 秒、压缩 Spin 1.922 秒 |
| 8，0.8903705662882018 | 普通 Spin 是较快候选 | 同口径为 AB 14.973 秒、普通 Spin 10.094 秒、压缩 Spin 11.405 秒 |
| 10，0.9437 | 完整首扫后仅压缩中间切口，额外保留至多 1536 个方向 | 同一 32 物理核顺序复测，AB 与压缩 Spin 完整进程 443.82 与 154.40 秒，计入独立核验为 544.15 与 250.45 秒 |

共同窗口为相对参考的能量**绝对误差** ≤2×10⁻⁴、|⟨L²⟩−6|≤2×10⁻³、|⟨C₂⟩|≤2×10⁻⁴。首达只作事后比较。N=10 顺序复测计入核验后的最大单进程峰值分别为 10.33 和 10.62 GiB，不能宣称全过程省内存。N=6 从 M=32 起步曾漏掉最右端空占据通道，局部残差和截断损失都很小，仍偏高 1.50×10⁻³。先核对边缘可达通道，再看同档漂移和物理量。

## 冻结与离线复核

在仓库根运行下列命令。仅需 Python 3.9+ 的标准库。第二条额外需要 Git 和本地冻结对象，最后一条的 `--repo` 需要保留实测提交。离线检查不执行压缩包内代码。

~~~powershell
python -B v0.4.0/scripts/spin5_t/stage.py
python -B v0.4.0/scripts/spin5_t/stage.py --compare
python -B v0.4.0/scripts/spin5_t/report.py
python -B qa/spin5_t/readback.py --repo
~~~

[组装器](stage.py)按[逐文件清单](snapshot.txt)核对 53 份文件，第一列是 SHA-256，第二列是冻结快照中的目标路径，第三列是当前仓库路径。10 个有差异的模块置于 [overlay/spin_dmrg](overlay/spin_dmrg)，[张量测试](overlay/tests/tensor_checks.py)在组装时才恢复测试名。其余直接复用同字节依赖。输入漂移会报错。需要独立查看时添加 `--out .local/t-snapshot-01`，目标必须尚不存在。保持 AB 与 Spin、J 与 T、生产与试验分别运行在独立进程。旧 [job.sbatch](job.sbatch) 和 [repeat.sbatch](repeat.sbatch) 记录原始布局，在新树直接执行会误用生产模块。

| 可追溯项 | 值 |
|---|---|
| 原始私有开发树 | `91cc43fb82e3632562941f01ceefdcd4a8b4b6dc` |
| 独立仓库冻结树 | `8db7ff3abfe1dd49e7ad35083ad0bfd90ef7f7f0` |
| 组装后的 source.sha256 文件摘要 | `389d7b1302a4dfae26220ced86178487d7054095f04d212f4f65ce0450b88fb6` |
| 新仓库 N=6 实测提交 | `265a7a95fe7ee9b7b90cedb45de37219d54aa17e` |
| 作业 44727 收据（原附件 t-44727.tar.gz） | `b06033a14dcb9264f720299befa0a2cd479508821429a503c010e20a919ece3e` |

字节等价针对最终冻结树。早期几轮有不同版本号，见原始输入散列。原 [汇总程序](report.py)只读重算 56 轮及 11 个独立核验的六张表。本次迁移没有重跑 N=8、10。

## 在集群复验 N=6

使用 [smoke.sbatch](smoke.sbatch)，依赖 research-cluster 的 Slurm、`example-node-384-0`、已配置的 `venv_block2`、NumPy、SciPy、block2 0.5.4 和 MKL。读取 [qa/n6 缓存清单](../../../qa/n6/cache.sha256)指定的原生矩阵乘法和环境投影库。标量算符核验另需与 原始输入（原附件 inputs.sha256） 一致的 `join.so`，可用环境变量 `T_JOIN_SO` 指向只读副本。若二进制不匹配即停止。核验器源码在 [join.cpp](../../tools/verify_native/join.cpp)。

先在仓库根用 PowerShell 指定新目录的唯一名称，核对远端节点有 8 个可用物理核和 12 GiB 以上空闲内存。每次上传到尚不存在的目录。

~~~powershell
$sha = git rev-parse HEAD
$tag = "t6-" + $sha.Substring(0,12)
$dir = "/work/example/dqcp_dmrg/spin5-t-migrate-1223/$tag"
$paths = @(python -B v0.4.0/scripts/spin5_t/stage.py --sources)
if ($paths.Count -ne 58) { throw "incorrect archive contents" }
New-Item -ItemType Directory -Force .local | Out-Null
$tar = ".local/$tag.tar"
if (Test-Path $tar) { throw "choose a new tag" }
git -c core.autocrlf=false archive --format=tar -o $tar $sha -- $paths
if ($LASTEXITCODE) { throw "archive failed" }
$sum = (Get-FileHash $tar).Hash.ToLower()
ssh research-cluster "umask 077 && mkdir '$dir'"
if ($LASTEXITCODE) { throw "choose a new directory" }
scp $tar "research-cluster:$dir/source.tar"
if ($LASTEXITCODE) { throw "transfer failed" }
ssh research-cluster "cd '$dir' && echo '$sha' > revision && echo '$sum  source.tar' > deploy.sha256 && scontrol show node -o example-node-384-0"
Write-Output $dir
~~~

在 research-cluster 上进入刚打印的目录，确认资源后执行。结束后及时保存 `scontrol show job -o "$(cat job)" > "logs/$(cat job).final"`，保留原始日志及每个进程生成的文件。

~~~bash
set -euo pipefail
umask 077
sha256sum -c deploy.sha256
test "$(git get-tar-commit-id <source.tar)" = "$(cat revision)"
mkdir logs
tar -xf source.tar
find qa v0.4.0 v0.3.0 -type f | LC_ALL=C sort | xargs sha256sum >staged.sha256
test "$(wc -l <staged.sha256)" -eq 58
sbatch --parsable -J mst5-t6 v0.4.0/scripts/spin5_t/smoke.sbatch | tee job
~~~

作业复用 [pin.py](../cal14/pin.py) 每个物理核只取一个线程，[timed.py](../calibration/timed.py) 分进程记录资源。[worker.py](worker.py) 检查亲和性、解析实际模块路径，并将导入文件与冻结清单逐一核对。求解和核验入口会导入旧 `fsdmrg.ed` 以封锁其求解例程，同时禁用 NumPy 和 SciPy 的特征值入口。30 次 Spin 双站更新全部走 block2 Olsen 迭代。测试先做五个纯张量断言组，随后两条路径各做三次往返。一次往返含一次向右扫和一次向左扫。

[作业回放](../../../qa/spin5_t/readback.py)针对 44727 的固定收据。两路各以第三代**相同已保存末态**复测 H、L²、C₂ 和斜率 −⟨P⟩，其中 H(g)=H(0)−gP。核对末态清单和目标标签。AB 读 2Lz=4，Spin 在反序轨道下读 2Lz=−4，只比较轨道标量。旧 `--audit` 在计时结束后会多扫一次，不能用其结果替代 [recheck.py](recheck.py)。收据保存检查点标识，波函数留在集群。

| 44727 的实测项 | AB | 压缩 Spin |
|---|---:|---:|
| 求解进程秒，含初始化和退出 | 2.316 | 2.917 |
| 求解峰值 KiB | 202968 | 249856 |
| 独立核验进程秒 | 1.416 | 1.366 |
| 独立核验峰值 KiB | 196800 | 202540 |
| 三次往返四个观测量相对旧 DMRG 记录的最大变化 | 8.36×10⁻¹¹ | 0 |
| 同一末态的四个观测量最大复测差 | 2.66×10⁻¹⁴ | 7.19×10⁻¹⁴ |
| 末态能量 | 14.24289128436 | 14.24289563121 |
| 末态 ⟨L²⟩ | 6.00000000000 | 6.00000522970 |

两路末态能量相差 4.35×10⁻⁶。独立核验检查同一波函数的读数，不给出它相对真本征态的误差。作业顺序占用 8 个物理核，总计 9 秒，含单元测试。主线仍需另过[标准冷启动与续算](../../../qa/n6/README.md)。
