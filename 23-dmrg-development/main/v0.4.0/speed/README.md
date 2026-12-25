# 真空与标量 S 的双根环境插件

[worker.py](extension/worker.py) 仅在新 Python 进程显式加载。它复用旧批投影器与原有求解器，按通道和当前保留基共享环境矩阵，跳过当前切口不用的方向，缓存预扩充来态与耦合表。未选择时程序沿用默认路径。当前原模型、检查点和 Davidson 局部本征求解器均由调用方提供，尺寸准入仍由原程序决定。J、T、单根试验和完整轨道联合约化不接入。

## 用法

独立检出后可直接做下面的 N=6 专项。生产接入时，先按原计划核实来源、换点、线程绑定与边界读数，再在**同样的环境和搜索路径**中替换一次双根调用。以下从 v0.4.0 目录运行，`solver` 为原入口，`phase` 为已验证的新点，`cache` 使用计划固定的 32 或 96 MiB。保持 [speed.sbatch](../scripts/cal14/speed.sbatch) 或 [pinned.sbatch](../scripts/cal14/pinned.sbatch) 的输入校验与计时包装。下列片段仅示意其中的入口，不提交作业。

~~~bash
ext="$PWD/speed/extension"
export DQCP_ENV_MANIFEST_SHA256=e47f6834726968355852053fbcecc3494485d43e5b07c572b0f72f945738b5ac
export DQCP_ENV_MIB="$cache" PYTHONDONTWRITEBYTECODE=1
( cd "$ext" && echo "$DQCP_ENV_MANIFEST_SHA256  bundle.sha256" | sha256sum -c - && sha256sum -c --quiet bundle.sha256 ) || exit 1
python -Bu "$ext/worker.py" "$solver" "$phase" pair
~~~

[清单](extension/bundle.sha256) 固定 12 个文件，另计清单自身共 13 个。来自独立仓库 `archive/20261223/split-roots` 中的 `env_profile/package-01`，按 `feature/split-roots` 冻结提交 `fd025c88222924ba5f5b6dc9c5288f6e833c7f75` 的 pair_package() 提取。历史 [source.commit](extension/source.commit) 作为原始身份保留。插件不需要另取分支、覆盖 spin_dmrg 或下载二进制。实际计算仍需调用方提供已核验的 block2、BLAS、矩阵乘与批投影原生库。不要把 overlay 加到全局搜索路径，或在已经加载求解器的进程中附加。缓存额度只约束对应缓存，无法限制整个进程峰值。

## 独立 N=6 专项

[实测结果、收据与误差](../results_cluster/pair_env/README.md)可离线重读。使用标准库与 Git，从独立仓库根运行。以下为 PowerShell 示例。

~~~powershell
$sha = "de70b0ec2481a9d4c6215ce91a1fe136f525f2ea"
$receipt = "v0.4.0/results_cluster/pair_env/pairenv-de70b0ec-44743.tar.gz"
python -I -S -B v0.4.0/speed/check.py $sha --receipt $receipt
~~~

专项检查通过后，可用标准验收的比较器与原作业 44713 核对四态数值。下面仅比较收据中的物理结果，源码一致性由上面的专项检查负责。

~~~powershell
python -B qa/n6/audit.py $receipt $sha --before qa/n6/receipts/pre02-44713.tar.gz 7d81baeb1df786645fdc7c6615828abc5cb3fdd8
~~~

需要重做计算时，使用新的提交、作业标签与仓库外结果目录。核实 research-cluster 节点余量后运行。第一条 Python 命令只检查打包，第二条才提交，第三条须立即执行并将 `$job` 设为返回的作业号。脚本只申请 example-node-384-0 上的 4 个物理核与 12 GiB，沿用 [N=6 缓存](../../qa/n6/cache.sha256)。

~~~powershell
$sha = git rev-parse HEAD
$tag = "pairenv-" + $sha.Substring(0,12)
$evidence = Join-Path (Split-Path -Parent (Get-Location).Path) "pair-env-receipts"
python -I -S -B v0.4.0/speed/check.py $sha
python -I -S -B v0.4.0/speed/check.py $sha --submit $tag
python -B qa/n6/collect.py $tag $job $evidence --wait
python -I -S -B v0.4.0/speed/check.py $sha --receipt (Join-Path $evidence "$tag-$job.tar.gz")
~~~

[专项检查](check.py)从冻结提交重建包含插件的独立 Git 归档。复用[主线验收](../../qa/n6/README.md)的调度、物理检查和读取代码，单独生成 pair.sbatch，只在两个双根进程替换启动入口。[双根驱动](check_pair.py)在导入数值插件前先启用禁止精确对角化的防护，再经 worker 调用完整原验收程序。防护不允许构造精确谱或切换稠密本征求解。原 fusion 的单轨道符号函数、双根的 2×2 正定性检查和单态的标量归一化沿用原约定。专项收据专用于本插件，不能登记作主线合并前后两次验收。
