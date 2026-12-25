# 双根换点与固定精度的成本对照

这是 [P0.5g 冻结试验](PLAN.md) 的可选入口。A 是 96 MiB 的[原双根插件](../../speed/README.md)，B 是复用原插件并把小矩阵路径入队交给 C++ 的[环境试验](../env_path/README.md)。两种模式都需要显式选择，未更改生产求解器、原定标计划或默认插件。[实测与原始证据](../../results_cluster/pair_transfer/README.md) 单独归档。

## 离线复核

在包含实测提交历史的独立 Git 仓库根目录运行。Python 使用标准库即可，无需数值包或集群连接。

~~~powershell
$transfer = "v0.4.0/tools/pair_transfer"
python -I -S -B "$transfer/audit_transfer.py"
python -I -S -B "$transfer/test_transfer.py"
python -I -S -B v0.4.0/tools/env_path/report.py
python -I -S -B v0.4.0/tools/env_path/test_report.py
~~~

第一条核验 Git 快照、原生库、已加载模块、父态、导入读数、每一代清单、每刀局部求解、稳定条件、双根耗时及物理读数。由收据重建四张 CSV 并逐字节比对。负向测试只改内存副本。历史波函数留在集群，离线通过张量摘要和当时的数值重载记录复核，无法在本机单凭收据重做物理测量。最后两条同时检查共用的提交、加载和收据接口仍能复核 P0.5f。

## 集群复算

[stage.py](stage.py) 复用原 [cluster.py](../env_path/cluster.py)、[运行脚本](../env_path/run.sbatch)、[pin.py](../../scripts/cal14/pin.py) 与 [QA 收据收集器](../../../qa/n6/collect.py)。确认只读公共父态、44751 的编译产物和 QA 原生缓存仍在，目标节点有余量。每次用新目录名。下面示例用冻结的物理测量提交，先 N=6，再根据上一档通过的收据分别换 N=8 和 10。

~~~powershell
$sha = "f642fb63bcc1d4c92043558f04ca31d8a94344a8"
$n = 6
$tag = "replay-$n-" + (Get-Date -Format "MMddHHmmss")
python -I -S -B "$transfer/stage.py" $tag --sha $sha --n $n
python -I -S -B "$transfer/stage.py" $tag --sha $sha --n $n --submit
~~~

第一条只生成快照。第二条实际提交 Slurm。立即把最后返回的作业号填入 `$job`，以便在调度器清除终态前保存凭据。

~~~powershell
python -I -S -B "$transfer/stage.py" $tag --collect $job
python -I -S -B "$transfer/audit_transfer.py" --receipt "v0.4.0/results_cluster/pair_transfer/$tag-$job.tar.gz"
~~~

每次作业只读源目录，先在新目录做父态副本。N=6、8 的原始清单与 A1 日志同已存收据匹配，N=10 的第六代清单与公开 lo/pair 的作业号、输入、历史和读数指纹匹配。三个父态均按原身份恢复，未将新 g 写回旧身份。[anchor.py](anchor.py) 固定这三组来源，不提供从其他目录猜测检查点、自动回退或冷启动的选项。

[transfer.py](transfer.py) 复用 [fastg 的固定态核验](../../scripts/fastg/move.py)、[边界读数与密度项](../../scripts/calibration_speed/boundary.py)、[按轮选择](../../scripts/cal14/solve14.py)、[原子检查点](../../spin_dmrg/checkpoint.py) 和原 worker。通用 advance 会要求其自有的方案身份与目录结构，历史小尺寸试验和旧 N=10 端点使用不同记录格式，所以该对照单独适配父态，未放宽 advance 的许可或改写旧检查点。每轮两扫，第一轮只记录。第二轮起比较相同 g 与 M 下的同向末态，最多沿用旧程序的三轮诊断规则。超过预算未稳定会保留证据并以失败结束。斜率由同一态的物理能量与密度项之差除以 g 得到，和相邻独立变分态的有限差分不同。

## 复用实测的可选入口

[pack.py](pack.py) 不另写求解器或改写主线插件。它从已验收的逐项归档重建 B 的 13 个文件和相同的 bridge.py、walk.cpp，输出依赖清单及总清单。三档实测输入须一致。输出到全新文件，默认只在内存核对。

~~~powershell
python -I -S -B "$transfer/pack.py"
python -I -S -B "$transfer/pack.py" --output pair-path.tar
~~~

归档包外部的 walk.so 来自已核验的 [44751 编译](../env_path/build.sbatch)，配合原来的 project.so 和 _native_gemm.so。打包不带二进制、波函数、旧作业绝对路径或另一个分支的依赖。按下面的顺序在获准的新工作目录内核验。变量 archive、build 和 cache 应分别指向上一步生成的 tar、44751 构建目录和原生缓存。仅在独立的新作业内使用，不覆盖已有文件。

~~~bash
set -euo pipefail
echo "119e353f1ef81a21f83b10edf1257a97d94170393a331e91aef61b56d8796c8b  $archive" | sha256sum --strict -c -
test ! -e candidate && test ! -e pair-dispatch && test ! -e pair-path.sha256 && test ! -e walk.so || exit 1
tar --keep-old-files -xf "$archive"
cmp pair-dispatch/walk.cpp "$build/v0.4.0/tools/env_path/walk.cpp"
sha256sum --strict -c "$build/logs/libpython.sha256"
cp --no-clobber "$build/walk.so" walk.so
echo "663dbfd2f9675a9837ce8cd8f9c212995dc39d684d838edf6ec953c3a1d440f4  pair-path.sha256" | sha256sum --strict -c -
sha256sum --strict --quiet -c pair-path.sha256
cmp pair-dispatch/required.sha256 "$cache/cache.sha256"
( cd "$cache" && sha256sum --strict --quiet -c cache.sha256 )
ldd -r walk.so > path-links.log
if grep -Eq 'not found|undefined symbol' path-links.log; then exit 1; fi
~~~

**接入边界**　以下片段只表示已经核验的新调用方如何选择实测 worker。它不提交作业，也不授权任意 N 或 g。必须保留原主程序与依赖清单、角色、线程、父代、证明、预算和计时检查。在冻结新点计划前，将派生清单和总清单摘要纳入本次的输入与来源核验，并验证实际加载的两个原生库和 QA 缓存一致。原 [pinned.sbatch](../../scripts/cal14/pinned.sbatch) 与 [advance.py](../../scripts/cal14/advance.py) 固定了 A 的身份，不能仅改环境变量或在旧计划中偷换 B。现有启动器不变。新调用方通过所有原校验后，使用以下命令形式。

~~~bash
export DQCP_ENV_MANIFEST_SHA256=49e817a1533fc4caeeaf8be897dec6eb9706d7d7ff78e8fe68a99c0e1a3c1a38
export DQCP_ENV_MIB=96 PYTHONDONTWRITEBYTECODE=1
export PYTHONPATH="$PWD/pair-dispatch:$PYTHONPATH"
( cd candidate && echo "$DQCP_ENV_MANIFEST_SHA256  bundle.sha256" | sha256sum --strict -c - && sha256sum --strict --quiet -c bundle.sha256 )
python -Bu scripts/calibration/timed.py solve pinned/pin.py "$PWD/candidate/worker.py" "$solver" "$phase" pair
~~~

solver 与 phase 由原计划提供，Slurm 使用 nomultithread，进程内继续逐物理核绑定，BLAS 单线程。bridge 从当前工作目录加载 walk.so，必须保持作业目录不变，并核验所有实际模块来自选定包。不得在已加载求解器的解释器内切换。此包只涵盖双根环境路径，未测试其他数值接口。更换 CPython 3.9、平台或原生库后，需要独立复核构建、精度与性能。
