# 重放 J 与 T 的全态核验

[方法和结果](../../docs/JT独立核验.md)记录了分批顺序、误差、机器和失败。所有方法都在相同目标、相同保存态上比较三个物理算符。原求解入口和原始历史目录保持不变。

## 接口

`spin_dmrg.jt_verify.columns` 接受单根 AB 站点列表、真实目标和已去除包装的实标量矩阵乘积算符（MPO）。输入必须来自 `verify_reduced._state` 这类完成了粒数、自旋和磁量检查的无截断副本。使用 `qr._raw_mpo` 构造未添加隐藏恒等项的 MPO，禁止用求解时投影的环境代替。输出仍是两支共同正交坐标。调用方按原有系数及范数求期望和直接残差。

```python
from collections import Counter
from functools import partial

from spin_dmrg import jt_verify, stream_verify
from verify_join import native_advance, native_form

stats = Counter()
form = native_form(stream_verify._form, stats, both=True, workers=None)
append = partial(jt_verify.packed_append, form=form)
x, y = jt_verify.columns([state], target, mpo, append=append,
                         assemble=native_advance(stats))
```

只做末站原生去重时省略 `assemble` 参数。没有原生库时省略 `append` 和 `assemble` 两个参数，可走 NumPy/SciPy 打包 QR。对于独立测试的固定量子数简化，`builders.update(jt_sectors.builders(n, target))` 只覆盖 L²、C₂ 两个构造器。三个算符分别调用，不能让第二个态复用第一个态的数值右半链。反向传播回调依赖此分支 v0.3.0 的 `assemble` 可选参数。

如需改变拼接位置，令 `cut` 为左侧保留的站点数。默认 N 站，实验比较 N−1、N、N+1。左右两半共用同一个 `cut`。这项选项不移动原矩阵乘积态的规范中心，不改变站点顺序，也不把非零末端标签映射到单态。传 `timings=Counter()` 可累计两个半链递推连同末站索引所用的秒数，末站装配则在重放入口单列计时。

### 可单独切换的部分

| 处理 | 代码入口 | 实测范围 |
|---|---|---|
| 原路径 | 调用 `qr._columns(..., skip_wide=True)` | 既有 J、T 基准 |
| 逐扇区流式处理 | `jt_verify.columns(..., append=stream_verify._append)` | N=6、8，无额外原生库 |
| 打包两列 QR | `jt_verify.columns(...)` 的默认装配 | N=6、8，无额外原生库 |
| 原生末站装配 | 单独指定示例的 `append`，省略 `assemble` | N=6、8、10，重放名 `native` |
| 原生半链装配 | 给 `assemble` 传 `native_advance(stats)`。此参数与 `append` 可独立设置 | N=6、8、10，重放名 `half`，实测同时启用原生末站 |
| 固定量子数 | 在构造 MPO 前更新 `builders`，不依赖原生装配。删除更新即恢复完整算符构造器 | N=4、6、8、10，重放名 `fixed`，实测叠加于 `half` |
| 移动切口 | 单独传 `cut`，省略即回到中央 | N=4、6、8，保留作诊断 |

上表描述的是 Python 层可组合的接口。重放入口将常用组合固定为方法名，实测覆盖表中注明的搭配。在旧生产命令行中没有加入选项或改变默认值。要完整回退，调用旧入口即可。

## 环境和目录

从新目录提交，使用 LF 换行。软件来自经项目验证的 `venv_block2`，运行测试使用 CPython 3.9。将 v0.3.0/fsdmrg、v0.4.0/spin_dmrg、v0.4.0/tools、v0.4.0/scripts/verify_jt 放在相对原路径。复制 v0.3.0/fsdmrg 至本目录 `fsdmrg`，供旧版小尺寸基准入口加载。复制 v0.3.0/configs/blind_N6.json 及 v0.4.0/scripts/n10_jt/{run.py,job.sbatch} 至本目录。所有配套文件保留引入提交与 SHA-256。`logs`、`replay` 必须为空目录。硬件、线程和内存按本次实测给出，其他机器须先核对约束与运行库。

原生装配沿用 [build.py](../../../../../main/v0.4.0/tools/verify_native/build.py)。构建在有编译器且运行库兼容的计算节点进行。核对 44138 的构建记录（原附件 job-44138.out） 后方可复用本次同一二进制。重新构建时保存自己的库散列并重过小尺寸。运行机无编译器可先测试 `baseline`、`stream`、`packed`。在作业开始前生成清单并在入口核对，不得在测量进行中更换文件。

```bash
mkdir logs replay
sha256sum fsdmrg/*.py blind_N6.json job.sbatch run.py > inputs.sha256
d=v0.4.0/scripts/verify_jt
sha256sum fsdmrg/*.py run.py "$d/fixture.py" > fixture.sha256
sha256sum v0.3.0/fsdmrg/*.py v0.4.0/spin_dmrg/*.py "$d"/* \
    v0.4.0/tools/verify_join.py v0.4.0/tools/verify_native/join.so > test.sha256
```

## 分阶段检查

以下作业名对应每个角色分别执行，`role` 取 `current` 或 `stress`。旧入口只用于 N=6。每个阶段都要检查状态、输入与物理量再进入下一阶段，不能把下面几段一次性全部提交。

```bash
sbatch --constraint=epyc7j13 -w epyc7j13-256-2 -c2 --mem=6G job.sbatch 6 "$role"
```

N=6 先对照实际末态的完整占据数基底。另在同一运行库下用 `mixed` 对两个角色检查非本征的 N=4 态和全部三种拼接位置。常数项重构还单独检查正常序算符系数。

```bash
sbatch -c2 --mem=6G "$d/test.sbatch" test mixed
```

```bash
sbatch -c2 --mem=6G "$d/test.sbatch" test 6 "$role" baseline stream packed native half fixed cut0 cutL cutR
```

N=8 先用短日程从头生成末态和旧版参考，核对成功后重放。每个方法独立进程。改变末尾参数顺序即可做反序对照，不覆盖同名结果。

```bash
sbatch -c8 --mem=20G "$d/test.sbatch" test fixture "$role"
```

```bash
sbatch -c8 --mem=16G "$d/test.sbatch" test 8 "$role" baseline native half fixed cut0 cutL cutR
```

N=10 仅限 44194 和 44195 的第 5 代（原附件 N10.sha256）。采用 [copy_public.sh](copy_public.sh) 在新目录复制，先核对十项公开散列再由原恢复接口逐个核对波函数分片。脚本绑定历史路径、作业号、目标、耦合和清单，拒绝其他态。仅在有充足余量时同机串行运行，各角色分开。此处没有调用新的求解或续算。

```bash
bash "$d/copy_public.sh" ../n10-jt-01 v0.4.0/results_cluster/n10_jt/N10.sha256
sbatch -c16 --mem=76G "$d/test.sbatch" test 10 "$role" baseline native
```

## 本次记录的复查

归档只含核验所需的可审查元数据、逐项记录和散列。完整检查点分片在集群。下列命令在 `v0.4.0/results_cluster/verify_jt` 中读取已有记录，最后一项使用上级已公开的真空/S 能量判断核验实现变化对归一化的影响。`summarize.py` 绑定本轮采集目录、输入清单和 Slurm 终态，重做独立试验时应改用对应清单。

```bash
sha256sum --quiet -c receipts.sha256
python -B ../../scripts/verify_jt/summarize.py jobs
python -B ../../scripts/verify_jt/summarize.py mixed
python -B ../../scripts/verify_jt/summarize.py results
python -B ../../scripts/verify_jt/summarize.py performance
python -B ../../scripts/verify_jt/summarize.py spectrum
```
