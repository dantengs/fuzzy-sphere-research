# T 跨耦合热启动对四态定标的影响

[预案](PLAN.md)固定了物理门槛、计算次序和留出设计。[实测结果](../../results_cluster/t_matching/README.md)区分原 DMRG 定标、两种 T 替换和同点确认。程序只支持注册的三个算例，真空、S、J 的波函数均不需要装载。

## 复核入口

从包含本分支及原始试验提交的 Git 仓库根目录运行。离线分析依赖 Git、Python 3.9+、NumPy、SciPy，Python 3.11 以下需要 tomli。使用原始归档生成时的插值库版本可做精确重读。下列复查不发起计算任务，也不写入确认或预测。

~~~powershell
$entry = "v0.4.0/scripts/t_matching"
$out = "v0.4.0/results_cluster/t_matching"
python -B "$entry/test_predict.py"
python -B "$entry/test_confirm.py"
python -B "$entry/predict.py"
$heldout = (Get-ChildItem -LiteralPath $out -Filter "hold10-*.tar.gz").FullName
python -B "$entry/confirm.py" $heldout
python -S -B "$entry/scalars.py"
~~~

- [部署](deploy.py)以 `9c95690` 的原始 T 试验为模板。完整核对旧 63 个文件的 Git 内容，再封装 `start.py`、节点和作业名。调度脚本改变节点、48 GiB 上限和封装入口，数值工作器本身保持不变。[参数入口](start.py)先限制尺寸和 g，随后执行原 [worker](../spin5_t_warm/worker.py)。计算和复核进程都禁用全空间、稠密及稀疏特征值求解入口。仍用 block2 Davidson，独立复核进程还禁用扫描。AB 的量子数固定 2Lz=4。独立测量 Spin 时反射到 2Lz=−4，测量算符均为轨道标量。
- [预测](predict.py)先重放原 N=6、8 和 N=10 两份高点收据，并和 N=6 新封装的两轮读数对照。用 [match.point、summary、interpolate](../calibration/match.py)读取两个端点及其门槛，只将 T 的值和斜率替入四态公式。读取的每一份文件都有 SHA-256。逐能级 Hermite 插值所得 F 与直接插 F 再互检，严禁外插。计算中只使用 DMRG 收据，禁用 `fsdmrg.ed` 导入。复查要求预测与密封数据完全一致。
- [注册确认点](register.py)要求 `proposal.json` 已按原字节提交，并完整复算。仅在此后读取原 DMRG 确认点坐标，要求其与按原两端算出的基准根相符。确认作业的 `cases.json` 同时绑定预测与历史坐标文件的散列。[共同确认](confirm.py)复查密封与两套父态，再拿确认点的其他三态组合实测的两条 T。输出相同 g 下的匹配判定、各通道能量和斜率的插值误差，以及改变 T 使判定翻转所需要的能量区间和阈值。
- [原始输入](../spin5_t_warm/parents.json)和二进制库的集群位置见[跨点试验](../spin5_t_warm/README.md)。`deploy.py` 内部调用原 `review.review`，复核时只临时配置算例、旧 T 比对表、节点和归档函数，并在退出时还原。归档中的程序不执行，重放从 Git 对象重建部署清单。波函数本体保留在集群各自目录，仓库只保存日志、元数据、分片散列和生成标记。

[独立标量复查](scalars.py)只使用 Python 标准库。它按公开原读数的十进制写法，在 45 位算术下重新组成 F、R、Δ_S 及导数。将封存的候选根代回逐态三次多项式，验证归一化和匹配判定。它不读二进制态，不能替代原始计算或源码审查。离线主流程采用 Python 3.14.6、SciPy 1.18.1、NumPy 2.4.6。若其他库版本在末位有舍入差异，字节级重读会报错，标量复查独立给出绝对容差 2×10⁻¹³ 的比较。

## 实际次序

1. 基线和门槛提交后，以 `3d41907` 的封装提交 `gate6`，核对 44771 与 44752。N=8 用同一份 `warm.py` 的 44753，按原预案核对。随后只补缺失的 `low10`。归档接收器在作业终态后立即保存 `scontrol` 的 `.final`，只下载白名单元数据。
2. 原高点 44754 和 44759 均保留，主预测只用 44754。`predict.py --seal` 只创建尚不存在的密封文件。确认点保持未注册，先提交含预测的版本。
3. `register.py` 写入公开确认坐标和两个摘要，封装提交后再启动 `hold10`。`confirm.py 归档路径 --write` 只创建缺失的汇总，已有文件只能核对。
4. 如需另作试验，使用新目录、标签及独立归档。`deploy.py 标签 --case n6|lo|confirm --sha 完整提交号` 默认只检查归档。显式 `--submit` 才会在空闲节点申请资源。`deploy.py 标签 --fetch 作业号` 收取元数据。新试验不能沿用原收据号或覆盖本地已冻结的提案。
