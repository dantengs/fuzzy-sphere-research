# 单态 S 审查包

[阅读报告](REPORT.md) · [诊断口径](scope.md)。原报告、独立 Git 仓库和封存数据均未改动。临时图 initial_plot/ 的标题存在重叠，以 results/ 下的图为准。

- 采样与复算分别使用同级目录 so5_pp1_20261213、lq1_20261213 的已有数据和 ../../dqcp_standalone 的 1c5df42。输入摘要写在 extract.py。blocks/ 是从封存检查点取出的加权和、按 0 起始链号排序的训练与留出角色索引。角色数组本身保留原计划顺序。inputs.sha256 记录首次导出及口径摘要。
- results/points.csv 含 340 个点。slices=384 为长侧，192 为短侧。raw 是二点均值，disc 是断开项，c 是直接扣除，cross 是跨链扣除。top_share 是单条链占删一平方和的最大份额。summary.csv 和 windows.csv 只含长侧。missing_boot 是窗内非正关联导致对数无定义的次数，nonpositive_gap_boot 是对数有定义但拟合能隙非正的次数。二者分母都是 8192。NPZ 保存全部复数矩阵、重抽次数矩阵和每次原列实部。由两次独立抽样得到同一条链时，跨链扣除的自配排除按重抽位置执行。
- projections/ 的投影表和数组记录全部方向、删链与失败。all 为全基，positive_k 为所有正 k，legacy_basis 沿用旧列集合。投影曲线第 0 行中心，其后先训练删除，再留出删除，顺序按 NPZ 的 train 与 hold。bad_transfer_deletions 只数可求解但本征值超范围的情况，度量失败另列。NaN 表示未定义。空白表示未计算。
- replay/ 只对事后指定的四条高影响链逐场重放。数据含原始未加权单态测量及桥权。sensitivity.csv 的 shift_if_removed 是移去一个场后重新算比值和断开项的假想改变，未应用于任何正式结果。
- 实测环境为 Ubuntu-24.04，Python 3.12.3，NumPy 2.5.5，SciPy 1.18.1。绘图使用 Windows 和微软雅黑。复核现有包可在本目录运行以下命令。

~~~bash
export PATH="$HOME/.dqcp_bench_venv/bin:$PATH"
export PYTHONDONTWRITEBYTECODE=1 OPENBLAS_NUM_THREADS=1 MKL_NUM_THREADS=1 OMP_NUM_THREADS=1
export PYTHONPATH="$(realpath ../../dqcp_standalone)"
sha256sum -c SHA256SUMS
python verify.py
~~~

重新生成时在同级新建空目录，将本目录脚本复制到新目录，保留同级 pp1_ed_audit_20261213/readback/ 中的原始逐窗检查。以下示例从本目录执行。重放工具依赖原采样计划中绝对路径绑定的本机二进制。只复算统计量时可复制原 blocks/ 和 inputs.sha256 后直接从 audit.py 开始，跳过 extract.py、replay.py 和 detail.py。

~~~bash
set -euo pipefail
P="$HOME/dqcp_so5_pp1_20261213/study"
D="$HOME/dqcp_lq1_20261213/depth"
dest=$(mktemp -d ../singlet-recheck.XXXXXX)
cp *.py scope.md inputs.sha256 "$dest/"
cd "$dest"
python extract.py blocks "$P" "$D"
sha256sum -c inputs.sha256
python audit.py results
python project.py projections
python verify.py
python replay.py "$P" replay
python detail.py
~~~

在新目录的 Windows 环境运行 `python -B plot.py results` 生成 PDF、PNG 和图表元数据。复算后优先比较 CSV 与数组的数值及所有失败位置，跨版本压缩文件不保证逐字节相同。
