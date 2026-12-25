# N12 半整数扇区接入盲分析（blind_v9，2026-11-12 起草）

## 目的

把 7219 的正式 stageB 结果按 N5–11 的同一方式变成盲分析输入，然后用 blindpd v0.5.1 运行 blind_v9。stageB 结果所在目录为集群 `Tcc_XY_Lean_20261028/stageB/half/N12`，内容是 KK 源 L0–1、raw 窗口 L0–2、OPE 到 L1，共 666 行。

## 需要的输入（对照 blindpd v0.5.1 `run.py:222-299`）

| 输入 | 来源 | N12 做法 |
|---|---|---|
| `export`（stageB_meta.json + bin） | `export_stageB.jl`（sha 724d78ec，N5–11 用的同一份） | 集群作业第 2 步 |
| `rawtarget`（OPE 投到整个 raw 窗口） | `xy_half_rawtarget_v2.jl`（sha 5b25091a，N11 作业 5327 用的同一份） | 集群作业第 3 步，设 `XY_RAWTARGET_LMAX=1` |
| `production_rows` | 7219 的 `xy_blocks_raw.csv`（sha be898b54…） | 直接复制 |
| `stageB_imagenorm` | `imgnorm_v2.csv` | **不重做**。`ope_exact.py:307` 只在某个 N 没有 rawtarget 时才用它，N11 也没有这张表的行 |

两个脚本都不改。v2 只比 v1 多一个 `XY_RAWTARGET_LMAX` 开关。

## 集群作业 `jobs/N12_half_blind_export.sbatch`

- **目录：** 集群 `/nfs/work/researcher/Tcc_blindv9_N12half_20261112/`，内含 code、jobs、logs、out，以及校验清单 `export.sha256`。
- **步骤：**
  - 0：核对代码 sha、Tcc 提交、L2 payload sha、7219 的 `xy_blocks_raw` sha 和 ALL_PASS。
  - 1：用 lean v2 的 N8 回归输出做冒烟测试（`regress/N8/ref`，和 N12 一样带 `raw_phi_J_control`）。失败不中断作业。
  - 2：导出 N12。会读入 L0–L2 窗口，其中 L2 为 205.6 GB，导出时不含向量。
  - 3：rawtarget。只读入 L0、L1 窗口，生成 6 条边。门槛：投影到生产 target 后与 7219 的边相差 ≤1e-10，image Gram 相差 ≤1e-10。
  - 4：复制 production rows，打包并写出 sha256。
- **控制量边：** `edges/raw_phi_J_control.ckpt` 会被导出成一条 OPE 边，但 blindpd 按名称正则会跳过它（`ope_exact.py:195`）。
- **资源：** xeon8474c-512-1，96 线程，`--mem=400G`，时限 1 天。
  - 内存估计：第 2 步约 210–230 GB（反序列化 L2）；第 3 步约 150–200 GB（seglib 约 53 GB、L1 窗口 83 GB，再加 image 缓冲 16 GB）。
  - 时间估计：约 2–4 h，主要花在从 NFS 读窗口上。
- **输出：** `out/` 和 `blindv9_N12half_inputs.tgz`（附 sha256），通过标记为 `BLINDV9_N12HALF_EXPORT_PASS`。所有输出都写在新目录里，不写入 stageB 目录。

## blind_v9 配置草案 `config/blind_v9_N12half.json`

由 `config/make_blind_v9.py` 从 `blind_audit_v1.json` 生成。和 v1 相比只改了下面几处，其余规则和输入逐项不变：

- `run_id`、`status`；
- `stageB[0].sizes` 和 `rawtarget_sizes` 改为 5–12；
- `stageB[0]` 的 `export`、`rawtarget`、`production_rows` 三个路径改为合并后的输入库 `blind_pd_pipeline/inputs/stageB_half_v9_20261112/`。库里 N5–11 是 v1 所用输入的逐字节拷贝，复制时逐文件校验过 sha；N12 等集群作业完成后放入。库根目录有 `SHA256SUMS`；
- `window_policy_N12`：写明 N12 半整数扇区只有 KK 源 L0–1，L≥2 的半整数能级没有 N12 点。

## 运行前后的检查

1. 下载 tgz，核对 sha，解到库的 N12 位置，再运行 `make_blind_v9.py --store-only` 更新 SHA256SUMS。
2. 拿 smoke_N8 的导出与旧的 `exportB/half/N8` 对照数值。lean v2 在 N8 上已与 v1 对照过（lean_compare）。这里只确认导出脚本能正确读 lean 的格式；比较时不计本征向量符号，见下文结果。
3. **零号检查：** 用 blind_v9 配置、但把 half 规模临时设为 5–11 跑一次，结果应与 `gate090_v051` 除路径和哈希外完全一致，以此确认合并库没问题。
4. 正式运行 blind_v9：冻结 venv，不读论文数据，不运行 unblind。
5. 运行后检查 `gates.json` 里 `half_N12` 的四个门槛：kk_regression、gauge、parity_vs_integer、ope_regression。还要确认缺少 N12 点的 L≥2 半整数轨迹在拟合里的处理，与整数扇区 L4 缺 N12 时一致。

## 结果（作业 7289，2026-11-12）

- **作业：** 11-12 09:21 提交，09:45 完成，共 24 min，节点 xeon8488c-1536-0，峰值 RSS 233 GiB。8488c 从 NFS 读入并反序列化 L2 只用了 204 s，比 8474c 快得多。
- **通过标记：** `BLINDV9_N12HALF_EXPORT_PASS`，前后两次 `export.sha256` 自检都通过。
- **结果包：** `blindv9_N12half_inputs.tgz`，sha e7c4831e…，下载后核对一致，解压在 `download_7289/extract/`，日志也在 `download_7289/`。
- **N12 导出：**
  - 内容：3 个窗口（54/122/183 态）、4 条 KK 边（L0_L1、L1_L0、L1_L1、L1_L2）、KK 模式（L0 13 个、L1 27 个）、7 条 OPE 边（6 条加上 raw_phi_J_control）。
  - 每个 bin 文件的 sha 都与 meta 一致。窗口能量与 7219 的 raw_spectrum 完全相同。L2 的 independent_min_margin 0.0113 也一并导出。
- **rawtarget：** 6 条边。投影回生产 target 后，与 7219 的边最多相差 3.1e-13，image Gram 最多相差 1.8e-14，都低于 1e-10 的门槛。所有 bin 的 sha 与 meta 一致。
- **N8 冒烟测试：** 对照脚本是 [check_smoke_gauge.py](check_smoke_gauge.py)，结果在 check_smoke_gauge.txt（原路径 `check_smoke_gauge.txt`）。
  - lean v2 和 v1 是两次独立求解，本征向量的符号不同，所以直接逐字节比较会差 2.0。
  - 不计符号后：KK 边相差 ≤1.1e-10，image Gram ≤7.6e-12，KK 模式系数 ≤1.1e-11，模式能量 ≤1.6e-12，OPE 边 ≤1.3e-11，窗口能量 ≤8.5e-14，pseg 完全一致。
  - 脚本里“拟合符号后 coeff diff = 1.0”那一行，是因为符号传播没能覆盖所有态，不代表数据不一致；完整的结论以按元素取绝对值的比较为准。
  - 结论：导出脚本能正确读 lean v2 的检查点。
- **合并库：** N12 已放进 `blind_pd_pipeline/inputs/stageB_half_v9_20261112/`，与解压内容用 `diff -r` 比较完全相同。库里现有 352 个文件，`SHA256SUMS` 的 sha 为 d1ef9c58…。
- **其他核对：** [check_export.py](check_export.py)，结果在 check_export.txt（原路径 `check_export.txt`）。
- **下一步：** 先做零号检查，再正式运行 blind_v9（见上文“运行前后的检查”第 3–5 条）。

## 零号检查（2026-11-12，本地）

- **配置：** [config/blind_v9_zero_check.json](config/blind_v9_zero_check.json)（sha 7fd777c1ee10…）。它在 blind_v9 配置的基础上，把 half 的 `sizes` 和 `rawtarget_sizes` 改回 5–11，输入仍读合并库。
- **环境：** 冻结 venv（`N12_blind_dual_gate_20261025\.venv`，Python 3.10.12），运行 `python -X utf8 -B -m blindpd.formal`。运行前核对了 v0.5.1 的代码清单（43 个文件）和 FROZEN_RULES，都通过。
- **输出：** `runs/zero_check/`，日志 `runs/zero_check.log`，对照脚本 [compare_zero_check.py](compare_zero_check.py)，对照结果 runs/zero_check_compare.txt（原路径 `runs/zero_check_compare.txt`）。
- **结果：通过。**
  - 参考目录共 50 个文件，其中 45 个逐字节相同，包括全部分类、轨迹、OPE 行、gates、harden 的 T1–T7 和 resolve 的 S3/S4。
  - 另外 5 个是 MANIFEST.json、harden/SUMMARY.json、harden_config.json，差别只在 run_id、路径、生成时间和由此带来的哈希：
    - 输入文件都是 1447 个，sha256 的多重集合完全相同，只是相对路径不同；
    - `outputs`、`code`、`inputs` 三项完全相同；
    - 配置只在 run_id、status、window_policy_N12 和 half 的三个路径上不同；
    - harden 的 `outputs` 只有 SUMMARY.json 不同，其中仅 `baseline_run` 路径不同。
  - 运行日志与 gate090_v051.log 只有这一行路径不同。
- **结论：** 合并库在 N5–11 上与 blind_audit_v1 的输入完全等价，可以接着正式运行 blind_v9（half 5–12）。

## blind_v9 正式运行（2026-11-12，本地）

- **配置与环境：** 配置 [config/blind_v9_N12half.json](config/blind_v9_N12half.json)（sha 0475eaac47d5…），half 用 5–12。冻结 venv，blindpd v0.5.1 formal，运行前代码清单和冻结规则都校验通过。不读论文数据，不运行 unblind。
- **输出：** `runs/blind_v9/`（run、harden、resolve），日志 `runs/blind_v9.log`，退出码 0。
- **分析脚本：** [compare_v9_vs_zero.py](compare_v9_vs_zero.py) 和 [summarize_v9.py](summarize_v9.py)。结果文件：
  - runs/v9_vs_zero.txt（原路径 `runs/v9_vs_zero.txt`）、[runs/v9_summary.txt](runs/v9_summary.txt)；
  - runs/v9_rows_check.txt（原路径 `runs/v9_rows_check.txt`）、runs/v9_integer_curve_changes.txt（原路径 `runs/v9_integer_curve_changes.txt`）。

### half_N12 的四项门槛：全部通过

| 门槛 | 结果 |
|---|---|
| kk_regression | 40/40 个生产 KK 模式复现，能量差 ≤4.3e-14，1−重叠 ≤8.9e-16 |
| gauge | 共轭残差 2.6e-14，检查 7296 个元素 |
| parity_vs_integer | 91 个能级与整数扇区同能量的副本配对，0 个宇称不一致 |
| ope_regression | 666/666 行生产 OPE 复现，差 ≤1.0e-16 |

### N12 半整数扇区新增的内容

- **初级算符：** 42 个，L0 14 个、L1 28 个，其中 33 个能对应到整数扇区的物理初级算符。
- **原始能级：** 91 个。
  - L0：primary 9、descendant 13、mixed 2、无家族覆盖的非初级 3、部分家族覆盖的非初级 2、不是 KK 源的 1；
  - L1：primary 14、descendant 23、mixed 7、无家族覆盖的非初级 12、部分家族覆盖的非初级 4、不是 KK 源的 1。
- **跨扇区一致性：** 新增 91 个能级里，66 个与整数副本同类，primary 与 descendant 的冲突仍是 0。
- **OPE 行：** 504 行，其中 156 行有收缩状态，全部是 exact_raw_window。

### 与零号检查（half 5–11）相比

- **N5–11 不受影响：** stageB_primaries、stageB_raw_levels、ope_rows_stageB_exact、cross_sector_classification 四张表去掉 N12 的 half 行后，与零号检查逐行相同。新增的行数分别是 42、91、504、91。
- **轨迹不变：** primary_tracks（162 条）逐字节相同。谱的轨迹来自整数扇区，N12 整数扇区在 v1 里本来就有。
- **harden 和 resolve 的数据不变：** 输出逐字节相同，只有 MANIFEST 和 SUMMARY 的 baseline 路径不同。
- **OPE 曲线：** 707 条中有 102 条改变，全部是 half_exact_blind_vectors（phi 52 条、T 30 条、S 20 条）。整数扇区的曲线按原文逐字节不变。
  - 汇总脚本第一版曾报 67 条整数曲线有变化，那是 pandas 对全 NaN 列推断出的类型不同造成的假象，已改成按原文比较。
  - 81 条曲线的点数从 7 增加到 8；83 条从 partial_main_window 变为 ok，因为主拟合窗口 N6–12 现在完整了。
  - 外推截距的变化中位数是 0.004，最大 0.042。相对于新误差，中位数是 0.19σ，最大 1.47σ，最大的几条都是点数较少（4–5 个）的 35、81 表示通道。
- **φφJ**（`phi` 路线，X=5|L0|P−1|b1，Z=10|L1|P+1|b1，rank 1）：
  - λ_iso 在 N10、N11、N12 分别是 1.071387、1.074769、1.078124，其中 N12 与生产路线的 1.0781239 一致；
  - 外推截距从 1.0958±0.0053（7 点，partial）变为 **1.0981±0.0076（8 点，ok）**，二次截距 1.1205。
- **范围限制：** N12 半整数扇区只有 L0–L1。L≥2 的半整数曲线和轨迹没有 N12 点，仍按 N≤11 拟合。
