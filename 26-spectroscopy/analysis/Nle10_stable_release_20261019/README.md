# N5–10 共有谱、P/D 依据与 OPE 外推

本包以 N5–10 已验收的谱、真实宇称、完整 KK 源态三点矩阵和 N5–10 半整数投影结果为输入。数据快照日期为 2026-10-19；不依赖仍在运行的 N11、N12 作业。原始本征向量不在包内，也不需要它们重做本地外推。

## v2：完整 KK primary 证据

v2纠正了先前“没有新primary”的过窄表述：原版纯能量态链接和已发表P/D标签不是完整KK分类。现在额外导出并读取每个原始态在低K子空间的权重、主导投影模式、K²和能量混合，单列`kk_candidates`。不改写原论文P/D，也不把“未通过纯态链接/外推稳定门槛”解释为没有primary支持。

例如原论文未标P的35prime标量（L0,P+）在N5–10和四个阈值下K²=0、权重1、能量混合0；14 L2+、35 L2−、81 L2+三个原表空白项也有跨尺寸/阈值稳定的主导低K支持，投影态保留非零sigmaDelta。它们属于有限保存能窗的KK-primary识别/候选，不是严格CFT算符身份的数学证明。

更新时需同步`inputs.kk_diagnostics`目录。`code/export_kk_diagnostics.jl`只从小投影缓存读取完整Q诊断，不加载大本征向量。参数为生产根目录、导出根目录、尺寸CSV列表。物理谱、KK主导态、纯态严格链接、谱外推稳定性和已发表P/D分别保存，不能互相代替。

`inputs/provenance`保存本次现场版本核验：Tcc_v0.0.1生产分支v0.2.7，提交232da369；30个源文件与Git对象逐字节一致，96个整理包输入与当前生产结果SHA一致，N5–10的30个生产阶段均记录为同一v0.2.7提交。9885个投影模式的能量、sigmaE和K²与整理包完全相同。

进一步检查467个KK边身份记录，全部标为Tcc0.2.7，其生成元源码SHA与当前Git版本一致，未发现旧生成元缓存混入。

## 使用

在解压目录运行：

```powershell
.\run.ps1 -Out .\results\my_updated_run
```

脚本读取 `config.json`，依次进行谱/身份核对、OPE 归一化与外推、后代谱态响应、独立算术校验、Excel 导出和 ZIP 打包。输出目录必须是新的空目录，以保留旧结果。

如果只需要科学数据表和 ZIP，不需要 Excel：

```powershell
.\run.ps1 -Out .\results\my_updated_run -NoWorkbook
```

Python 3.11+ 及 numpy、pandas 为数值依赖；脚本优先寻找已安装的 Codex Python，也可直接用普通 Python 执行：

```text
python run_analysis.py --config config.json --out results/my_updated_run
```

Excel 使用 Node.js 和 `@oai/artifact-tool`；由 `code/build_workbook.mjs` 从科学计算的 JSON 视图构建，仅呈现静态结果，不另行实现一套拟合公式。没有该环境时使用 `-NoWorkbook`，数值分析与打包仍可完整运行。

## 更新输入后复用

最直接的方法是把 `config.json` 的 `inputs` 各项改为新一版相应表格的目录，再运行同一命令。必须保留相应的验收 JSON、元数据与归一化/CG 来源，原始矩阵文件的 SHA 会被重新核对；输入错配会失败退出。

也可用 `code/prepare_inputs.py --destination 新快照目录 --release 原基础数据目录 --supplement 新补算结果快照 --paper 论文身份清单目录 --cg 已审计CG目录` 冻结一份小表格快照。旧快照不会被不同内容覆盖。

后代响应需要 `cached_raw_targets/N*/raw_targets.csv` 和导出清单。`code/export_cached_raw_targets.jl` 可从已完成的小矩阵缓存重新导出；它只读取重叠矩阵和小投影元数据，不加载本征向量，不进行算符作用，不提交集群任务。参数依次为：完整Q结果根目录、每N配置目录、导出目录、尺寸CSV列表。更新谱或源态投影后，应重新导出这些响应，不能沿用旧 SHA。

## 数据表的含义

- `results/current/spectrum/stable.csv`：所有 N5–10 共有、全模型/窗口包络宽度≤0.1、且身份有依据的谱。真空、J和调耦合stress锚点单列，不计独立稳定结果。
- `stable_numerical.csv`：数值上通过相同标准、但可没有P/D身份依据的完整集合。
- `linear_window_stable.csv`：只对线性窗口使用同样宽度阈值；二次和sqrt模型敏感性仍列出，不能把它与全模型保守集合混同。
- `catalog.csv`、`common_tracks.csv`：保留所有可比较候选轨迹，包括S、t等模型敏感的核心态。`raw_state_catalog.csv`逐条保留原始态来源和残差。
- `ope/spectrum_linked_common_N5_10.csv`：三个算符均有身份依据、共有且满足全模型谱稳定性的严格OPE子集。
- `ope/linear_window_stable_linked_common_N5_10.csv`：相应的线性窗口稳定子集，模型敏感性单列。
- `ope/normalized_named_core.csv`：命名核心通道汇总，包含未通过上述严格稳定标准的通道；应查看状态与模型漂移。`routes.csv`保存每条插入路线，`per_N_rows.csv`保存每个原始矩阵元与所有归一化诊断。
- `ope/half_projected_local_routes.csv`：新的半整数KK态保留独立命名空间，不用最近能量自动贴到旧整数目录。
- `descendant_responses/`：已计算缓存到原始谱态的圆柱响应、逐N数据和拟合，特别列出有论文D标注的共同后代态。它们**不是独立的 primary 三点 OPE 系数**。没有应用只对primary有效的简单Bose自旋禁戒规则。
- `verification.json`：用独立中心化回归公式核对拟合和误差，并重放归一化规则。它不是共形族身份的数学证明。
- `kk_candidates/new_primary_cross_N.csv`：新增KK候选的逐N证据与阈值敏感性；`projected_fits/new_projected_primary_fits.csv`为它们的投影能量外推，独立于原始谱能量拟合。`stable_spectrum_with_KK_evidence.csv`补充原版稳定表未汇总的混合投影primary支持。
- `family_diagnostics/conditional_family_spacing.csv`：按固定表示、宇称和谱序选取有发表D标注的条目，对φ/S/t父态假设直接拟合逐N配对差 `Δchild−Δparent−level`。这是条件测试，不强行认定父态，也不改变P/D标注。数值稳定并不保证假设族间隔自洽；例如φ的二阶标量后代假设给出约+0.316的外推残差，应保留为模型/身份复核问题。

## 共同约定

主拟合为 N6–10 的 `a+b/N`，参考窗口为 N5–9、N7–10，每次至少4点。主误差为 `hypot(截距SE,参考线性窗口截距最大偏移)`。二次 `a+b/N+c/N²`、`a+b/sqrt(N)` 以及其他窗口漂移单列；模型/窗口包络不是统计置信区间。

“共有”指相同C₂、L、真实宇称和谱序的保存态交集。跨N身份是明确记录的跟踪假设，不宣称不同Hilbert空间的态已经由波函数连接证明。N10的论文P/D标注必须先通过当前谱序和打印能量核对；论文空白不补写。小K²不独立认证primary。C₂不能唯一确定表示时保持歧义，不强行给出91维等标签。`35p`和`35prime`是同一表示的两种文件拼写，严格连接使用`raw_track_id`。

OPE使用时空canonical-I约定；同时给出SO(5) `lambda_3j`、`lambda_iso`及适用时的trace约定。误差随约定一致缩放。S使用PH偶投影并扣除真空恒等项；原始两个部分保留。不同插入路线的差单列，不并入主误差。没有CG、多重度未拆分、身份未确定或外推出现负的模长截距时，不生成可报告物理系数；诊断数值仍保留。

表中`T`表示SO(5)的14维标量，`stress`表示时空应力张量。`channel`按规范A/B/C方向展示，与canonical-isometric列的输出方向一致；实际测量方向另存`measured_channel`，插入算符保存在`route`。

所有CSV中的空白和严格零有不同含义。矩阵元行数、谱副本数、插入路线数都不等于独立CFT OPE系数数量。包内 SHA 清单用于复核来源；更新数据后必须重新运行脚本，工作簿不会自行刷新。
