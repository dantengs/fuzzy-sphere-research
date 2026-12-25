# 本工作既有扫描数据审计

审计日期：2026-10-23。初始阶段仅列读文件、下载已有小型数值结果和解析结果表；随后按主线程明确指令，对既有 N6 导出小矩阵作本地候选谱后处理。本分支没有提交作业或修改远端文件。ResearchCluster 在当天 21:28（UTC+8）实际可连接，不能把本报告的缺项解释成服务器不可用。

## 可直接交给绘图程序的数据

`existing_zhou_scans_current_normalized.csv` 共 32 条记录，来自真实既有 Zhou 四味 SO(5) 模型数值结果。`N` 是轨道数，`nf=4`，总粒子数 `Ne=2*N`，`g=V/U`。所有维数统一为

`Delta_X = 2*(E_X-E0)/(EJ-E0)`，因此 `Delta_J=2`。

| N | 记录数 | 不同 g 数 | g 范围 | 来源 |
|---|---:|---:|---|---|
| 4 | 13 | 13 | 0.8–1.05 | `remote/zhou_gscan_small/scan-bracket-n4-2858.toml` 与 `scan-fit-n4-2856.toml` |
| 6 | 3 | 3 | 0.9、0.9437、0.98 | `remote/zhou_gscan_small/scan-paper-n6-2856.toml` |
| 10 | 4 | 2 | 0.943651、0.9437 | 本机 `E:\CodeXFiles\fuzzy sphere计算优化\zhou_v0.0.4\cpu_ab_20261005\allocations\job3068_points.json` 中保存的原 point TOML 与 SHA |
| 12 | 12 | 9 | 0.940347714–1.010347714 | `remote/n12_tune_points/*_main.json` 等既有调谐点 |

CSV 保存 `E0,EJ,Estress,current_gap,Delta_stress`，以及 L=0 中 C2=2、5、9、14 的最低候选维数和 C2=0 第一个非真空候选维数，分别标作 `phi,T14,M6,M8,S`。`M6/M8` 只是原文表示的候选对应，不能把低 C2 与相同能量自动当作已经验证的宇称或 primary 身份。N10/N12 同一 g 有不同 solver/revision 的交叉验证记录；绘图时选一个记录，不要重复计权。N4、N12 是原文 N5–10 范围之外的扩展。

原始 low-window 的 `(sA,sB,L)` 块顺序已从代码核对。ground 是 `(0,0,0), C2=0` 最低态，current 是 `(0,1,1), C2=3` 最低态，stress 是 `(0,0,2), C2=0` 最低态。全局基态、PH 宇称、primary 和 descendant 身份并未因此全部获证。历史小扫描的当前代码下载件帮助解释格式，不能单独证明它就是旧作业运行时的全部源码快照。

独立的来源一致性检查：历史 N6 扫描与当前 Tcc N6 宽扫描共有的 `g=.9,.98`，三锚态能量最大差为 `2.85e-14`；本次只比较既有表值，没有求解矩阵。这支持它们的 Hamiltonian 和能量标度一致。

## N6 宽扫描

位置：`E:\CodeXFiles\fuzzy sphere计算事务\N6_wide_tuning_20261023\results\wide_scan.json` 及 `N6_wide_coupling_scan.csv`。

- 模型：Tcc v0.2.7，commit `232da369f399e6ec09574dc5f1a67df1e6352a6a`，`H(g)=A-gB`。
- `wide_scan.json` 记录总计 514 个求值点；公开绘图 CSV 是 283 行（182 宽/诊断采样加 101 近根采样），两者不是同一计数。
- g 范围 0–10。含 stress/current、L0 vector/S/T14 候选及额外 L1 块相关候选差。
- 完整数值验收收据：`E:\CodeXFiles\fuzzy sphere计算事务\N6_wide_tuning_20261023\worker\verify_wide_scan.json`，verdict 为 `PASS_numerical_certificate_for_exported_double_precision_target_model`；12 个矩阵 SHA 与源码树身份通过。
- 这是四个已导出块的 target-C2 数值验证；不把它扩展成全 Hilbert 基态、全 g 的 primary/descendant 或 PH 宇称证明。

补充提取：`n6_extended_candidates.csv` 在原 CSV 的 283 个完全相同 g 加上历史 `.9437`，共 284 行，由 `extend_n6_from_existing_matrices.py` 本地对现存仿射矩阵计算。新增 C2=9/14 L0、vector L2、current C2=3 rank2 等候选；所有 12 个矩阵 SHA 匹配，C2 选择容差为 `1e-7`，每个投影的 A/B/C2 泄漏通过。原 283 点的能量、phi/S/T14/stress 及三个 L1 候选差最大回归误差为 `7.53e-13`。机器 QA 为 `n6_extended_candidates_QA.json`。M6/M8/vector L2/curl-J 候选与冻结 raw spectrum 在唯一参考耦合的数值及最低 C2/L/P 态一致，但不能从该单点推广其他 g 的宇称或后裔身份。`J_L2_candidate_gap` 留空，因为导出 L2 块不存在 C2=3 空间。

## 按原文图表的缺项

| 原图表 | 现有本工作数据与限制 | 仍缺的数据 |
|---|---|---|
| Fig.3a–c | 本次限定范围未找到可接受的实际数值输出 | 同一 V/U 下 N5–10 的 `<m²>` 和 `<phi|m|0>` 扫描，算符规范化及态/真空身份；对应有限尺寸拟合 |
| Fig.5a | N6 宽 stress 候选曲线；N4/N10/N12 的有限调谐点 | 其他 N 的共同耦合宽网格 |
| Fig.5b | N6 完整 C2=3 L1 的 rank2 候选曲线已提取；只在参考 g 与 P− raw 态数值核对 | 全 g 的 PH 宇称及 curl-J descendant 身份证据，其他 N/g 网格 |
| Fig.5c,d | N6 既有矩阵的 vector L1/L2 最低 C2 候选曲线已提取 | vector L1/L2 后裔的独立身份与其他 N/g 覆盖 |
| Fig.6a | N6 宽 S 候选；少量 N4/N10/N12 low-window S 候选 | 其他 N 的完整共同 g 扫描及 S 的 PH/primary 身份 |
| Fig.6b / Table I | 原 Table I 的 g 网格为 0.3、0.7、0.9、1、1.5、3、10；N6 可由已有宽扫描取得。其他 N 的 tuned-g 值不能替代固定-g 序列 | N5、7、8、9、10 在这些相同 g 下的 S/current 能隙；严格覆盖 42 个单元格 |
| Fig.7a,b | N6 宽 phi/T14 候选；N4/N10/N12 窄点 | 共用 g 的多 N 扫描，以及与生产盲身份的逐态绑定 |
| Fig.7c,d | N6 完整 C2=9/14 L0 的候选曲线，以及历史 N4/N6/N10/N12 窄窗口候选点 | 共同多 N/g 网格；M6/M8 的 PH/primary 接受证据 |
| Fig.8 | 调谐点和已有 CPT 场景分析不等价于原图拟合输入 | Fig.7 的相同多 N、多 g primary 数值表，联合 running-coupling/CPT 拟合与窗口敏感性 |
| Fig.9a,b | 本次限定范围未找到 C_V(theta) 实际数值输出 | 各 N 和 g 下 theta 网格、密度算符和 vacuum-to-phi 规范化、反极点值及空间积分；再做其有限尺寸外推 |

状态含义：`unavailable_in_audited_existing_outputs` 只表示在记录的搜索范围中没有找到可复用输出；不代表已经证明所有历史备份都没计算过。`partial_candidates_only` 表示数值存在而物理身份或覆盖尚不足。错误模型/论文数据属于 `not_accepted`。没有任何缺项被填零，也没有借论文数值补齐。

## 拒绝作为替代的数据

1. `E:\CodeXFiles\fuzzy sphere计算优化\o5_locked_tuning_20261005\results`：元数据 `nf=6, Ne=N, U1,h1`，ordinary O(5) vector+scalar 模型；不等同于本任务 `nf=4, Ne=2N, V/U` SO(5) 模型。
2. `E:\CodeXFiles\fuzzy sphere技术学习\remote_results\protected_tuning_a168450`：u1/h1 两参数调谐；没有验证过到目标 V/U Hamiltonian 的转换，不能拼接。
3. `paper_reader`、论文源文件/表格、截图和描点参考：只用于确定面板和目标网格，禁止用其中数值代替本工作结果。
4. 单个低能 OPE、有限个 primary 矩阵元和低能截断谱不能替代完整等时二点函数或 `<m²>`；需要独立的算符/态覆盖证据。

## 搜索与下载收据

本机对以下根的相关文件名、结果格式及 `antipodal/magnetization/structure.factor/C_V/correlation_function/two.point.correl` 内容做了定向搜索：

`E:\CodeXFiles\fuzzy sphere计算优化`；`E:\CodeXFiles\fuzzy sphere计算事务`；`E:\CodeXFiles\fuzzy sphere技术学习`；`E:\CodeXFiles\SO5 DQCP fuzzy sphere`。内容重点限 analysis、remote_results、dqcp_reproduction、optimization 与本工作项目；命中论文引用内容，但未命中可接受关联函数结果。少量故意不可访问的负面测试夹具没有作为数据缺失依据。

远端先列 `/nfs/work/researcher` 一级目录，再在 `Zhou* / zhou* / Tcc*` 的深度三层扫描结果名；对原始 SO5 results、ZhouGScan small、N11Complete、N12Extended、Tcc_XY_Final、blind_pd、zhou_so5_bench、KK backend 的深度四层检查 `2pt/m2/theta/antipod/magnet/correlation/order_parameter` 文件名，无相关结果命中。没有读取大检查点，也没有遍历整个 home/backups。

下载 22 个小型 TOML/JSON/代码与配置文件，每一个都与本次远端 `sha256sum` 匹配。完整逐件路径、大小、SHA 和来源保存在 `data_manifest.json`；远端 checksum 原文保存在 `remote_sha256_20261023.txt`。提取脚本 `extract_existing_scans.py` 可重复运行，只读源数据。

## 序参量单点振幅的追加归一化核对

`phi_normalization_provenance.json` 保存后续限定来源检查。N5–11 的 7 个生产 `ope3.toml` 确有 `phi_normalization`，并与冻结 `SOURCES.tsv` SHA 对应；实际 v0.2.7 生产代码将其定义为 `abs(g0[iphi,ivac])`，其中 `g0` 来自 rank-0 `gamma2_terms`。此调用链已核对到真实生产源码，且源码 SHA 与 2026-10-19 来源回执相同。

实际 sbatch/env/Manifest 指向 FuzzifiED v2.0.1；当前该路径的 `sphere_obs.jl`、`ang_modes.jl`、`couple_decomp.jl` 与本机 vendor 拷贝一致，支持条件公式 `|<phi|Q/N|0>|=sqrt(4*pi)*phi_normalization`。但是旧 OPE3 输出和 edge cache identity 没有保存实际加载 FuzzifiED 内容摘要；尤其 N11 rank0 edge 由较早运行创建并复用。现有证据不能将每个历史生产进程加载的包字节锁定为本次检查版本。因此 `conversion_certified=false`，不以此宣称 Fig.3b 的论文 m 归一化已经认证。7 个原始 `Gamma2_00` 归一化、随 N 调 g 的振幅仍是可用的本工作数据。追加下载 9 个源文件/配置/脚本，SHA 收据单列在 `phi_normalization_provenance/remote_sha256.txt`，没有重算矩阵元。
