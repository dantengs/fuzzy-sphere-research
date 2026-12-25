# Ising 6 全序号盲测

本页和[预注册方案](plan.md)不含物理结果。实际放行以 [独立精度复核版本](precision/plan.md) 为准。首批原始审计失败保留，不允许使用首版入口解封。**盲态禁止读取** tables/、图、结果报告、历史数据、运行目录、日志和旧会话。新研究按仓库 AGENTS.md 自查初始上下文、自动注入及记忆摘要。已知相关数值、趋势或反推提示者不能自行恢复盲态。

## 结构与核验

- Git 对象 d1bf703a8b38ac22123d2c5de73ac0fa74100849 的 ising5 提供 local.cpp、moments.py、reference.py、check.py、audit_stats.py、score.py。冻结时核对工作副本，按角色白名单分别复制至隔离快照。
- 新版 sample.py 从同一次 G、K 对角化保留 A、B 两档七个扇区全部根，合并解、两复本和 256 份删块解配对保存。参考 reference_check.py 先封闭 ED 文件，再用物理算符和占据基独立重建试探空间确定性和 S。
- 双锁后 all_check.py 重放算符和抽样，verify_all.py 独立重建完整谱和联合协方差，all_score.py 按方案评分。KK 诊断独立于原谱的定义。
- 仓库根下的 `python -I -B experiments/so3_deep/ising6/test_synthetic.py` 使用合成对角输入，含四种篡改的拒绝测试。真实数据的审核在计算节点完成。
- precision/campaign.py 管理只读快照、编译、提交和回执锁，precision/runner.py 在计算节点执行及封存。依次 freeze、pair、collect pair、audit、collect audit，每步传入唯一运行标识与外部锁摘要。同种子仅能重放。precision/attest.py 用固定 Git 提交和三份外部摘要确认依赖、密文、回执及调度终态，独立复核通过并获准后方可 release 加 --decisions-locked。publish.py 只在放行后汇总五个尺寸的公开表，缺失时禁止合并。

## 公开表说明

CSV 用 UTF-8。空项表示未覆盖、缺少对照、恒等式免检或诊断不适用。能量以方案 H 的单位计，Δ 无量纲。

**levels.csv** 按 N、depth（A/B）、ell、X、rank（从 1 起）列七个扇区每个 ED 序号，multiplicity 是完整重数，width 是保留宽度。covered 表示该档可算。ED_near、S_near、MC_near 为与任一同扇区已知相邻根近简并。resolved 表示三表可用邻根均无上述歧义。末根可能没有 MC 上邻，同序号不保证同一物理态。valid_scale 检查正间隙、正标尺和标尺信噪比。

E、g、D 分别为原始能量、减 0⁺ 最低根的间隙、除以 h 的有效维数。h 取 1⁻ 最低根减 0⁻ 最低根。下列后缀也适用于 scales.csv 中的 h。

| 后缀 | 说明 |
|---|---|
| mc / s / ed | 合并 MC、试探空间确定性求和、完整扇区精确对角化 |
| se / w / bias | 删块标准误、近似同时半宽、删块偏差估计 |
| rep1 / rep2 / wrep | 两个独立随机流的估计与二者差的半宽 |
| scale | 验收尺度 R，E 用 ED 的 2⁺ 首根间隙，g、D、h 用相应 ED 绝对值 |
| sampling / truncation / error | MC−S、S−ED、MC−ED，均有符号 |
| mc_BA / s_BA / w_BA | 共同序号 B−A 档差与其配对半宽 |
| sample / precision / bias_ok / replica | 抽样相符、半宽、偏差、复本一致性 |
| space / stable / paired | 空间误差、确定性档差、MC 与 S 档差相符 |
| match / strict | 总偏差绝对值加半宽在 5% R 内、单坐标所有适用判据通过 |

无前缀 match 要求该根全部适用 E、g、D 总误差通过，strict 另要求完整判据、h 和尺度有效。真空只考 E。shift 为真空原始误差，gap_term 与 unit_term 为间隙误差用 ED 单位折算及统一标尺贡献，两者和为 D_error。对应 _se 考虑共同抽样，二者仍相关。scales.csv 的 invalid_solutions 数的是合并、分种和删块中至少一个非真空间隙或 h 非正的解数。

- coverage.csv 包括全部 (ℓ,X) 重数及缺失数，selected 表示属于七扇区。每个旋转多重态只计一次。groups.csv 的 available 只限七扇区，含逐 N 和合并、逐档、逐扇区和 rank 分组，3+ 为第三根及以上。*_tested、*_shared 为非恒等式和共同档的适用数，判据列为通过数。*_high / *_low 为有符号总差超出 ±w 的数量。mean、mae、maxabs 为均值、平均绝对值、最大绝对值，scaled 除以 R。按可算根等权描述，不作独立样本推断。
- diagnostics.csv 列同定义的 47 项坐标，顺序和名称见固定 moments.NAMES。Dp 为 KK 二态窗口的最低投影模式维数，shift 在此表为 Dp−Dt，P1/P2 为两原根的投影权重，F1/F2 为 ε 二级像权重。diagnostic_flags.csv 的 failed_of_259 为每档合并、分种和删块失败次数。无模式、缺像、校准失败或阈值跳变时须结合标志阅读，零占位及其误差不得解读为物理测量。unique_calibrated 只检查模式唯一、校准唯一及伙伴，未涵盖窗口、覆盖或分类等额外条件。
- resources.csv 中 wall、cpu 和 *_s 为秒，*_rss_kb 为 Linux 峰值常驻内存 KiB。mc_wall 含预热、两内核、逐行核对及推断，mc_cached_estimate 是扣去无缓存计时的估算。ED 和 S 共用进程，ED 时间含构造算符，S 的 RSS 为累计峰值。m0/m1 为全空间行数，draws 与 unique 为总抽签数与实际抽中不同行数。max_ratio 是审计中记录归一化比值的最大值。
- jobs.csv 列调度号、节点、排队、资源请求、实际分配和耗时，queue_s 和 elapsed_hms 的调度精度为秒。回执 wall_s 含角色快照处理与封存，self_kib 与 child_kib 为父进程和子进程各自峰值，不可简单相加。调度元数据来自本轮标识目录下的逐任务 scontrol 快照。

## 数值精度修订

本轮只使用一次 MC 抽样。公开表中的谱是在原始双精度 G、K 块上用 113 位有效二进制精度累计及对角化、转回双精度形成所有删块统计。另以 50 位十进制精度独立重建全部根、派生量和协方差。循环 Jacobi 与 Cholesky 两条实现分开。原 47 项一阶矩诊断保持双精度，低根与标尺通过相同误差约定的交叉检验。审计精度指原始块生成之后的数值步骤，不能消除原始块的舍入。

- precision.csv 中 archived_failure 记录旧算法复现的审核失败。producer_checker、producer_new、checker_new 是各组旧两端、旧求解端与新解、旧审核端与新解的偏差估计差值除以 2e−7(1+|右侧估计|) 的最大绝对比。new_ratio 是该尺寸新的双实现全部统计量在同一标准下的最大比，center_maxabs 是初版与修订版估计量在合并和分种中心的最大绝对差，后两项在该尺寸三行重复。
- jobs.csv 中 attempt 为 original 时记录抽样、ED 及首批审核，loader 记录高精度程序缺库的失败及同批参考转封，precision 记录最终精度重算、参考转封与独立审核。转封只重包装原参考产物，真实 ED 和 S 的耗时见 resources.csv。refine_s、refine_cpu 为修订求解端另耗的墙时和 CPU 秒，independent_s 为独立 50 位复核的墙时。
