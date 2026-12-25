# 谱、KK、条件性家族与响应修正回执

状态：代码修正及正式输入处理前的 synthetic 门禁已完成。正式全量处理、97 曲线闭环、工作簿及解压复算由根流程执行；本子任务没有运行正式数据流水线、SSH 或任何集群动作，也没有改旧结果。

修改范围严格为：`code/spectrum.py`、`code/kk_classification.py`、`code/kk_candidate_fits.py`、`code/descendant_responses.py`、`code/family_diagnostics.py`、`tests/test_spectrum_corrections.py` 及本文件。共享 `fit_policy.py`、runner、OPE 符号代码均由各自负责人维护。

## 原文存在与 P/D 身份分开

通用入口 `paper_evidence_fields()` 保存 `generic_paper_exists`、`original_paper_id`、`original_paper_rep_printed`、`original_paper_PD`、`paper_transfer_authorized` 及匹配依据。兼容列 `paper_id/paper_PD` 仍只保存允许转移的信息；原文 printed91 因表示歧义继续禁止标签转移，但其原文 id、printed91 和原文 P 不会消失。

`_paper_matches()` 现在保存所有有当前 N10 rank 映射的原文行，不再只把获准转移的行放进存在性索引。`kk_classification.category()` 先检验独立存在性与转移许可，再使用允许转移的 P/D。未提供独立库存状态时返回 `original_paper_existence_unverified`，不能从空 paper_id 推断原文不存在。

完整正式结果应重现既有独立审计的更正：默认全 N 支持旧“19条新/空白候选”拆成 **7 原文空白 + 11 真原文外 + 1 原文存在/身份未决**。真正前两类共 18 条，其中 C₂15 L1− rank1 仍是表示歧义。此处为待根流水线验收的已冻结参考，不以 fixture 数量代替正式计数。

所有状态级表显式保存 `PD_label`（P、D 或 `unknown`）、`PD_certification_status`、`CFT_PD_certified`、`CFT_primary_certified`、`CFT_descendant_certified`、`conformal_family_identity_certified`。四个认证布尔量在本流程均为 False。P/D 原文空白仍为 unknown；大 K 或不通过候选门不改判 D。原文 P/D 转移仍只是 N10 原文标签与跨 N rank 假设，`identity_supported` 不等于 CFT 认证。

响应表对 X/Z、家族表对 parent/child 加相同字段前缀，分别保留两端原文证据。未精确连接的 KK 源仍为未知身份，不因投影模式号获得物理名称。

## 命名、宇称与家族范围

`canonical_operator_name` 始终是 raw `(rep,L,P,rank)` 的 operator_key。`parity_aware_name()` 的 scalar 别名同样按这四项索引：`S_minus_raw_rank1` 为 C₂0、L0、P−、raw rank1；`S_even_raw_rank3` 指 C₂0、L0、P+、raw rank3。两者仅描述 raw 能量序，**不赋予 CFT prime 身份**。尤其 raw even rank3 可是 ∂²S，不能与混合 KK rank3 的 S′ 候选强行等同。leading S 别名不变；KK legacy prime 如保留，须另列 `alias_scope=KKcandidate`。KK mode 只保留为缓存/矩阵索引，不用于宣称同一物理态。`core_spectrum.csv` 可新增这两个明确 raw/宇称范围的别名行；旧 anchor 仍只有 identity、J、stress。

没有修改项目导出 P 的后裔规则。独立复核见 [PARITY_CONVENTION_NOTE.txt](PARITY_CONVENTION_NOTE.txt)：生产定义含真空符号 `P_phys=PH_segment*PH_vacuum*(-1)^L`，原论文 Table VI 的 φ、S、T 普通 L1 后裔保持 reported P。不能再附加笛卡尔点反演的 `(-1)^level`。条件家族表继续同 P 选择，并明确记录普通导数分支的条件假设；epsilon 分支及完整生成元家族身份仍未认证。

本实现过程中一度提出通用导数宇称翻转，随后在正式处理前按独立源锚撤回。最终 synthetic 回归包含相同 P 与相反 P 两个候选，明确验证选择项目约定的相同 P 分支。

## 拟合及误差分列

raw spectrum Δ 与 projected KK mode Δ 继续分别拟合、分别输出；任何 projected fit 都不替换 raw spectrum fit。`sigma_Delta=alpha*sigmaE` 只表示有限 N 模式的能量展宽，不并入 SE、模型差或 err_main，也不是置信区间。

三类拟合共用根流程的 `fit_policy.extrapolate_policy()`：candidate/family 经 `extrapolate_delta()` 记录 `error_unit=Delta`；descendant response 使用 `normalized_response_3j` 单位。主拟合、二次与 sqrt 模型使用完全相同的实际主 Ns；N5 全尺寸变体另列为 `all_sizes_*`，不会混入 model_diff。模型差为同主窗二次/sqrt 截距对主线性截距的差，和主误差分列。

谱表保留原有全部模型/窗口 envelope，同时增加共享政策字段 `same_main_*`、`model_diff`、`quadratic_model_shift`、`sqrt_model_shift`、`SE/sys_window/err_main` 及定义。原 `Delta_infinity/intercept_SE` 等字段继续保留，并在处理时核对共享主截距与原谱拟合一致。route_diff 对这些独立谱/模式/条件间距拟合为空值，`route_diff_status=not_applicable`；缺失误差保留 NaN/空值，不填 0。

KK 默认参数仍为阈值 .25、权重 .9、四个保存阈值 .05/.1/.25/.5；提供配置入口并校验请求阈值确已保存。没有更改保存 Q、生成元、K² 或 raw 数据。`sigmaE_gate_physical` 旧 summary 键保留兼容，但另有 `sigmaE_gate_raw_energy` 及显式标记说明旧别名实际使用原始能量单位。

## 测试回执

执行环境（显式选择）：Python 3.12.14，NumPy 2.3.5，pandas 3.0.1；没有安装/修改依赖。

```powershell
$env:PYTHONDONTWRITEBYTECODE='1'
& 'C:\Users\researcher\.cache\codex-runtimes\codex-primary-runtime\dependencies\python\python.exe' 'E:\CodeXFiles\fuzzy sphere计算优化\analysis\Nle10_corrected_release_20261019\tests\test_spectrum_corrections.py'
```

结果：**20/20 PASS，0 failures，0 errors；5 个修改模块 compile PASS。** 所有测试只使用 synthetic 值和自动清理的测试临时目录，不读取正式谱/KK 输入。

覆盖：printed91 原文存在但表示歧义禁止转移、printed Δ 不符禁止转移、空白 P/D unknown、缺库存状态不得叫原文外、伪造 CFT=True 不能覆盖未认证、pandas 行类型、raw 奇/偶 scalar 宇称命名且不含 prime 声明、大 K 不判 D、不完整目标不通过、mixed σ 单位、负展宽/无效定标拒绝、配置门槛及能量/C₂冻结容差、N5 离群点不进入同主 Ns 模型差、缺失误差不填零、项目 P 约定，以及两个小型端到端 synthetic 链：spectrum→KK→candidate fits，和同 P/反 P 条件家族选择。

根流程正式验收仍需确认 corrected inventory 数量、413 候选展宽分列、完整 97 条历史受影响曲线去向、full-Q 符号重算、所有用户视图原文列及显式认证状态、工作簿和解压复算一致。本回执不把这些尚待根执行的检查提前标为通过。
