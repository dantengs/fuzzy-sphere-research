# N12 输入包与盲分析来源审计

审计日期：2026-10-25。结论：**输入与代码完整性通过，无此范围内的执行阻断**。本次未运行分类、未使用开发结果代替正式双门槛运行；没有 SSH、集群写入或作业提交。

## 校验结果

| 项目 | 结果 |
|---|---:|
| 包顶层 SHA256SUMS | 141/141 匹配 |
| 内层输入 SHA256SUMS | 63/63 匹配 |
| live v0.3.5 CODE_MANIFEST | 46/46 匹配 |
| 开发运行 MANIFEST 的代码 | 20/20 匹配 live 与 release manifest |
| 开发运行 MANIFEST 的全部依赖 | 1444/1444 本地存在，SHA 全匹配 |
| N12 包→pipeline staged KK 文件 | 30/30 逐 byte 哈希一致 |
| N12 包→pipeline staged OPE 文件 | 17/17 逐 byte 哈希一致 |
| N12 包→pipeline staged physics 文件 | 15/15 逐 byte 哈希一致 |
| KK / OPE 二进制内部 SHA 及形状 | 29 / 13 条边全部通过 |

目录实际共143个文件：顶层清单的141项、清单自己，以及未被顶层清单列入的`02_blind_inputs/SHA256SUMS`。后者只是递归校验元文件，其63项已独立核验；未发现漏列的物理数据文件。

`unblind.py`仅作字节哈希；没有阅读或执行它的源码，也没有读取或执行解盲数据。

## N12 身份与边界

- N=12，g=1.0092383457693275；E0=14.249922893434432，alpha=0.6363114904077907。
- KK来源是`N12_shadow_20261024`：原3888保存块与kkext target窗口组成shadow run。导出器为`export_kk v0.3.5`，12个source blocks、29条边。
- OPE来源是`fullQ_20261024/N12`：13条边、758行；full-Q source capture验收为全部保留，无尾部丢弃，PH projection未应用。记录的producer为Tcc0.2.7，base commit232da369。
- parity收据记录producer0.2.4；保留其真实版本，不因盲分析v0.3.5而重贴版本。该收据的N、g、shadow来源一致。fullQ绑定的是389行KK模式宇称表`parity_kk.csv`的SHA；blind读取的是840行raw窗口宇称表`parity.csv`。两者是不同表，不能直接互比SHA；包内均保留，与各自集群记录及staged副本一致。
- 包内KK meta对应run manifest的hash、OPE meta对应run manifest/export verification的hash，以及CSV/`parity_kk.csv`引用均相符。详细检查值见JSON。

分析只覆盖三个整数source扇区`(0,0)/(0,1)/(0,2)`的L0–3；不代表全SO(5)扇区或完整Hilbert空间。N12没有half输入，StageB half仍仅N5–11。配置中生产`half=true`不等于本盲分析具备half12。

不能笼统说完全没有任何L4数据：`s0_s1_L3_to_L4`和`s0_s2_L3_to_L4`存在，L4在此只作target守护。缺少的是`s0_s0_L3_to_L4`，因此(0,0)L3没有完整KK primary守护；原始有限source窗口有效也不能补足这条边。

开发版0.9结果中，(0,0)L3的Delta≤6.25范围有35个raw levels，17个descendant、18个`unclassifiable_unguarded`，0个primary。这18只是已保存开发结果的计数。两套新门槛必须重新计数，不能将缺失信息改成0或补造primary。

## 独立双门槛运行的路径与环境要求

开发MANIFEST使用Python3.14.6/numpy2.4.6/pandas3.1.0；包README声明的原冻结环境为3.10.12/2.2.6/2.3.3。开发结果只作审计参照；正式0.9/0.85应保存各自新配置、新结果目录和实际环境。此次子任务未测试运行环境，不将完整性通过等同于分类计算验收。

`blindpd/run.py`将配置文件路径的上两层目录作为base，再拼接所有relative inputs。新源码快照或配置若移到输出根，必须保留该base布局或将输入路径改成原本地输入的绝对路径。当前原pipeline base下1444个依赖已全部核验可用；它们不是一个自包含N12包，仍需要已存在的N5–11/StageB/归一化依赖。

不读取旧dev分类来填正式结果；仅改变预定的0.9/0.85分类权重门槛，其余输入、源码及参数应按主流程冻结并记录变更。

## 路径与校验记录

- 输入包：`E:/CodeXFiles/fuzzy sphere计算优化/analysis/N12_Lle3_preliminary_20261025`
- live pipeline：`E:/CodeXFiles/fuzzy sphere计算优化/analysis/blind_pd_pipeline`
- 审计明细：`E:/CodeXFiles/fuzzy sphere计算事务/N12_blind_dual_gate_20261025/package_audit.json`

JSON逐项保留141项包文件、63项内层文件、46项代码、20项开发code及1444项依赖的绝对路径和SHA；也保留N12 staged逐文件对照、边二进制尺寸和来源身份。
