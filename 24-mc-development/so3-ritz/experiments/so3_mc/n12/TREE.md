# N=12 代码与文件树

本页列出路径、版本和用途，不含物理数据。[方法与约定](../../../../../04-so3-ritz/20261215-ising/experiments/so3_mc/n12/README.md) · [复核记录](REVIEW.md) · [物理审查](PHYSICS.md)

固定分支 `codex/fuzzy-sphere-so3-mc`。本次计算与交付代码的固定提交为 `d9ec43136db87cdd13aa94f5b361a78b5f5e09b5`。各个生产作业使用各自提交的只读源码快照。直接求谱采样提交 `dab5105`，辅助场采样提交 `eed52a3`。下方的 `{…}` 表示同一目录中共用文件名前缀的多个文件。

## 从哪里开始

- 只想得到当前试探空间能量时，先看 [first/protocol.md](../../../../../04-so3-ritz/20261215-ising/experiments/so3_mc/n12/first/protocol.md)、[first_sum.py](../../../../../04-so3-ritz/20261215-ising/experiments/so3_mc/n12/first/first_sum.py) 和 [first_verify.py](../../../../../04-so3-ritz/20261215-ising/experiments/so3_mc/n12/first/first_verify.py)。主程序枚举有贡献的左行，保留所有相容右行。独立复核不导入主程序。两份程序冻结在 `b49efaf`，启动 N=12 前只强化了工作流的验证条件。
- 看原 MC 直接求谱时，先读 [状态和通道定义](../../../../../04-so3-ritz/20261215-ising/experiments/so3_mc/plan.md)、[算符](../../../../../04-so3-ritz/20261215-ising/experiments/so3_mc/states.py)、[算法](direct.md)、参数 (`direct.json`)和[计算入口](../../../../../04-so3-ritz/20261215-ising/experiments/so3_mc/n12/direct.py)。主程序入口为 `run`，由作业调度器提供隔离目录，不应直接启动。两次抽样分别经过 [独立复核](../../../../../04-so3-ritz/20261215-ising/experiments/so3_mc/n12/direct_verify.py)和[合并检查](../../../../../04-so3-ritz/20261215-ising/experiments/so3_mc/n12/direct_join.py)。
- 辅助场是另一条验证路线，见[算法说明](af.md)和[计算入口](../../../../../04-so3-ritz/20261215-ising/experiments/so3_mc/n12/af.py)。直接求谱作业不读取辅助场测量，也不依赖旧的精确对角化数据。
- 只核验归档时，在独立工作树根目录执行 `python -I -B experiments/so3_mc/n12/audit_campaign.py`。该命令核对来源、作业和整份密文，不访问集群、不展示物理结果。另执行 `python -I -B experiments/so3_mc/n12/first/offline.py all` 检查确定性路线。两者分别需要本机 21、4 个阶段的运行备份。

## Git 中的代码、配置和非物理证据

```text
dqcp_standalone/
├── AGENTS.md                             盲法约定
├── reference/dqcp_v2/
│   ├── model.py  propagator.py           辅助场的模型和传播
│   └── ed.py  operators.py               旧批次与控制专用
└── experiments/so3_mc/
    ├── plan.{md,json}  states.py         态、算符和约定
    ├── fields.py  blind.py               辅助场与认证封存
    ├── scale/                            旧批次基础设施
    └── n12/
        ├── README.md  PHYSICS.md  REVIEW.md  TREE.md
        ├── first/                        确定性对照，与原 MC 隔离
        │   ├── protocol.md  first_sum.py  first_verify.py
        │   ├── bundle.py  proof.py  offline.py
        │   ├── records/                  两批求和及两批复核回执
        │   ├── proofs/                   small.json  large.json
        │   ├── reader.py  check_table.py  test_table.py
        │   └── table_evidence.json  reader_record.json
        ├── direct.{md,json,py}           直接求谱
        ├── direct_verify.{md,py}         重放与独立统计
        ├── direct_join.{md,py}           两次抽样的完整比较
        ├── af.{md,json,py}               短时辅助场
        ├── af_verify.{md,py}  af_join.py
        ├── control.{md,py}  check_control.py
        ├── sector_independent.{md,py}  boundary_independent.py
        ├── direct_control.py  check_direct_control.py
        ├── direct_fixture.py  check_fixture.py
        ├── join_fixture.py  check_join_fixture.py
        ├── prior.py  prior_attest.py     旧批次隔离复核
        ├── canary.py  test_binding.py  binding_evidence.json
        ├── dispatch.py  bundle.py  engine.py  batch.sh
        ├── stages/                       21 份运行输入与资源规则
        ├── records/                      21 份实际作业记录
        ├── attest.py  control_proofs.json
        ├── extra_receipts.{py,json}
        ├── inventory.{py,json}  resources.{py,json}
        ├── proof_chain.{py,json}  campaign_check.{py,json}
        ├── terminal_guard.py  terminal_check.{py,json}
        ├── offline_check.py  audit_campaign.py  local_audit.json
        ├── layout_fixture.py  production_fixture.py  test_presentation.py
        ├── presentation.json  presentation_evidence{,2,3}.json
        ├── render.py  display_{af,direct,checks}.py
        ├── verify_display.py  verify_supplement.py  accept.py
        └── delivery.py  publication.json  delivery_record.json
```

上层仅列相关路径。所有 `n12` 下的合成测试、控制、审查、打包和发布脚本都与科学入口分开。两套求解器均排除 `ed.py` 和 `operators.py`。构建器为快照提供单独的 `native.py` 兼容入口。各快照实际包含的文件以各阶段的 manifest 为准。

### 阶段名对照

`stages/<阶段>.json` 固定要运行什么。`records/<阶段>.json` 保存对应提交、散列和 Slurm 回执。同一名称也用于本机归档和集群路径。

| 阶段 | 用途 |
|---|---|
| probe1、probe2 | 封存与篡改拒绝测试 |
| controls1、controls_review1、controls_independent1 | 旋转、量子数、边界和单步验证 |
| controls_direct1、controls_direct_review1、controls_direct2、controls_direct_review2 | 小尺寸矩与算符控制 |
| controls_fixture1、controls_fixture_review1、controls_join1、controls_join_review1 | 统计与合并的人工反例 |
| prior1、prior_attest1 | 历史批次独立复核 |
| af1、af_review1、af_join1 | 辅助场实算、重放、联合检验 |
| direct1、direct_review1、direct_join1 | 直接求谱实算、重放、联合检验 |

确定性子目录 first/records (`records`) 的 4 份回执为 first_small1、first_small_review1、first_large1 和 first_large_review1。它们对应 N=3、4 的两组测试和 N=12 的两组正式运行。任务清单定义在 [first/bundle.py](../../../../../04-so3-ritz/20261215-ising/experiments/so3_mc/n12/first/bundle.py)。两个批次合计 25 个阶段、71 个 Slurm 作业。

## 本机保留但不进 Git 的内容

```text
scratch/so3_first/
├── <阶段>/                                对照专用的输入、归档、回执
└── reader/n12_first1/
    ├── comparison.md  comparison.csv      对照表与原始精度数据
    ├── sources.json                        对照来源摘要
    └── n12_comparison.zip                  对照表与原 MC 整份报告

scratch/so3_n12/
├── <阶段>/
│   ├── input.tar  manifest.json  source.json
│   ├── ids.json  pins.json  receipts.json  status.json  tested.json
│   └── sealed.tar                        加密结果及回执，无密钥
├── figure_synthetic*/                    排版测试，仅人工数据
├── audit_pdf/                            独立的 PDF 验收环境
└── delivery/n12_final1/                   只供读者查看
    ├── index.html  signals.pdf  n12_signals.zip
    ├── variational.png  overview.png  amplitudes.png
    ├── variational.csv  residuals.csv  screens.csv
    ├── slopes.csv  amplitudes.csv  signals.json
    └── checksums.json  provenance.json
```

## 集群上的原始证据

- 原 MC 与控制作业在 `/scratch/researcher/dqcp_so3_n12_20261213.Kvq9VNAm`。
- 确定性求和与独立复核在 `/scratch/researcher/dqcp_so3_n12_first_20261213.1NUsTUJl`。

下图只列可追溯运行的关键位置。密钥留在集群，未复制到本机。真实试算的原始数组、统计、工作进程日志和运行环境保存在认证加密包内。

```text
<专用目录>/<阶段>/
├── manifest.json  submitted.ids  tested.json
├── objects/                              本次作业使用的源码对象
└── scratch/so3_blind/<任务标签>/
    ├── freeze.json  receipt.json
    ├── STARTED  VERIFIED
    └── sealed.bin
```

集群仍是解密所需材料的保存位置。仅靠本机的 sealed.tar 无法解密原始记录。后续盲算不要把历史对话、图表、信号目录和密文解包内容加入研发上下文。图表和 CSV 仅是用户交付副本，不能替代原始证据。

<details>
<summary>展开 n12 内的全部 132 个 Git 文件</summary>

其中有 52 个 Python 文件、1 个作业脚本、12 个 Markdown 文档和 67 份 JSON 配置或回执。这份清单不包含被忽略的运行数据。若要复查，执行 `git ls-files experiments/so3_mc/n12/`。

```text
n12/
├── first/
│   ├── proofs/
│   │   ├── large.json
│   │   └── small.json
│   ├── records/
│   │   ├── first_large_review1.json
│   │   ├── first_large1.json
│   │   ├── first_small_review1.json
│   │   └── first_small1.json
│   ├── bundle.py
│   ├── check_table.py
│   ├── first_sum.py
│   ├── first_verify.py
│   ├── offline.py
│   ├── proof.py
│   ├── protocol.md
│   ├── reader_record.json
│   ├── reader.py
│   ├── table_evidence.json
│   └── test_table.py
├── records/
│   ├── af_join1.json
│   ├── af_review1.json
│   ├── af1.json
│   ├── controls_direct_review1.json
│   ├── controls_direct_review2.json
│   ├── controls_direct1.json
│   ├── controls_direct2.json
│   ├── controls_fixture_review1.json
│   ├── controls_fixture1.json
│   ├── controls_independent1.json
│   ├── controls_join_review1.json
│   ├── controls_join1.json
│   ├── controls_review1.json
│   ├── controls1.json
│   ├── direct_join1.json
│   ├── direct_review1.json
│   ├── direct1.json
│   ├── prior_attest1.json
│   ├── prior1.json
│   ├── probe1.json
│   └── probe2.json
├── stages/
│   ├── af_join1.json
│   ├── af_review1.json
│   ├── af1.json
│   ├── controls_direct_review1.json
│   ├── controls_direct_review2.json
│   ├── controls_direct1.json
│   ├── controls_direct2.json
│   ├── controls_fixture_review1.json
│   ├── controls_fixture1.json
│   ├── controls_independent1.json
│   ├── controls_join_review1.json
│   ├── controls_join1.json
│   ├── controls_review1.json
│   ├── controls1.json
│   ├── direct_join1.json
│   ├── direct_review1.json
│   ├── direct1.json
│   ├── prior_attest1.json
│   ├── prior1.json
│   ├── probe1.json
│   └── probe2.json
├── accept.py
├── af_join.py
├── af_verify.md
├── af_verify.py
├── af.json
├── af.md
├── af.py
├── attest.py
├── audit_campaign.py
├── batch.sh
├── binding_evidence.json
├── boundary_independent.py
├── bundle.py
├── campaign_check.json
├── campaign_check.py
├── canary.py
├── check_control.py
├── check_direct_control.py
├── check_fixture.py
├── check_join_fixture.py
├── control_proofs.json
├── control.md
├── control.py
├── delivery_record.json
├── delivery.py
├── direct_control.py
├── direct_fixture.py
├── direct_join.md
├── direct_join.py
├── direct_verify.md
├── direct_verify.py
├── direct.json
├── direct.md
├── direct.py
├── dispatch.py
├── display_af.py
├── display_checks.py
├── display_direct.py
├── engine.py
├── extra_receipts.json
├── extra_receipts.py
├── inventory.json
├── inventory.py
├── join_fixture.py
├── layout_fixture.py
├── local_audit.json
├── offline_check.py
├── PHYSICS.md
├── presentation_evidence.json
├── presentation_evidence2.json
├── presentation_evidence3.json
├── presentation.json
├── prior_attest.py
├── prior.py
├── production_fixture.py
├── proof_chain.json
├── proof_chain.py
├── publication.json
├── README.md
├── render.py
├── resources.json
├── resources.py
├── REVIEW.md
├── sector_independent.md
├── sector_independent.py
├── terminal_check.json
├── terminal_check.py
├── terminal_guard.py
├── test_binding.py
├── test_presentation.py
├── TREE.md
├── verify_display.py
└── verify_supplement.py
```
</details>
