# Ising 有限虚时间辅助场 G/K 原型代码树

两个工作树从共同基线 `c07d8cabd6a35b7a2ba690488727dd95cbb08ba2` 分出。原生产工作树 `dqcp_standalone` 保持在原分支，未合并新原型。

```text
DQCP_PQMC/
├─ AGENTS.md                              后续新计算默认节点约定
├─ COMPUTE_DEFAULTS.md                     epyc9755 默认值与冻结运行例外
├─ dqcp_standalone/                        原生产工作树
├─ .worktrees/
│  ├─ ising-af-gk/                         codex/ising-af-gk
│  │  └─ experiments/ising_af_gk/
│  │     ├─ PLAN.md                        预注册模型、抽样、验收与失败规则
│  │     ├─ REFERENCE.md                   两端共同的数学与输出约定
│  │     ├─ model.py                       模型常量、单粒子通道与试探列
│  │     ├─ sampler.py                     独立左右辅助场历史与有限时间传播
│  │     ├─ estimator.py                   重叠 G 和原哈密顿量插入 K
│  │     ├─ spectrum.py                    广义本征问题及联合统计分析
│  │     ├─ workflow.py                    冻结网格、随机流、逐块保存
│  │     ├─ transport.py                   密封读写与依赖预检
│  │     ├─ supervisor.py                  私密子进程、作业身份和资源回执
│  │     ├─ evidence.py                    认证、缺失记录与完整网格恢复
│  │     ├─ audit.py                       全根清单、独立对照和整体验收
│  │     └─ test_synthetic.py              非物理数据的失败路径回归
│  └─ ising-af-gk-ed/                      codex/ising-af-gk-ed
│     └─ experiments/ising_af_gk_reference/
│        ├─ reference.py                  独立多体 ED 与有限时间参考矩阵
│        ├─ sealed.py                     私密运行、分阶段失败快照
│        ├─ test_sealed.py                合成异常与密封接口测试
│        ├─ README.md                     ED 独立约定与运行说明
│        └─ SHA256SUMS                    ED 文件摘要
└─ .coordination/ising-af-gk-20261220/
   ├─ COORDINATION.md                     隔离边界与过程记录
   ├─ sign-review.md                      独立符号问题检查
   ├─ implementation-*.md                修订前后独立代码复核
   ├─ runtime-inventory.json              固定解释器与库来源
   ├─ REPORT.md                           中文汇总、结论及全部资料入口
   ├─ released/                           独立发布的完整结果与 CSV/JSON
   ├─ locked-evidence/                     密文归档与本地备份校验
   ├─ custody_tools/
   │  ├─ capture_lock.py                   终态记录与不透明产物锁定
   │  └─ README.md                         实时/归档调度记录及摘要约定
   ├─ custodian_tools/
   │  ├─ launch.py                         核验来源后单次调用冻结审计
   │  ├─ export_private.py                 独立核准后的无损导出
   │  └─ audit.sbatch                      同节点私密审计作业
   └─ deployment_tools/
      ├─ freeze_bundle.py                 按固定提交与白名单导出
      ├─ prepare_remote.py                新目录、独立密钥与 Slurm 脚本
      ├─ node_preflight.py                计算节点非物理预检
      ├─ test_deployment_tools.py         打包与部署合成测试
      ├─ freeze-spec.example.json         部署清单模板
      └─ README.md                        操作接口与隔离限制
```

正式执行使用提交导出的独立平铺快照，不直接从可修改工作树运行。MC 快照不含 ED 实现；ED 快照不含 MC 求谱器；审计快照在两端锁定后单独使用。具体被审核并执行的提交、文件摘要、作业号及结果以最终冻结清单和测试报告为准。

本轮实际版本：MC `1f211a6aad347f185139c47fbc4b975ece8b99f1`，ED `7d2aec4ec5b12ee0922cb7548e6af9d299587bce`。冻结审计结论 `INCONCLUSIVE`，详见 `REPORT.md`；没有为改变结论而修改这两个已测试版本。
