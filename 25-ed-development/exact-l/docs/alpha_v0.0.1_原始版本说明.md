# alpha_v0.0.1 原始版本

已将讨论中 Kimi 前、完成 N8 exact-L 与 KK 链路的代码固定为本地原始基线。

| 项目 | 固定值 |
|---|---|
| 发布版本／Git 标签 | `alpha_v0.0.1`（annotated tag） |
| 原始提交 | `c2c0c8cc03129e1f00e83d6240d18a4d8fcee59c` |
| Git tree | `972e92d4706da980cb3aa63cd3239fc28b1436bd` |
| 来源仓库 | `X:/research/fuzzy-sphere-physics-core-kimi` |
| 来源分支 | `codex/fuzzy-sphere-physics-core` |
| 独立代码仓库 | `X:/research/fuzzy sphere计算优化/alpha_v0.0.1` |
| 当前开发分支 | `codex/alpha-v0.0.1`，初始与标签指向同一提交 |

这是完整 Git 克隆，包含该提交可达的历史和所有跟踪文件；不是此前审计用的部分源码摘录。通过本地传输创建独立对象库，不依赖源仓库的对象硬链接。原仓库与其他工作树没有切换分支或修改。

## 后续修改约定

在独立仓库的开发分支上修改和提交；`alpha_v0.0.1` 标签始终作为原始对照，不移动、不覆盖。后续新版本使用新标签。本次没有合入内存修复，也没有更改模型、算符、容差、包版本字段或已保存结果。

`alpha_v0.0.1` 是本项目基线的发布标识；原有 `Project.toml` 等文件逐字保留，以保证标签与历史提交完全一致。文件夹不会自动禁止编辑，基线由标签、提交哈希及独立备份共同标识。

## 备份与校验

- 完整历史备份：`review/memory_inventory_20260920/alpha_v0.0.1.bundle`。
- 校验清单：`review/memory_inventory_20260920/alpha_v0.0.1_manifest.json`，包含 bundle SHA256、tag object 和来源。
- 已确认：开发分支 HEAD 与标签解引用均为上述提交；工作区干净；`git bundle verify` 与 `git fsck --full` 通过。

备份包含独立恢复所需的完整历史，无前置对象要求。本次只冻结既有版本，没有重新运行物理求谱或声称历史版本不存在已发现的内存问题。审计台账位于本仓库外层 `docs/DQCP全链路内存审计台账_20260920.md`，不混入原始基线。
