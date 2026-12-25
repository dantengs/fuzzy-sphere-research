# 欢迎讨论与贡献 · Contributing

欢迎用中文或英文联系 [@dantengs](https://github.com/dantengs)。[提出问题或建议](https://github.com/dantengs/fuzzy-sphere-research/issues/new)时，一条具体的复现差异、一处推导疑问或一个更简单的算例就很有价值。也欢迎直接[提交 Pull Request](https://github.com/dantengs/fuzzy-sphere-research/compare)。

## 报告复现差异

请尽可能提供提交号、相对路径、运行命令、软件版本、最小输入、预期和实际结果。能确定误差最先出现在哪一步就更好。

- 比较能谱时，说明模型和粒子数、轨道数、对称性扇区、哈密顿量与能标约定。请区分物理能量和带罚项的求解器能量。
- 比较张量网络时，附键维、截断阈值、整扫次数、目标态、残差或其他收敛证据。
- 比较随机采样时，给出种子或随机流规则、投影长度、时间步、热化、独立链数、分箱与误差估计。保留失败样本及排除理由。
- 比较速度时，说明硬件和并行配置，保持物理目标和精度要求相同。附上预处理与迭代各自的计时范围。

## 提交改动

1. 历史阶段用于复查。修改科学语义时，建议新增清楚命名的分支目录、示例或勘误，说明原路径和新旧差异。修正文献、链接和描述可以直接提交。
2. 尽量提供一个小测试或可手算的极限。涉及原始文件索引时，保留历史校验值并注明公开副本的变化。新增第三方代码应附作者、版本、链接、许可及本地改动。
3. 不要提交真实登录信息、私有路径、未授权论文附件、私下通信、原始大文件或尚未揭盲的答案。敏感安全问题请通过 [GitHub 私密报告入口](https://github.com/dantengs/fuzzy-sphere-research/security/advisories/new)联系维护者，不要在公开 Issue 中粘贴敏感内容。

`tools/catalog.py` 从两份来源清单更新文档目录。维护者生成完整发布快照时，在干净工作区确认拟收录内容、暂存文件，运行 `python -B tools/catalog.py --sums` 更新校验表，暂存 `SHA256SUMS` 后再运行 `python -B tools/archive.py verify`。校验通过只说明文件对应，不替代物理和统计复核。

## English

Questions, failed replications, small examples and corrections are welcome. Include the commit, path, model, sector, normalization and the smallest input that reproduces the issue. For numerical work, explain the error estimate or convergence test. For performance claims, compare at matched accuracy. Keep historical baselines traceable and credit all upstream sources. Please omit credentials, private data and unreleased blinded answers. For sensitive issues, use [private reporting](https://github.com/dantengs/fuzzy-sphere-research/security/advisories/new).
