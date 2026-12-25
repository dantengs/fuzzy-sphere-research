# 归档范围与恢复方法

[方法目录](README.md) · [时间索引](TIMELINE.md) · [论文与许可证](ACKNOWLEDGMENTS.md)

## 公开版包含什么

[完整校验表](SHA256SUMS)覆盖所有发布文件，校验表自身除外。克隆仓库可取得完整公开树。`restore` 命令只重建特定部署目录，不能替代整库检出。Windows 可用 `git -c core.longpaths=true clone https://github.com/dantengs/fuzzy-sphere-research.git`。

01–22 按方法和时间排列。23–27 补充 DMRG 工作树、MC 设计、ED 开发记录、谱学和已发表 MC 数据再分析，来自不同日期。两个批次均保留部分未完成、已否决和被修正的尝试。历史开发决策、调度说明和交接指令用于理解当时的工作。实际执行时请依据自己的环境与授权。

- [新增来源](index/supplement.csv)记录 7,209 份文件。`study`、`projects`、`analysis`、`worktrees`、`archives` 是来源前缀，分别标识本地研究项目、独立模拟项目、分析副本、工作树和压缩包成员。路径省略机器和账号信息。生成的导航、索引和库级工具由 Git 与完整校验表记录。
- [文档目录](index/documents.csv)汇总两个批次的文档和文本资料。按路径计，同一内容在多个版本中可重复。依据目录和名称给出模型范围，混合分支请再读具体文件。
- [ED 别名表](25-ed-development/paths.csv)将 11,367 个位置指向留存副本。[DMRG 快照](23-dmrg-development/snapshots.tsv)用[差异表](23-dmrg-development/changes.tsv)复用相同内容。`python -B 23-dmrg-development/restore.py` 列出可恢复的快照并检查路径、文件数量和引用。`python -B 23-dmrg-development/restore.py branches/spin5-j ../spin5-j` 恢复一个分支到新目录。
- `original_sha256_if_adapted` 非空表示源文件与公开副本有差异，例如账户与路径替换、换行规范化、参考文献订正或链接重定向。`sha256` 始终对应公开副本。源文件名包含的旧平台简称可能保留，以便模块导入。相同文件名不能证明内容相同。
- 旧说明中标有“原路径”或“原附件”的资料可能在别的历史阶段、旧环境或未收录的外部数据中。当年的冻结清单和嵌入脚本中的哈希只用于溯源，不能靠覆盖旧哈希重建当时的独立性。需要数据时可先查[公开的 VST 混合数据仓库](https://github.com/dantengs/dqcp-vst-mixing-data)，逐项核对版本与规范。

## 如何定位源文件

第一批快照以 2026 年 12 月 21–22 日的大规模 MC 开发记录为主线，向前追溯 Ising、手征 Ising、SO(5) DQCP、原有模糊球 ED 和相关张量网络工作。保留可定位的代码、构建脚本、阶段计划、轻量配置、独立参考、测试、分析工具、部分原始说明及许可。未将仅讨论过的设想写成实现。

| 索引 | 适合回答的问题 |
|---|---|
| [stages.csv](index/stages.csv) | 每种方法有哪些阶段，首先读哪个文件？ |
| [worktrees.csv](index/worktrees.csv) | 35 棵 Ising 工作树的 MC 或 ED 分支归到了哪里？ |
| [git.csv](index/git.csv) | 对应的 Git 分支、标签、提交及提交时间是什么？ |
| [files.csv](index/files.csv) | 文件来自哪个项目、原始路径或包成员，字节数与 SHA-256 校验值是什么？ |
| [deployments.csv](index/deployments.csv) | 历史部署的相对路径应恢复到哪个文件？哈希对应当前公开字节。 |

时间按北京时间排列。阶段起点、部署包时间和 Git 提交时间可能不同。仅有日期的目录按日归档，时间不足以判定版本的继承关系。日期取自原有记录或文件时间，不回填 Git 提交。多个历史目录可能含同一版本的依赖或沿用同名入口。同一文件可出现在多个快照中。

来源前缀 `DQCP_PQMC` 指原研究工作区，`dqcp-so3-mc` 指此前独立工作树，`fuzzy-sphere-study`、`fuzzy-sphere-optimization`、`fuzzy-sphere-GPU` 分别是技术学习、计算优化和 GPU 项目。`fuzzysphere-dqcp` 指固定提交的公开版，`ResearchCluster` 指实验部署副本。

- `git` 表示从提交取出的文件，`snapshot` 指历史部署树，`package` 指归档包中的成员。原工作区的 Git 元数据没有打包。
- `worktree`、`file` 包含未提交改动。`revision_or_base` 对这些文件只标识基础提交，最终内容以文件校验值为准。未明确绑定提交的文件留空。
- `git-delta` 是其他快照中未保留的独有源码版本。`git-blob` 是独立找回的原始文件对象，含三个早期制表脚本。二者均可能需要同一时期的其它模块。
- `deployment` 是从实验目录额外找回的版本。其他部署文件按相同内容映射到已有源文件。恢复目录中的名称与方法目录可以不同。

## 核验与恢复

在仓库根目录运行。工具先检查完整校验表，再核对 12,391 份第一批源文件、7,209 份新增文件、187 个早期阶段入口、文档索引、ED 路径表和 1,456 条部署映射。完整校验表不登记检出后额外创建的本地文件。

```sh
python tools/archive.py verify
python tools/archive.py list
python tools/archive.py restore ../so5-source so5_n5_match_20261221 so5_n5_angle_20261222
python tools/archive.py restore ../full-source all
```

恢复命令只向新目录复制已收录的源文件和选定配置，不联网、不构建、不提交计算。每个副本写出后重新校验。恢复保留原相对路径，不恢复 Unix 权限、外部程序、原始辅助场、随机链、二进制库、完整环境、日志、结果表或检查点。历史集群脚本中存在绝对路径、特定的节点与环境假设。执行前应另行核对路径、解释器、编译选项、输入和调度规则，原始脚本也可能触发提交或覆盖输出。

## 跨阶段依赖与已知限制

1. **Ising。** 两味的 G/K 分支、随机级数与转移矩阵分开保存。G 是重叠矩阵，K 是哈密顿量插入矩阵。四味与单锥 GNY 分别有自己的模型和 ED。历史 `ops` 脚本可能引用 [C++ 工具链准备脚本](07-ising-series/20261221-1116-standalone/coordination/ops/use_cc_v3.sh)。独立参考曾使用 Julia 1.11.7 与 FuzzifiED 2.0.1。部分对照使用 CPython 3.9.25、NumPy 2.0.2 和 SciPy 1.13.1。
2. **SO(5)。** 角距离重放依赖上一轮的 `core/backend`、`scalar_pairs/v1`、`p03`、`p03run`、`p05/mc`、`routeE` 等路径。A 至 F 对应交换子、成对重建、原始矩阵、矩估计、变分锚点与时间滤波。部署名 `sameven` 对应本地 `singlet_even`。使用上面的双项目恢复示例可查看依赖。原 [parents.sha256](15-so5-angle/20261222-1008-replica/reference/parents.sha256) 还绑定外部二进制和数据，完整复现实验需要另行取得。八轨道任务保留参考和启动阶段，不能据此推断已完成 MC 验收。
3. **ED。** 解算器与上游依赖分别保留。Zhou 的若干并行分支以独有文件形式保存。Tcc 公开版有独立的[安装和模块说明](21-ed-tcc/20261112-152324-public/README.md)。早期 ED 和后来的代码可能使用不同量子数、规范、模型和环境。部分历史文档指向原目录、旧分支或未收录结果，请用本库索引定位。
4. **配置模板。** DMRG 的 [N12_ab_cluster.toml](16-dmrg/20261023-v0.2.0/configs/N12_ab_cluster.toml) 中 `GSTAR12` 是占位符。Tcc 多个版本的 `coverage_template.toml` 含 `__N__` 等占位符。按原工作流替换后才能交给标准 TOML 解析器。旧 [compare_tcc.py](16-dmrg/20261023-v0.2.0/scripts/compare_tcc.py) 使用 ED 基态和流能隙参与定标。
5. **初次归档时的两处处理。** Colab 笔记本内嵌包移除一张 ED 对照表，保留全部 36 份 Python 源码并[单独展开](01-so5-pqmc/20261212-production/notebooks/source/)。依赖该表的单元需自行提供输入。另在 N=11 的打包回执脚本里删去一个内网地址，保留集群别名。原文件校验值见 `original_sha256_if_adapted`，未修改原项目。

公开版校验了来源、恢复和部分小体系结果，见[实际核验记录](VALIDATION.md)。本库含历史参考值和已揭盲记录。如需开展新盲测，请独立准备没有接触参考答案的工作环境，事先固定输入、分析方法、统计判据和失败处理。
