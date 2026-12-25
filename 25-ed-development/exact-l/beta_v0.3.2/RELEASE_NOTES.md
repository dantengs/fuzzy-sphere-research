# beta_v0.3.2

固定当前N8验证通过的SO(5)表示投影复用求谱版本。来源beta_v0.3.0工作目录；SOURCE_MANIFEST.json记录1064个源文件与文本证据的来源SHA256。VERSION更新为beta_v0.3.2。未修改原版本；未复制二进制投影、运行环境或压缩部署包。

已验证入口：research/so5_exactl_reduction_20260921/solve_saved.jl、solve_saved_irrep.jl、parallel_saved.py。复用已有投影Hd/Hp，沿用lowest_states，无运行期全空间Casimir分解。N8作业2698/2699证据随文本快照保存。三个表示并行26.190秒，原Exact-L同18态121.997秒，最大能量差4.228e-13；不含历史投影生成成本。

数值payload保留在原远端exactl_so5_irreps_n8_20260921_2142/results/{singlet,vector,tensor}/reduced.jls，原文件不改动。投影复用入口的历史默认条件是N8 L2 C+、g=-0.8904和六态比较，不是完整DQCP生产pipeline的自动替代。

N10范围：尚未发现对应投影及Hd/Hp；当前低成本构造未完成。原完整DQCP流程存在，但仍走旧Exact-L求谱后分类，不能把调用该流程称为SO5投影优化端到端。禁止自动绕过N10稠密分解限制，禁止拿N8基底用于N10。N10初始化预算和表示维数已整理至results/N10_preparation/预计算与提交状态.md。
