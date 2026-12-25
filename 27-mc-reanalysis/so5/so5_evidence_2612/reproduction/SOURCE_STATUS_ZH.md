# 论文源码与复现可行性核查

核查日期：2026-12-19。

结论：论文使用的通用ALF框架源码公开，HMC模块确实存在；尚未找到与arXiv:2612.27410对应的fuzzy-sphere Sp(N)模型、加速传播实现、生产参数和测量分析程序。不能把编译通用ALF成功称为复现这篇论文。

## 已固定的公开源码

- 官方ALF：https://github.com/ALF-QMC/ALF 。此次master提交224d0aa180e31ec8852c684845406e8182c46d0a。完整源码在alf_master/，原始归档alf_master.tar.gz。
- 作者Hofmann分支库：https://github.com/johanneshofmann87/ALF 。此次master提交a3f55dc9f069a6ff6dd54a01df2f03bcdef2729d。
- 第一作者pyALF：https://github.com/lidiastocker/pyALF 。这是Python运行与分析接口，不等于这篇论文的专用模型实现。
- 公开通用HMC代码：官方Prog/Langevin_HMC_mod.F90，含全局HMC、leapfrog、力和接受/拒绝更新。

官方master全文检索fuzzy、sphere、Sp(N)、WIGXJPF及相关标记无匹配。Prog/Hamiltonians.list只列出Kondo、Hubbard、Hubbard_Plain_Vanilla、tV、LRC、Z2_Matter、Spin_Peierls，没有目标模型。

用本地bare partial clones扫描了官方119个、作者102个公开分支的全部文件路径，fuzzy|sphere|wigxjpf|sp[_-]?n|spinor没有匹配。该检查是文件路径扫描，不是所有历史分支的逐行语义审计，不能排除模型使用了不明显的名字或保存在未公开仓库中。记录见official_alf_all_branch_trees.json和author_alf_all_branch_trees.json；可用scan_public_trees.py复现。作者侧补充检查见author_branch_audit.md（若存在）。

另查明ALF有独立外部模型库：https://git.physik.uni-wuerzburg.de/ALF/hamiltonians 。已完整下载到external_hamiltonians/，固定提交d34c7cb637a057c396162a2ef79635c9a99f44df（2026-09-23）。公开仅main分支、无tag；58个文件的全文检索未找到目标模型。其7个模型为AFM_N_S、Extended_Hubbard、Hubbard_Canonical、Kit_Heis、Kondo_Impurities、Nematic_Dirac、QSH_t-lambda。GitLab主仓HTML登录跳转不代表全部GitLab公开接口不可用；该外部库可公开获取，已经实际检查。

## 直接复现仍缺什么

1. 目标模型模块：最低Landau能级的角动量矩阵、密度和配对项、辅助场分解及半填充约定。
2. 论文所用的单指数加速传播、三点Gauss-Legendre力求积，以及自动调整轨迹参数的具体代码/提交。通用HMC存在不等于已确认这些改动公开。
3. 测量与分析：S_A(l)、实空间关联函数、Q_7/8,3/8等比值、分箱/重采样和误差传播脚本。
4. 生产参数与版本：确切ALF提交和补丁、beta与时间格点取整方式、热化与测量次数、随机流、分箱长度和运行输入。

论文给出了SO(5)的beta_T=5sqrt(Norb)、Delta tau=0.1和每10片稳定化等部分参数，但这不足以替代上述可执行实现和统计配置。arXiv源码包是论文TeX与图，不是模拟程序。

## 已准备的首轮复现目标

pilot_publication_targets.csv保存Norb=7、13以及theta=pi/4、7pi/16、15pi/32的六个Q_7/8,3/8目标。数值来自上一轮已交叉验证的作者矢量图，仅为发表图汇总量，不能当成原始MC样本。没有运行新模拟。

取得专用模块后，建议在集群计算节点按以下顺序推进：

1. 小轨道数下核对Hamiltonian、辅助场分解、力和有限温度观测量，可用独立小规模精确计算交叉验证。
2. 用独立随机流复现六个N=7/13目标，保存分箱、自相关和实际参数，不按接近目标值调整物理约定。
3. 分别提高beta_T/R、减小Delta tau，检验此前识别的两个系统误差；不要只复现中心值。
4. 再推进N=25、49及临界附近更密耦合，依据实测自相关和资源成本决定是否扩展到97、193。不可在未测成本前承诺最大尺寸复现时间。

目前的阻塞是论文专用实现及配置，而非通用ALF框架是否可获得。未提交集群作业，也未联系作者。独立重写论文算法是另一条可行路线，但需单独进行模型、算法和误差验证，不能标成作者源码复现。

## 后续：独立实现已生成（2026-12-19）

根据用户后续要求，已在 `independent_impl/` 独立实现模型、有限温度 HMC、测量与续算参考程序，并通过小系统模型、力、观测量及虚时间收敛核验。入口与边界见 `independent_impl/README_ZH.md`。这不改变“未找到作者专用源码”的检索结论；当前参考实现尚未接入 ALF 生产后端，也未完成发表 Q 数据的 MC 复现。
