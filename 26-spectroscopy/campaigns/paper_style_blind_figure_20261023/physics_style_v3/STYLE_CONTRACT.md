# 物理论文风格：恢复用户认可的叙事与图例

本次图的目标仍是以冻结盲分析态身份展示近似共形家族及有限尺寸偏差；不因版式调整重跑分析或重新选态。用户明确偏好原来的按 N 设置颜色和点形、小图例、谱与家族为主的叙事。该偏好优先于通用 Nature 技能的视觉默认建议。

主图：φ、J、内部 T 三个家族横排，横轴 ℓ，纵轴 Δ；N=5–10 使用原先的六色和六种点形，J 的实空心表示宇称，灰色短线为父态 N=10 的 Δ+n。弱归属仍用同色叉号。图例采用两列紧凑排布；无大标题、口号、报告式页脚或热图。

辅助图：同样三列、同样尺寸编码，展示一级后裔 ε 对 1/N。偏差图先承担验证作用，不取代谱图的物理叙事。连接线只引导视线。J 的两种宇称保持原有实空心区分。

Python / matplotlib，主图与辅助图均为 178×64 mm 的暂定双栏尺寸；正式投向某一期刊后再核对其当前栏宽、文章类型与提交阶段。采用衬线/数学字体、封闭细边框、内向主次刻度、可编辑矢量文件。在完整画布上核对所有点、文字与图例位置，并按最终尺寸渲染检查。

统计与识别边界继承首版：数据为有限 N 数值谱，无统计误差条；120 条记录对应 18 个父态与 102 个后裔；辅助图复用 24 个一级后裔。展示缺项不等于断言态不存在；原分析是程序性盲分析。

技能检索结果：本地已有 nature-figure 通用科研制图技能，官方 curated 可安装列表未见 PRL/PRX/JHEP 专用技能。另查到 K-Dense-AI 的 scientific-visualization（第三方通用 skill）以及 SciencePlots（Matplotlib 样式库，不是 skill）。本次没有安装额外技能或包，也不将这些资源称为期刊官方模板。

核对来源：

- https://github.com/K-Dense-AI/scientific-agent-skills/blob/main/skills/scientific-visualization/SKILL.md
- https://github.com/garrettj403/SciencePlots
- https://journals.aps.org/authors
- https://jhep.sissa.it/jhep/help/JHEP/TeXclass/DOCS/JHEP-author-manual.pdf
