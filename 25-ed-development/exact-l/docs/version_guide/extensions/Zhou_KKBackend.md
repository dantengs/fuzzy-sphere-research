# Zhou_KKBackend：独立 KK 投影后端

将冻结谱接入降算符标定、目标谱、K²分类与Q投影，后端身份独立于源谱版本。

## 版本身份

- 标识：`Zhou_KKBackend`。
- 选取引用：`refs/heads/codex/zhou-kk-backend`。
- 完整提交：`49ff5e1ea9bdeeef6f67528d83b76e2b83f33030`。
- 快照提交时间：`2026-09-24T03:10:16+08:00`。
- 提交说明：Complete N10 KK lowering analysis with certified L3 windows。

日期是所选 Git 快照的提交时间，不自动等于首版上线时间。分支可继续移动；复现时使用完整提交或已核对的标签。

## 主要改动与工作方式

- 构造各角动量邻接方向并使用约化CG权重，L2降算符需要L3靶。
- 保存target覆盖、K²、Q与能量混合，保留不完整通道状态。

## 验证与实际收益

- 49ff5e1记录N10完成经L3窗口保护的KK降低分析。
- N11的冻结739源态和后续全42边结果由后续独立profile计算，不能由本分支名推断。

本次撰写文档核对 Git 源码、提交差异和已有证据，没有重新运行这个历史版本。历史回归、真实生产验收和实验测量的范围分别按以上说明理解。

## 使用与适用范围

适合复现该阶段的实现和定位后续改动。运行前固定 Julia/依赖、N、g、基底、块与窗口，使用独立输出。不能直接把历史 Slurm 脚本投向旧生产目录。

## 已知限制

- K²低阈值是有限能窗候选筛选，不是primary认证。
- 旧验证器存在硬编码N10配置，不能原样用于N11。

## 来源

- `49ff5e1ea9bdeeef6f67528d83b76e2b83f33030:Zhou_v0.0.1/kk_backend/README.md`
- `49ff5e1ea9bdeeef6f67528d83b76e2b83f33030:Zhou_v0.0.1/patches/README.md`
- `49ff5e1ea9bdeeef6f67528d83b76e2b83f33030:Zhou_v0.0.1/review/n11_n12_dimensions/README.md`
- `49ff5e1ea9bdeeef6f67528d83b76e2b83f33030:Zhou_v0.0.1/README.md`

可用 `git show <完整提交>:<路径>` 读取相应版本的源文件；不能把当前同名目录当作历史标签的源码。

[共同物理与验收约定](../PHYSICS_AND_VALIDATION.md) · [版本总索引](../README.md)
