import json, pathlib, subprocess
root=pathlib.Path.cwd();out=root/'docs/version_guide'
cat=json.loads((out/'catalog.json').read_text(encoding='utf-8'))['records']
sections=[('tcc','Tcc 全部编号版本'),('zhou','Zhou 主线'),('history','zw 历史归档'),('experimental','相邻实验/优化分支'),('extensions','独立后端与验收分支')]
lines=['# Tcc 与 Zhou/DQCP 版本介绍总索引','',
       '共整理 **32 份独立介绍**，覆盖 Tcc 初始阶段及全部16个 v0.1.x 标签、Zhou v0.0.1–v0.0.5、三份 zw 归档和相邻优化/后端分支。编写日期：2026-10-12。范围按本次请求确认；不含 O5、alpha、beta、独立 Ising 等其他系列。','',
       '每篇说明版本用途、算法与接口改动、验证/性能证据、适用范围、已知限制和源码身份。版本介绍根据Git快照与已有数值回执撰写；本次没有重跑所有历史版本，也没有移动标签或修改物理源码。','',
       '当前 Tcc 开发分支名仍是 `Tcc_v0.0.1`，实际已推进到 **`Tcc_v0.1.15`**，标签提交 `6e2f75ef925f948d89c66496611316958bf7da47`。Zhou严格源谱冻结标签为 **`Zhou_v0.0.3-freeze`**，提交 `541543104f00677adcaebbd1adfd61806df92130`。`zw_v0.0.x` 是历史归档命名，不能与 Zhou 主线编号混为同一演进序列。','',
       '## 阅读入口','',
       '- [共同物理、覆盖和验收约定](PHYSICS_AND_VALIDATION.md)。',
       '- [选择版本与当前接口示例](QUICKSTART.md)。',
       '- [实测性能、收益与限制](PERFORMANCE_EVIDENCE.md)。',
       '- [其他 DQCP 工作分支的用途与快照](RELATED_BRANCHES.md)。','',
       '## 主线关系','',
       'zw归档记录早期sparse/ARPACK复现。Zhou主线从上游SO3lver基准和初始DQCP接入，经过ownership/worker修正，到v0.0.3纠正Casimir并冻结源谱，再到v0.0.4/5调优与作用优化。Tcc在接受的Zhou v0.0.5物理内核及N11调度工作基础上，发展统一段算符库和v0.1.x流程。KK/OPE后端、PH和若干实验有独立身份，不是编号升高就自动合并。','']
for group,title in sections:
    lines += ['## '+title,'','| 版本/分支 | 介绍 | 快照/身份 |','|---|---|---|']
    for r in cat:
        if r['group']!=group:continue
        sha=r['metadata'].get('commit');stamp='`'+sha[:7]+'`' if sha else '历史部署 SHA；Git unknown'
        lines += [f"| [{r['name']}]({r['path']}) | {r['title']} | {stamp} |"]
    lines += ['']
lines += ['## 版本选择与当前边界','',
          '复现原始保存谱使用匹配的冻结基底和source；复现3270严格N11分析使用其独立profile与producer；开发统一流程可选v0.1.15并配合完整外部验收。PH、分列matvec、fast Simplify等实验不自动作为生产默认。','',
          'v0.1.15已固定不代表所有优化完成。当前对话已经确认3376的五项低N回归/扩展测试通过，并启动N11的720→739态追加；完整高N结果以最终source/target/矩阵对照门禁为准。本索引不是实时作业状态页。','',
          '## 来源与维护','',
          '各介绍中的Git引用、完整SHA、提交日期、关键源码路径及Tcc相邻版本改动清单保存在 [catalog.json](catalog.json)。历史源码可通过 `git show <SHA>:<path>` 阅读；各历史归档仍以原VERSION.json/SHA256SUMS为准。','',
          '后续补版本介绍时新增页面及总索引，明确新标签/分支/部署关系。新增测量要写出N、g、块、状态窗口、机器、线程、计时与内存分母，并保留失败与未知项。不要覆盖旧版代码或把新证据追溯写成旧版当时已通过。','']
(out/'README.md').write_text('\n'.join(lines),encoding='utf-8')

topics={
 'codex/zhou-g-scan':'固定N的耦合扫描、缓存点及跨计划复用',
 'codex/zhou-l3':'L3谱/目标窗计算；用于保护L2下降通道',
 'codex/zhou-kk-pilot-audit':'KK试算的独立证据/数组复核',
 'codex/n11-complete-kk-ope':'完整保存源窗的N11 KK、身份和高阶φφ工作流',
 'codex/n11-phase-memory':'分阶段驻留/内存策略研究',
 'codex/n11-phi-ope':'N11 φ插入的OPE工作',
 'codex/n11-singlet-insertion':'N11 singlet插入，与Γ插入区别处理',
 'codex/n11-tensor-ope':'N11内部张量插入工作',
 'codex/n10-ope-all-channels':'N10指定插入/通道的OPE连接',
 'codex/n10-singlet-insertion':'N10 singlet插入',
 'codex/n12-resource-preflight':'N12资源与空间预检，不能当作完整求谱',
 'codex/n12-original-capacity-audit':'原实现大空间资源容量审查',
 'codex/zhou-n10-epyc':'N10 EPYC源谱执行配置',
 'codex/zhou-n10-resume':'N10检查点续算',
 'codex/zhou-n11-epyc':'N11 EPYC源谱执行配置',
 'codex/zhou-n11-start':'N11初始执行配置与来源',
 'codex/zhou-n11-full-density-atlas':'N11 Γ密度插入矩阵目录，非所有OPE插入',
 'codex/zhou-n10-tensor-ope':'N10内部张量插入',
 'codex/so5-spectrum-extrapolation-20260925':'跨N谱的可比态与有限尺寸分析',
 'codex/ope-extrapolation-20260925':'跨N OPE的归一化与外推分析',
 'codex/zhou-v003-report':'冻结源谱的报告与证据整理',
}
def git(*a):
    p=subprocess.run(['git',*a],capture_output=True,text=True,encoding='utf-8');p.check_returncode();return p.stdout.strip()
heads=git('for-each-ref','--format=%(refname:short)','refs/heads').splitlines()
extra=['# 其他 Zhou/DQCP 工作分支','',
       '这些分支主要按任务/算符/来源命名，不是新增的正式编号版本。下表记录本地选取的tip；用途根据分支工作范围归类，不能仅据名称推断全部任务完成。正式主线与实验版本见总索引。','',
       '| 分支 | 用途/范围 | 本地tip | tip提交说明 |','|---|---|---|---|']
records=[]
for ref,topic in topics.items():
    if ref not in heads:continue
    sha=git('rev-parse','refs/heads/'+ref);subject=git('show','-s','--format=%s',sha)
    extra += [f'| `{ref}` | {topic} | `{sha[:7]}` | {subject.replace("|","/")} |']
    records.append(dict(branch=ref,commit=sha,topic=topic,tip_subject=subject))
extra += ['',
          '一个分支可能包含旧基线目录、多个profile与后续证据提交。数据归属应使用实际run/producer清单；不能用分支tip代替已经运行的提交。尤其g扫描、Γ密度、singlet和tensor插入分别有不同的算符与归一化来源。','',
          '本次介绍没有给这些任务分支臆造新的版本号。要建立独立release，需先选定代码、依赖、输入与验收范围，再单独固定标签。','',
          '[总索引](README.md) · [物理与验收](PHYSICS_AND_VALIDATION.md)','']
(out/'RELATED_BRANCHES.md').write_text('\n'.join(extra),encoding='utf-8')
(out/'related_branches.json').write_text(json.dumps(records,ensure_ascii=False,indent=2),encoding='utf-8')
print('Index and branch guide written:',len(records),'additional branch snapshots')
