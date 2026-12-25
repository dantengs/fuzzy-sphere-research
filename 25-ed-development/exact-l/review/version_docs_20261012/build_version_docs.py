"""Build source-bound Chinese introductions; never modifies source refs or production data."""
import hashlib, json, pathlib, re, subprocess

ROOT=pathlib.Path.cwd()
OUT=ROOT/'docs/version_guide'
OUT.mkdir(parents=True,exist_ok=True)

def git(*args):
    p=subprocess.run(['git',*args],capture_output=True,encoding='utf-8',errors='replace')
    if p.returncode: raise RuntimeError(' '.join(args)+'\n'+p.stderr)
    return p.stdout.strip()

def meta(ref):
    commit=git('rev-parse',ref+'^{commit}')
    fields=git('show','-s','--format=%H%n%aI%n%cI%n%s',commit).splitlines()
    return dict(ref=ref,commit=fields[0],author_date=fields[1],commit_date=fields[2],subject=fields[3])

def text_at(ref,path):return git('show',f'{ref}:{path}')
def bullet(xs):return '\n'.join('- '+x for x in xs)
CAT=[]

# Each release description is editorial, grounded in the corresponding diff and named evidence.
TCC=[
('0.1.0','版本常量与回归基线',
 '将早期统一段算符实现整理为可编号、可回归的起点。适合复现后续 v0.1.x 的共同基线。',
 ['引入 `TCC_VERSION`，使运行结果能够记录实现版本。','增加 `test/regress.jl`，覆盖小 N 段算符、H/C2、求谱与边计算，并可比较 golden 结果。'],
 ['后续版本的历史 `RESULTS.md` 记录 N4/N5/N6 各标签回归，以及与 v0.1.0 golden 的谱、Casimir 和边矩阵比较。','N11 边计算的历史 Job3329 有参考实现对照；这不是全 N11 KK/OPE 的验收。'],
 ['不能由小 N 回归推断任意 N 或所有物理通道通过。','该版本尚无统一 TOML 全流程入口；早期 runner 的硬验收和缓存身份检查需额外核查。'],
 ['src/version.jl','test/regress.jl','src/runner.jl']),
('0.1.1','Lanczos 阶段的 BLAS 线程策略',
 '针对求解器中的正交化及小矩阵运算调整 BLAS，而保留原有复合算符作用路径。',
 ['增加 `solver_blas`，默认 16，使 Lanczos 外层运算可以使用多线程 BLAS。','复合算符作用内部仍使用其原来的 BLAS 线程约定；将构建、算符作用和求解器线程分别配置。'],
 ['历史小 N golden 回归用于确认谱和矩阵元不随线程策略改变。','版本提交本身不包含可以推广到所有 N 的整体加速保证。'],
 ['BLAS 与 Julia worker 的嵌套、线程切换及内存带宽都可能限制收益。','CPU 占用增加不能单独证明总耗时下降，应比较相同输入、相同状态数的完整阶段。'],
 ['src/runner.jl','src/version.jl']),
('0.1.2','批量残差后处理与后台落盘',
 '减少逐列检查本征态的固定开销，并使检查点写入能够与后续工作衔接。',
 ['用 `post_h`、`post_c` 及块作用计算 H 残差、Casimir 标签和 Casimir 残差。','按 `post_bytes` 限制批处理列数；增加后台检查点写入及相应等待。'],
 ['历史 N4/N5/N6 回归比较谱、Casimir 和边矩阵。','批量后处理保留检查对象，不能把“已写检查点”当作 residual 已过门。'],
 ['临时数组大小随块维数和批量列数增长，`post_bytes` 不是全进程 RSS 上限。','后台写入路径必须完整等待并保持单写入者；各版 eig/result 的发布关系应检查。'],
 ['src/runner.jl','src/matvec.jl','src/version.jl']),
('0.1.3','归一化段算符共享与 KK 项缓存',
 '把比例相同的段算符复用为一个底层对象，并缓存与 g 无关的 KK 生成元项。',
 ['加入 `segops_shared!`、`absorb!` 等路径：段矩阵按归一化内容共享，比例因子吸收到复合通道系数。','增加 KK 生成元项的磁盘缓存，减少重复符号构造。','开始统一内容摘要；跨平台规范规则在 v0.1.8 进一步完善。'],
 ['历史回归包括归一化共享、H/C2 作用及 KK/Γ 边一致性。','真实 N11 边对照是特定保存窗口和固定基底上的结果。'],
 ['共享键必须包含所有 m 分量、秩、sector 偏移及实际空间身份；不能仅以算符名字共享。','该缓存与 g 无关的结论只适用于相应生成元/几何输入，不适用于 g 相关本征态或 OPE 归一化。'],
 ['src/seglib.jl','src/edges.jl','src/digest.jl']),
('0.1.4','生产中的交换宇称与分块窗口选择',
 '允许为对角段组合分别选择交换扇区及状态数，控制计算的物理覆盖和成本。',
 ['支持 `parity = both/plus/minus`。','支持 `parity_nev` 的两扇区状态数和 `block_nev` 的逐块窗口配置。'],
 ['历史小 N 交换映射、对易关系及分扇区/整块求谱比较提供依据。','检查扇区谱时必须合并对应完整窗口，不能仅对齐最少的共同记录。'],
 ['交换宇称 X 是段交换标签；没有独立映射证据时，不能把它直接命名为物理空间反演宇称。','只算 plus 或较小 minus 窗口会改变覆盖；省时比较必须注明这项变化。'],
 ['src/runner.jl','src/exchange.jl','test/regress.jl']),
('0.1.5','驻留模式与多块并发',
 '在保留相同物理算符的前提下，选择段空间的常驻范围和谱块并发度。',
 ['加入 `residency = all/pair/minimal`；默认 N≤11 为 all、N≥12 为 pair。','拆分 bases 与各段文件；pair/minimal 只常驻所需段，all 允许 `concurrency > 1`。','支持复用已完成 eig 检查点并进行剩余后处理。'],
 ['历史 N12 (1,1)L2 驻留测试覆盖构建、装配与算符作用；它不是完整 N12 求谱。','后来的 Job3333 J2：192 线程下三块串行 49:33.89、并行 46:47.58，谱差约 8.2e-14。此记录来自 v0.1.11 的继承实现。'],
 ['并发会增加多个 Krylov 窗口的驻留内存；不能只依据可用核数提高 concurrency。','早期 minimal 在 C2 阶段重建共享算符；v0.1.11 修正这一问题。'],
 ['src/runner.jl','test/regress.jl']),
('0.1.6','Tcc 目标谱窗口与独立复核',
 '使 KK 所需的目标谱由统一段算符库计算，并检查是否覆盖源态的降算符作用。',
 ['加入 `extend_targets`，逐步增加 k，按能量前沿与间隔判断窗口闭合。','对简并簇进行 C2 分辨，并用第二个种子比较最低谱和子空间。','L2 源块会请求 L3 目标，避免把缺少的下降通道填成零。'],
 ['小 N 回归覆盖目标前沿、独立种子与完整最低窗口。','高 N 仍需检查实际 cap、边界简并簇、残差、正交性及所有邻接通道。'],
 ['较早版本的 Krylov 上限会在请求 108 态等情况失败；修复在 v0.1.12。','target 的存在不等于可复用：必须核对 N、g、基底、窗口要求及缓存来源。'],
 ['src/targets.jl','src/runner.jl']),
('0.1.7','统一 TOML 入口与阶段清单',
 '将原先分散的调用收拢为一个可配置流程，并记录阶段结果与运行身份。',
 ['增加 `bin/tcc.jl run.toml`，组织 basis → spectrum → targets → kk → ope → summary。','记录 manifest、配置摘要、代码摘要及各阶段状态、墙钟和峰值 RSS。','初期 OPE 阶段主要保存 Γ 边矩阵；完整 OPE 锚点/半整数扇区在 v0.1.10 加入。'],
 ['历史回归包含统一入口和相同配置的再次运行。','阶段跳过属于流程行为，应另核验被跳过结果的物理身份及实际内容。'],
 ['此版本尚没有 tune 阶段，调优在 v0.1.9 加入。','stage done 或退出码 0 不单独构成物理验收；哈希、输入窗口和数组门槛仍需检查。'],
 ['bin/tcc.jl','src/pipeline.jl','src/kkstage.jl','configs/example_N6.toml']),
('0.1.8','跨平台规范哈希',
 '消除 Windows/Linux 文本换行和相对路径表示对源码摘要的非物理影响。',
 ['文本文件 CRLF 规范为 LF；路径转 POSIX 表示并按字节排序。','增加 Python 孪生 `tools/canonical_hash.py`、Git 提交查询及换行约定。'],
 ['历史 RESULTS 记录 Windows Julia、Linux Julia、Linux Python 同树摘要一致，以及 LF/CRLF 夹具一致。','N11 Job3332 的 8 条边对照最大差约 8.9e-16。'],
 ['规范源码哈希与二进制检查点的原始 SHA 是不同契约，不能混用。','哈希一致证明内容身份，不能代替算符作用、残差或物理身份验证。'],
 ['src/digest.jl','tools/canonical_hash.py','src/pipeline.jl']),
('0.1.9','耦合调优阶段',
 '在统一流程中根据有限 N 的流与应力张量能隙关系选择 g。',
 ['加入 tune 阶段、点检查点及 `run.g = "tuned"`。','使用 F(g)=2(ET−E0)/(EJ−E0)−3，并继承根搜索、括根与状态连续性约定。'],
 ['历史小 N 测试：N4/N5/N6 的 g* 约 0.887058/0.864296/0.861442，完整谱的 F 与调优点一致。','这些数字对应记录中的配置，不能脱离模型参数与容差当作通用常数。'],
 ['F 接近零是有限 N 标定条件，不是严格 CFT 临界点或所有扇区全局基态证明。','改变 g 后，本征态、KK 标定和 OPE 归一化必须重新绑定，不能复用旧 g 的物理结果。'],
 ['src/tuning.jl','src/pipeline.jl','configs/example_N6.toml']),
('0.1.10','完整 OPE 阶段与 KK 诊断',
 '从保存的 Γ 边进一步生成有限 N OPE 估计，并连接整数与半整数分量。',
 ['加入整数扇区的 φφS、SO(5) T14 和时空 stress 锚点，以及半整数扇区的 φφJ、φφT。','增加归一化、CG 因子、带符号共轭检查，以及 KK 反向边和同 L 的 μ 诊断。','在混合态上使用投影系数，物理矩阵元必须按 Q_bra† M Q_ket 计算。'],
 ['历史本地 g=0.9437 对照：N4/N6 的 φφJ、内部张量耦合与冻结参考相符至约 1e-13。','整数/半整数的同一内部表示需要能量及独立分量交叉检查。'],
 ['这里的 Γ 插入不等于任意 SSS/STT/TTT 的插入算符；不能据此宣称所有 OPE 已计算。','minimal 的共享算符重建缺陷仍需 v0.1.11 修正；不是所有内存策略都已达到最佳。'],
 ['src/ope.jl','src/kkstage.jl','test/t9_ope.jl','src/targets.jl']),
('0.1.11','minimal 驻留修正与 N11 综合测试',
 '修复 minimal 中 H/C2 共享算符的生命周期，并安排 N11 生产规模测试。',
 ['在 C2 后处理阶段保留 H 需要的段算符，避免无谓重建共享内容。','增加 final2 测试脚本，对比 N11 多块并发及 KK/OPE。'],
 ['Job3333：J1 保存 720 态；与 3270 的共同谱最大能量差 1.24e-13。','J2 同 120 态谱比较最大差约 8.2e-14；J6 N12 (1,1)L2 构建/作用峰值约 99.2 GiB。','J5 目标阶段因 Krylov 维数 100 小于请求 108 失败，未完成完整 KK/OPE 对照。'],
 ['J6 是构建与作用测试，不能写成完整 N12 谱/OPE 已通过。','J1 的 720 态与冻结 739 态窗口不同；KK 比较前应补齐边界态。','本版本的 J5 失败不能用 FINAL2_DONE 字样覆盖。'],
 ['src/runner.jl','bench/final2.sbatch','bench/cmp_kk.jl','bench/b13_residency.jl']),
('0.1.12','高阶单态塔与目标窗口修复',
 '支持扩大交换偶扇区以寻找高阶标量候选，并避免旧 Krylov 维数上限阻碍扩窗。',
 ['支持不对称的 parity_nev、target_parity 以及指定 kk.pairs/角动量范围。','扩大求解器所需 Krylov 空间，修复大于 100 态的目标请求问题。','输出原始与 KK 投影的 φ×φ 单态/内部张量塔，保留小耦合和零耦合态。'],
 ['N10 Job3334 高单态塔实际计算使用 v0.1.12；后续 v0.1.13 仅补生成物理报告。','相同 g=.9437 的 37 个共同源态与 v0.0.5 参考谱差约 1.1e-13。该运行仅含指定块，不是全 N10 18 块重算。'],
 ['高阶能序不等于 S′、S″ 身份；K²、混合残差、真实宇称、后代链与窗口稳定性需共同判断。','plus 目标只能保护相应源宇称；不能把遗漏 odd 通道解释为无后代。'],
 ['src/runner.jl','src/targets.jl','src/kkstage.jl','src/ope.jl','test/t10_highscalar.jl']),
('0.1.13','逐步检查点与物理汇总',
 '保存每次目标谱尝试，并使已完成结果能够在中断后继续使用。',
 ['目标谱尝试和独立复核逐步落盘，降低中断后重算成本。','按阶段物理输入摘要判定跳过；线程、驻留模式变化不自动触发物理重算。','生成 physics_report.toml、physics_primaries.csv，集中列出标定、候选谱和 OPE。'],
 ['N11 深单态 Job3335 用此版本完成，结果位于 results/hiscalar_3334/N11。','与 3270 对照：S 和零耦合 Δ≈5.321 候选稳定；更深窗口有新增高阶候选。'],
 ['对缺少完整调优锚点的子集运行，summary.tsv 的 Δ 可能为 NaN；N10 已观察到这一情况，不能不检查就拿该表作图。','按阶段摘要跳过仍需绑定真实 payload/代码及窗口；通用续算安全不能只由文件存在判断。'],
 ['src/targets.jl','src/pipeline.jl','bench/hiscalar_n11.sbatch']),
('0.1.14','Deflation 扩窗与增量 KK/OPE',
 '把扩大保存窗口变成追加新态和新矩阵块，减少重复求谱及重复边计算。',
 ['spectrum.extend=true 时，按每块/每宇称新增状态数做 deflation；旧 source 检查点改名保留。','目标窗继承已有子空间逐步扩展；独立种子仍作完整最低窗口复核。','KK/OPE 计算新源×全部靶、旧源×新靶，复用旧源×旧靶；旧源作用到新靶仍需算符作用。'],
 ['历史 N5/N6 8→16 态与全新 16 态：谱差≤9.2e-14，KK 341/466 行匹配，增量边差≤2.9e-16。','N6 历史热流程扩展 38.9s、全新 43.9s；N5 为 11.6s/9.7s。小 N 不能证明真实 N11 整体加速。','N5–N9 覆盖复算采用该路线；N9 后续用 v0.1.15 的核心及单独修订的覆盖驱动续算。'],
 ['column_fingerprints 是两个浮点加权和，不是逐列密码学 SHA；严格逐位保留需另做字节校验。','目标 C2 旋转可能改变旧列规范；不能把 source 保留结论推广为所有 target 逐位保留。','扩大窗口后，旧 attempt/check 的 passed 标记必须重新绑定新要求；已有 v0.1.15 审查发现通用路径仍有不足。'],
 ['src/runner.jl','src/targets.jl','src/edges.jl','src/kkstage.jl','src/ope.jl','test/t11_extend.jl']),
('0.1.15','近简并 C2 抛光与当前固定快照',
 '修复不同 SO(5) 表示偶然近简并时的 Casimir 混合；这是当前对话锁定的 Tcc 计算快照。',
 ['polish_c2! 在同宇称、邻近能窗中先对角化 C2，再在各 C2 子空间中对角化 H。','保留 1e-6 残差门槛；不是通过放宽门槛消除错误。','标签源码树与本次 code_v0115 部署一致，规范 SHA 为 b68f728b8a3fe9e59aad2f5691d292e78517b69a9390f2e9df50d952b360ecb7。'],
 ['历史 N9 (0,0)L4：两态相距1.84e-5，C2残差1.27e-6→2.86e-7，H残差保持约7.6e-11，能量变化≤3.9e-13。','本对话 Job3376 的实际 N4/N5/N6 回归、N5/N6 增量测试均通过；随后进入 N11 720→739 态的补跑。','N11 最终源/靶、K²、投影和带符号 OPE 对照须以最终门禁文件为准，本介绍不把启动快照当作完成。'],
 ['polish_c2! 可能旋转旧 target 列；边矩阵要按实际新规范重建或验证。','通用 target/attempt 缓存身份绑定、source 统一硬门槛仍有不足；当前补跑使用独立输出与外部门禁。','版本标签固定不等于全部优化完成，也不等于所有 N、所有通道生产验收。'],
 ['src/targets.jl','src/pipeline.jl','src/runner.jl','src/edges.jl','bench/coverage_run.jl','test/t11_extend.jl']),
]

def page(name,group,title,position,changes,checks,limits,m,files,previous=None,extra=''):
    folder=OUT/group;folder.mkdir(exist_ok=True)
    info=f"- 标识：`{name}`。\n- 选取引用：`{m['ref']}`。\n- 完整提交：`{m['commit']}`。\n- 快照提交时间：`{m['commit_date']}`。\n- 提交说明：{m['subject']}。"
    if previous:info+='\n- 上一个介绍版本：['+previous+']('+previous+'.md)。'
    sources=bullet([f'`{m["commit"]}:{p}`' for p in files])
    content=f'''# {name}：{title}

{position}

## 版本身份

{info}

日期是所选 Git 快照的提交时间，不自动等于首版上线时间。分支可继续移动；复现时使用完整提交或已核对的标签。

## 主要改动与工作方式

{bullet(changes)}

## 验证与实际收益

{bullet(checks)}

本次撰写文档核对 Git 源码、提交差异和已有证据，没有重新运行这个历史版本。历史回归、真实生产验收和实验测量的范围分别按以上说明理解。

## 使用与适用范围

{extra or '适合复现该阶段的实现和定位后续改动。运行前固定 Julia/依赖、N、g、基底、块与窗口，使用独立输出。不能直接把历史 Slurm 脚本投向旧生产目录。'}

## 已知限制

{bullet(limits)}

## 来源

{sources}

可用 `git show <完整提交>:<路径>` 读取相应版本的源文件；不能把当前同名目录当作历史标签的源码。

[共同物理与验收约定](../PHYSICS_AND_VALIDATION.md) · [版本总索引](../README.md)
'''
    (folder/(name+'.md')).write_text(content,encoding='utf-8')
    CAT.append(dict(name=name,group=group,title=title,position=position,metadata=m,source_paths=files,path=f'{group}/{name}.md'))

initial=meta('51dd3e6')
initial_files=['Tcc_v0.0.1/README.md','Tcc_v0.0.1/RESULTS.md','Tcc_v0.0.1/src/seglib.jl','Tcc_v0.0.1/src/runner.jl']
page('Tcc_v0.0.1','tcc','统一段算符库的初始阶段',
 'Tcc 的初始实现阶段，也是后续 v0.1.x 所在开发分支的名字。没有同名固定标签；本文取引入 v0.1.0 前的快照。分支当前已推进至 v0.1.15，不能用分支名推断当前算法仍是初版。',
 ['最初引入提交为 a995cc4；随后 bbd620d 加入加载/实验内核，d5ba5bc 加入块作用和边数组，51dd3e6 记录 N11 对照。',
  '建立按完整算符内容与段空间身份共享的 SegLibrary，以及只构建三角规则允许块的列分块并行构建器。',
  '加入交换宇称约化、通用 N runner、单次校验加载；分列 matvec、NUMA 和 fast Simplify 属于实验项。'],
 ['独立早期审查：N10 H+C2 构建约75.7–76.0s→8.4–8.9s；N11 (1,2) 168.8s→17.2s，H/C2 完整作用相对差约4.1e-16。',
  '历史 Job3328 N11：完整作业2:28:27，对照 Job2946 的4:51:36；717个共同态能量差≤1.53e-13。窗口并非严格相同，不是739态完整替代验收。',
  'N11 分列 matvec 在256 worker测试反而较慢；N12 的128 worker个例约1.3倍提速。'],
 ['构建阶段约9倍加速不能写成完整求谱9倍加速。','早期 runner 的收敛、残差/正交硬门槛和续算身份检查不足，不宜直接替代已验收的3270流程。','不得把交换宇称直接当作空间反演，也不得将低K²直接认证为primary。'],initial,initial_files,
 extra='本阶段主要通过 src/Tcc.jl 和 run_spectrum(cfg) 调用。新的统一 TOML 入口自 v0.1.7 起提供。早期审查位于工作区 review/tcc_v001_20261011/verdict.json。')

prev='Tcc_v0.0.1'
for ver,title,pos,chg,chk,lim,focus in TCC:
    name='Tcc_v'+ver;ref='refs/tags/'+name;m=meta(ref)
    version=text_at(ref,'Tcc_v0.0.1/src/version.jl')
    assert re.search(r'v"'+re.escape(ver)+r'"',version),(name,version)
    available=set(git('ls-tree','-r','--name-only',m['commit'],'--','Tcc_v0.0.1').splitlines())
    files=['Tcc_v0.0.1/'+p for p in focus if 'Tcc_v0.0.1/'+p in available]
    oldref='51dd3e6' if prev=='Tcc_v0.0.1' else 'refs/tags/'+prev
    changed=git('diff','--name-only',oldref,m['commit'],'--','Tcc_v0.0.1').splitlines()
    extra=('支持统一入口：`julia --project=<已固定环境> --threads=<已验证线程数> Tcc_v0.0.1/bin/tcc.jl run.toml`。阶段、配置能力以本标签源码为准；[当前版本示例](../QUICKSTART.md)不能原样套用于所有旧版。'
           if int(ver.split('.')[-1])>=7 else '该阶段主要加载 src/Tcc.jl 并调用 run_spectrum(cfg) 等 API；还没有统一 TOML 入口。已有回归脚本可用于固定依赖环境下的小 N 比较。')
    page(name,'tcc',title,pos,chg,chk,lim,m,files,prev,extra)
    CAT[-1]['version_constant']=ver;CAT[-1]['changed_paths_since_previous']=changed
    prev=name

ZHOU=[
('Zhou_v0.0.1','refs/heads/Zhou_v0.0.1','上游 SO3lver 基线与初始 DQCP 接入',
 '固定上游 FuzzifiED 2.0.1 来源、建立 SO3lver 复现及初始 SO(5) 运行，是 Zhou 主线的起点。目录 README 主要描述 Ising 基准，不能把整个分支自动视为 DQCP 后端。',
 ['上游提交877d1403f97a7044645af48df5caa8cd0e211a8a及归档SHA可追溯。','先验证SO3lver段空间/复合空间、模型装配与本征求解，再接入原始SO5 DQCP示例。'],
 ['历史Ising N22带PH Xeon作业完成；更早384GB节点PH投影OOM，重试范围有明确区别。','初始N10 DQCP作业2833留下原始谱，但旧偶N Casimir标签问题需v0.0.3修正。'],
 ['不能复用未修正的偶N Casimir标签作为SO(5)身份依据。','上游示例、Ising成功作业与完整DQCP KK/OPE是不同覆盖范围。'],
 ['Zhou_v0.0.1/README.md','Zhou_v0.0.1/scripts/run_ising.jl']),
('Zhou_v0.0.2','refs/heads/Zhou_v0.0.2','复合算符 ownership 与构建 worker 上限',
 '针对 SO3lver 作用与装配的内存和线程行为做基础修正，为后续正确物理 runner 提供计算内核。',
 ['采用按输出通道 ownership 的matvec，减少每个worker完整输出partial的开销。','限制复合装配worker，并处理非预构建路径中的零worker请求。','纳入小N作用/谱比较及N8 L2性能诊断；SegMem等实验仍需按各自快照区分。'],
 ['提交342d1e0记录N6物理检查；N8 L2同基底、同块的作用/谱比较有来源收据。','主线末端bb7670b是装配worker边界修正；本版本没有完整KK/OPE生产验收。'],
 ['Casimir相位纠正和冻结的N10完整接受谱在v0.0.3完成；不可把两版物理标签等同。','局部线程或输出buffer改动不自动证明全作业提速。'],
 ['Zhou_v0.0.1/SO5_N8_L2_STUDY.md','Zhou_v0.0.1/scripts/benchmark_so3lver.jl']),
('Zhou_v0.0.3','refs/tags/Zhou_v0.0.3-freeze','纠正 Casimir 的冻结 SO(5) 谱基线',
 '建立有物理接受证据的SO(5) DQCP主线冻结基线；原始N11 Job2946保存谱及后续KK/OPE从这一来源接入。',
 ['纠正偶N的全局Casimir跨段密度相位，使用−0.5(−1)^(N−1)，H(g)保持原定义。','加入逐块原子检查点、基底/代码/参数绑定、有限预算段行缓存和可续算g扫描。','冻结RELEASE.toml及N10完整谱接受证据。'],
 ['Jobs2860+2861：N10 g=.9437，18块610态，max rH=8.84e-9、rC2=2.35e-8，Δstress=2.99999765034。','N10共同历史低能谱差≤3.34e-13；小N Casimir有独立四flavor Fock作用比较。','后续N11 Job2946保存18源块739态；它是有限保存窗口，不是全Hilbert谱。'],
 ['RELEASE明确该冻结N10结果不包含KK/OPE后端；后端有独立分支/提交。','原始输入谱与后端必须分别保留SHA，不能把新后端producer写回历史本征态。'],
 ['Zhou_v0.0.1/RELEASE.toml','Zhou_v0.0.1/SO5_N10_V003_FULL_2861.md','Zhou_v0.0.1/scripts/README_so5_resume.md']),
('Zhou_v0.0.4','refs/heads/zhou_v0.0.4','有限 N 调优与 CompOperator 分配优化',
 '从v0.0.3冻结基线发展独立调优控制器及CPU诊断，并在后续受控实验中采用经过验证的复合作用分配优化。',
 ['Job3068以有限N的F(g)及括根宽度选择N10耦合；普通/修复LockedLanczos、原始H残差和状态连续性相互检查。','分别测量native、action、BLAS，记录构建、求解、callback、CPU、GC及RSS。','后续typed CompOperator改动保持物理系数/通道顺序，降低H作用的分配；用于独立N12续算路线。'],
 ['N10调优回执：g=.9437，括根[.943651,.9437]；475.54s监测扫描平均45.57忙核、峰值7.36GiB。','同基底N8局部作用测试：分配约减少94.93%，完整H/C2作用差≤1.87e-16；不能推广为所有N的速度。','早期tiled候选与typed作用候选是不同实验，应分别查看CPU_AB证据。'],
 ['调优准则是有限N能隙标定；修复LockedLanczos不保证比普通Lanczos快。','初始v0.0.4 README与后期branch tip采用的物理库不同，复现必须使用具体提交/部署清单。'],
 ['Zhou_v0.0.4/README.md','Zhou_v0.0.4/cpu_ab_20261005/README.md','Zhou_v0.0.4/n12_resume_3064_20261006/README.md']),
('Zhou_v0.0.5','refs/heads/codex/zhou-v0.0.5','并行扇区调优与扩展 KK/OPE 工作流',
 '在已验证的复合作用内核上，用独立进程/扇区并行组织调优、谱、KK和OPE，成为Tcc及N11稳定补算的物理底座。',
 ['每个持久进程固定自己的Julia/BLAS/原生库状态，复用g无关几何；调优回复绑定g、role、request/session与输入指纹。','N8/N10 A/B/B/A真实测量控制生产放行；N12新g计算重新求谱、标定和归一化。','后续扩展KK/OPE线程策略、目标谱与高阶OPE；具体覆盖按各profile区分。'],
 ['接受的物理库源码SHA673810c1…，CompOperator SHA93765825…；原段构建器保留。','Job3083给出N12有限N标定g=1.0092383457693275；Job3101及后续更深源谱是独立配置。','Job3270的N11严格验收由独立CPU优化分支完成；不能把所有分支结果笼统写成此版已全通道完成。'],
 ['单一版本包含多种N、g、源窗和算符profile，结果必须按profile辨识。','新g只复用g无关且基底身份相同的几何；旧g的物理态和OPE不能直接接入。','原有日志中的PENDING/RUNNING是历史快照，不是实时状态。'],
 ['Zhou_v0.0.5/README.md','Zhou_v0.0.5/n12_gstar_20261008/README.md','Zhou_v0.0.5/kk_ope_perf_20261010/benchmark/README.md']),
]
for name,ref,title,pos,chg,chk,lim,files in ZHOU:
    m=meta(ref);existing=set(git('ls-tree','-r','--name-only',m['commit']).splitlines())
    page(name,'zhou',title,pos,chg,chk,lim,m,[p for p in files if p in existing])

EXPERIMENTS=[
('Tcc_ph','refs/heads/Tcc_ph','段内粒子–空穴的实验分支',
 '独立测试段内PH关系和半量构建再展开，未并入Tcc v0.1.15正式标签。',
 ['增加ph_basis/ph_check/ph_step2/ph_bench，验证映射、投影及基底子空间。','减少可由PH关系还原的段多重态存储，再展开到所需表示。'],
 ['历史N4–N8算符、18块谱、C2与KK/Γ边一致至约1e-11。','N11段空间构建246s→128s；N12仅由冻结基底估计存储可省约28%。'],
 ['奇偶N的中间占据扇区不同，N11收益不能直接推广到N12。','N12估计不是完整PH求谱实测，也不是正式代码默认能力。'],
 ['Tcc_v0.0.1/ph/ph_basis.jl','Tcc_v0.0.1/ph/ph_check.jl','Tcc_v0.0.1/ph/ph_bench.jl']),
('ZhouSegMem_v0.0.1','refs/heads/ZhouSegMem_v0.0.1','段本征分解 eigen! 的隔离内存实验',
 '用就地密集本征分解尝试减少段构建的一份矩阵复制，保持完整本征谱。',
 ['仅在BuildSegSpaces指定路径把eigen(Hermitian(Matrix(...)))改为eigen!。','不以nst_max截断本征态；原始上游归档不修改。'],
 ['N10/N11指定单个对角量子数sector，完整谱差≤2.27e-13/4.55e-13，并比较各(L,C2)子空间和M=1像。','分配减少约一个dense square；实测进程HWM仅差约7.7/13.3MiB，未证明显著整进程峰值下降。'],
 ['单个sector的分配节省不是全段/全N12 OOM问题的解决。','试验基底任意规范可能变化，不能把独立构建的新基底用于旧本征态。'],
 ['Zhou_v0.0.1/SO5_SEGMENT_EIGEN_INPLACE.md']),
('ZhouStageCap_v0.0.1','refs/heads/ZhouStageCap_v0.0.1','复合装配阶段的 worker 控制实验',
 '研究构建阶段过多worker的开销，独立固定装配worker上限及边界处理。',
 ['限定SO3lver复合装配worker，而不把同一线程数强制套到所有求解阶段。','修正非预构建路径中的零worker请求，保留N8 L2诊断来源。'],
 ['提交bbf2ef5记录N6物理验证，429b74b修正边界。','N8 L2有同基底、同空间的作用与谱对照，不把不同离散sector的Exact-L结果当oracle。'],
 ['装配线程上限与Krylov action线程不同；应逐阶段测量。','N8的小段驻留或ownership观察不能直接推断N12内存与吞吐。'],
 ['Zhou_v0.0.1/SO5_N8_L2_STUDY.md']),
('ZhouSegCache','refs/heads/codex/zhou-seg-cache','有界段算符行缓存',
 '在六个段组合之间复用相同空间/物理part的段算符行，早于Tcc的完整内容共享库。',
 ['缓存键要求同一space、coupling decomposition、part和线程设置；命中时检查算符内容。','默认256MiB跨组合预算，超大行不缓存，LRU及末次使用回收。'],
 ['历史小N完整矩阵/谱验证；v0.0.3继承的N10运行记录有20行构建、4跨组合命中。','没有同一N10工作负载的完整uncached计时，不能据命中数声称整作业加速。'],
 ['保留行的字节预算不是进程RSS或构建临时峰值。','不同decomposition与两physical part不直接合并；Tcc归一化内容共享是后来的另一实现。'],
 ['Zhou_v0.0.1/SEGMENT_OPERATOR_CACHE.md','Zhou_v0.0.1/scripts/segment_operator_row_cache.jl']),
('ZhouTermsMapReduce','refs/heads/codex/zhou-terms-mapreduce','确定性 SimplifyTerms 批次实验',
 '针对符号项正常序与合并的高线程锁竞争设计固定批次map/reduce。',
 ['固定4096项批次，最多8worker，按批次序合并与词序输出；cutoff在完整聚合后施加。','小于16384项走串行路径；补丁和原归档隔离。'],
 ['本地空/小/阈值边界/大合成及N10结构输入检查系数映射、确定性和cutoff。','Xeon96 construction-only结果与早期完整作业不同范围；不将构造项节省外推为全谱速度。'],
 ['实验常数不是通用最优值；不同项展开与浮点累加需重新验收。','原N10密度/配对/C2各次候选项规模较小，多数走串行；不能说所有符号构造均使用8worker。'],
 ['Zhou_v0.0.1/patches/README.md','Zhou_v0.0.1/tests/test_simplify_terms_mapreduce.jl']),
('Zhou_KKBackend','refs/heads/codex/zhou-kk-backend','独立 KK 投影后端',
 '将冻结谱接入降算符标定、目标谱、K²分类与Q投影，后端身份独立于源谱版本。',
 ['构造各角动量邻接方向并使用约化CG权重，L2降算符需要L3靶。','保存target覆盖、K²、Q与能量混合，保留不完整通道状态。'],
 ['49ff5e1记录N10完成经L3窗口保护的KK降低分析。','N11的冻结739源态和后续全42边结果由后续独立profile计算，不能由本分支名推断。'],
 ['K²低阈值是有限能窗候选筛选，不是primary认证。','旧验证器存在硬编码N10配置，不能原样用于N11。'],
 []),
('Zhou_N11_CPUOpt','refs/heads/codex/zhou-n11-cpu-opt','N11 线程、缓存与检查点续算验收分支',
 '固定接受版物理内核，只优化调度、加载/缓存及来源明确的检查点复用，形成Job3270的完整有限保存窗结果。',
 ['先N4/N6真实全流程与数组/子空间校验，再真实N11的64/128/256线程双序测试。','保留3264原payload/producer身份，凭独立导入收据续算；最终选择action64及分阶段线程。'],
 ['Job3269接受8个真实案例；solver几何平均加速1.3528，案例完整时间约1.1379，并非全N11整体倍数。','Job3270已独立数值验收：739源态、24目标块、42KK边、812个四阈值投影记录，连接已有Γ目录。','已核验Q†MQ与小型矩阵重算；大many-body向量未在本地完整重新作用，范围见验收报告。'],
 ['严格通过有限保存窗不等于全Hilbert谱或CFT认证。','高阶候选仍有能量混合及窗口敏感性；SSS/STT/TTT全高阶不在这套Γ插入覆盖内。','Tcc v0.1.15替代路径还需Job3376的同窗/同规范验证，不能只比min行或绝对值。'],
 ['n11_cpu_opt_20261010/README.md','n11_cpu_opt_20261010/review/final_3270/ope_review.json']),
]
for name,ref,title,pos,chg,chk,lim,files in EXPERIMENTS:
    m=meta(ref);existing=set(git('ls-tree','-r','--name-only',m['commit']).splitlines())
    if name=='Zhou_KKBackend':
        files=[p for p in existing if p.endswith('README.md') and ('kk' in p.lower() or 'Zhou' in p)][-4:]
    page(name,'extensions' if name.startswith('Zhou_') else 'experimental',title,pos,chg,chk,lim,m,[p for p in files if p in existing])

for n in (1,2,3):
    name=f'zw_v0.0.{n}';v=json.loads((ROOT/name/'VERSION.json').read_text(encoding='utf-8'))
    folder=OUT/'history';folder.mkdir(exist_ok=True)
    path=f'history/{name}.md'
    desc={1:'最早由部署哈希闭合的N10求谱及weight11态缓存快照；本轮新算sector14–20及weight11缓存5–8，其余复用。',
          2:'新增N10零权重sector1、2、13缓存；同部署作业98失败，不算作OPE成功。',
          3:'作业120读取11份态缓存，完成当时配置的KK投影和OPE分析；保留v2/base依赖，不能把它们的失败运行计作通过。'}[n]
    content=f'''# {name}：{v['title']}

{desc}

## 身份与来源

- 类型：2026-09-22按历史成功部署顺序建立的源码归档名称，不是作者发布版本或原Git标签。
- 历史Git branch/commit：unknown，原部署没有Git元数据，不用当前仓库HEAD代替。
- 成功作业：{', '.join(map(str,v['new_successful_jobs']))}。
- 成功启动时间（UTC）：{v['first_successful_launch_utc']}。
- 完整来源与原文件哈希：[VERSION.json](../../../{name}/VERSION.json)。

## 计算路径

固定粒子数、Lz、内部权重及离散对称性的Basis → 稀疏OpMat → Fortran ARPACK低能态 → L²/C2标签 → 缓存KK/OPE。与后来两段SO3lver版本的表示/求解组织不同，不能只按版本号横向比较耗时。

## 验证和复现范围

对应历史成功回执、校验日志及恢复源码的部署SHA；本次介绍没有重新计算这些物理数据。归档含原源码、Project/Manifest和小型证据，大型.jls缓存仍在历史集群位置，未在本次文档任务逐一重新读取。

## 使用与限制

供历史追溯和独立复现使用。保持归档原字节；修改请复制为新工作目录。历史Slurm脚本有旧绝对路径，必须适配新输出与锁，不直接提交覆盖旧结果。成功只覆盖上述窗口/通道，不代表无限谱或全部CFT数据。

[原始归档说明](../../../{name}/README.md) · [三份归档索引](../../../ZW_VERSIONS.md) · [版本总索引](../README.md)
'''
    (OUT/path).write_text(content,encoding='utf-8')
    CAT.append(dict(name=name,group='history',title=v['title'],position=desc,path=path,metadata=dict(type='historical_archive',historical_commit=None,first_successful_launch_utc=v['first_successful_launch_utc']),source_paths=[name+'/VERSION.json',name+'/README.md']))

catalog=dict(scope='Tcc全部编号版本、Zhou/DQCP主线、相邻优化分支、三份zw历史归档；不含O5/alpha/beta独立系列',
             documentation_date='2026-10-12',records=CAT)
(OUT/'catalog.json').write_text(json.dumps(catalog,ensure_ascii=False,indent=2),encoding='utf-8')
print('Version pages written:',len(CAT))
