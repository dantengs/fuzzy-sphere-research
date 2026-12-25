from pathlib import Path
import json
R=Path(__file__).resolve().parent
c=json.loads((R/'comparison.json').read_text(encoding='utf-8'))
new=json.loads((R.parents[1]/'o5_v0.0.4/results/n10_acceptance.json').read_text(encoding='utf-8'))
fine=next(x for x in c['comparisons'] if x['kind']=='fine')
coarse=next(x for x in c['comparisons'] if x['kind']=='coarse')
text=f'''# N=10 内存、求谱范围和新旧物理结果审计

日期：2026-10-04。没有重新运行ED；重新核对本次日志，并只读访问 ResearchCluster 上旧普通O5的粗/细缓存。

**结论：7.33 GiB 是当前Julia进程的峰值驻留工作集，观测提交量峰值是8.62 GiB；本次只求一个固定L块的最低12态，不是完整谱。两组新结果与真实旧粗/细缓存的共同最低12个L=0态相比，绝对能量与重数一致，所有比较的最大差小于1e-14。**

## 1. 内存数字的准确含义

| 指标 | 实测 |
|---|---:|
| Windows PeakWorkingSetSize | {c['memory']['peak_working_set_GiB']:.8f} GiB |
| 每秒采样中的PrivateUsage最大值 | {c['memory']['sampled_peak_private_commit_GiB']:.8f} GiB |
| Windows PeakPagefileUsage（峰值提交量） | {c['memory']['peak_commit_GiB']:.8f} GiB |
| 外部监测采样点 | {c['memory']['sample_count']} |

Python监督器读取的峰值工作集与Julia进程结束时自行读取的高水位均为 **7,868,313,600字节**，逐字节一致。这一指标是OS保存的峰值，不是从一秒采样的当前RSS估计出来的峰值。因此没有证据表明7.33 GiB读错，但不能把它说成“总内存只需要7.33 GiB”。

Windows的PrivateUsage/PagefileUsage是进程私有提交量，PeakPagefileUsage是其生命周期高水位，并不等于实际写到磁盘交换文件的数据。[微软字段定义](https://learn.microsoft.com/en-us/windows/win32/api/psapi/ns-psapi-process_memory_counters_ex)。结构布局和数值复核见 `memory_scope_audit.md/json`。

监测对象是一个Julia进程，包括它的全部8个Julia线程及native线程；不能将7.33再乘线程数。监督器没有做通用递归进程树统计；当前求谱源码没有发现外部计算子进程。本数值不包括桌面应用、Python监督器或整机所有进程，不能当作调度器申请内存的充分上限。

## 2. 没有求完整谱

本次基底完整覆盖 `(Ne,n,L,Q1,Q2,Nv mod2)=(10,10,0,0,0,0)` 的 **619,436维**目标块。

但block Lanczos每次只请求12态，两组配置分别返回12态；两组是对同一窗口的重复核验，不是24个不同态，也不是619,436个本征值。其他L、电荷和宇称扇区、该块的高能谱均未由本次求解覆盖。

“完整目标基底”和“完整本征谱”必须区分。如果把该块所有本征向量同时保存为Float64实矩阵，仅数组载荷约为 **{c['full_new_eigenvectors_Float64_payload_TiB']:.3f} TiB**，还没有计入其他工作区。这只是全本征向量存储量，不是计算全部本征值的普遍内存下界。

## 3. 新旧任务的工作量不同

| 项目 | 旧粗00p | 旧细00p | 本次 |
|---|---:|---:|---:|
| 模型 | 六味ordinary O5 | 同左 | 同左 |
| 耦合 | (0.197,-0.0985) | 同左 | 同左 |
| 母空间/目标块维数 | 47,451,204 | 47,451,204 | 619,436 |
| 轨道约束 | M=0、Ry=+，含多个偶L | 同左 | 精确L=0 |
| 保存/求得态数 | 48 | 64 | 12，重复两组 |
| 其中旧标签ell=0的态数 | 13 | 16 | 全部12态 |
| Julia版本 | {coarse['identity']['julia_version']} | {fine['identity']['julia_version']} | 1.11.7 |
| FuzzifiED版本 | {coarse['identity']['fuzzified_version']} | {fine['identity']['fuzzified_version']} | 2.0.1及记录补丁 |

旧00p母空间比新目标块大约 **{c['old_dimension_div_new']:.2f}倍**。旧项目还计算了00m、10±、20±、11m等其他扇区，以及后续算符数据；本次没有完成那些相同工作。这里旧p/m表示Ry符号，vector反演由独立parity字段标识。

因此显著降低内存是合理的，但目前不能给出“旧完整N10全流程→新完整N10全流程”的同口径内存下降倍数。旧缓存头中的 `complete-o5-fitzpatrick-eigensystem` 也只表示请求的48/64态窗口写完，不是完整47,451,204维谱。

## 4. 已从旧原始缓存逐态对照

真实旧缓存身份已核对：`nf=6, ne=nm=10, lz2=0, q1=q2=0, parity=0, ry=+1`，两组耦合的Float64位模式与本次相同。旧目录中混有四味DQCP的N10数据，已排除，未用于本比较。

按原始缓存布局，通过seek跳过大型基底和本征向量，只读取两个文件共{sum(x['bytes_read_from_cache'] for x in c['comparisons']):,}字节的头与标签。标签包含绝对能量、ell、L²、C₂以及各自残差。旧粗缓存中有13个ell=0态、细缓存有16个；取各自最低12态，与新结果按能量排序比较，并单独核对简并簇重数。

| 对照 | 最大绝对能量差 | 旧最低能量 |
|---|---:|---:|
| 新12态 vs 旧粗48态中最低12个L=0态 | {coarse['max_absolute_energy_error']:.3e} | {coarse['ground_energy']:.17f} |
| 新12态 vs 旧细64态中最低12个L=0态 | {fine['max_absolute_energy_error']:.3e} | {fine['ground_energy']:.17f} |

新最低能量为 `{new['energies_first12'][0]:.17f}`。共同窗口的重数序列均为 **1,2,1,3,2,1,2**。

新12态对应旧缓存原始全局行号 `1,2,3,4,6,7,8,15,16,18,19,20`。旧表中间夹有L=2等其他偶L态，不能把两份表的原始前12行直接逐行相减。

上表以新第一组为主；新第二组对旧粗/细缓存的最大差分别为 `{coarse['all_new_solver_runs_max_error']['p24_ncv192']:.3e}` / `{fine['all_new_solver_runs_max_error']['p24_ncv192']:.3e}`，也通过。

| 新谱E（同簇代表） | 旧细谱E（同簇代表） | 簇内最大差 | 重数 | 旧缓存C₂标签 |
|---:|---:|---:|---:|---:|
'''
index=0
for multiplicity in fine['multiplicities']:
    entries=fine['old_L0_levels'][index:index+multiplicity]
    newes=new['energies_first12'][index:index+multiplicity]
    error=max(abs(a-b['energy']) for a,b in zip(newes,entries))
    text+=f'| {newes[0]:.15f} | {entries[0]["energy"]:.15f} | {error:.3e} | {multiplicity} | {round(entries[0]["c2"])} |\n'
    index+=multiplicity
text+=f'''
旧第13个L=0态能量为 `{fine['next_old_L0_energy']:.15f}`，与第12态的间隔为 `{fine['boundary_gap']:.12f}`，远大于数值容差；共同窗口最后一个二重簇没有被旧数据截断。

旧细缓存中所比较12态的最大H/L²/C₂残差分别为 `{fine['matched_max_h_residual']:.3e}`、`{fine['matched_max_l2_residual']:.3e}`、`{fine['matched_max_c2_residual']:.3e}`。这些是旧生产者保存的残差，本次没有加载旧本征向量重新计算它们。旧细缓存更高能的部分标签残差较大，未混入这里的12态比较。

**这次可以确认共同低能窗口的绝对能量和重数一致，证据强于先前只比较三个由标度量反推的能隙。** C₂列来自旧缓存；新代码尚未独立测量新本征态的C₂。由于基底不同，本次未比较本征向量重叠，也未验证新旧OPE、K²投影或全部谱。

## 5. 来源与完整性边界

`remote_old_labels.json` 保留原始TOML头、逐态标签、完成标记、读取偏移和提取字节哈希；`comparison.json` 保留逐态差值、旧全局索引与残差。粗缓存的完成标记SHA、文件大小及声明数据SHA与以前已审阅的merged-cache回执相同；细缓存按完成标记、身份和长度核对。

本次没有重新扫描21.6/27.7 GB文件的全量SHA，也没有读取其中本征向量。因而“旧原始缓存标签已核对”不等同于“本次重新完成了所有旧数据载荷的完整性校验”。远程仅作读取，没有提交新作业、覆盖缓存或改动旧结果。

旧文件路径：
'''
for entry in c['comparisons']:text+='\n- `'+entry['path']+'`\n'
(R/'REPORT.md').write_text(text,encoding='utf-8')
