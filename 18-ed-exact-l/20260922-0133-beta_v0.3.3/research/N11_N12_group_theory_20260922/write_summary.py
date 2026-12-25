from pathlib import Path
import csv,json,hashlib,tomllib
HERE=Path(__file__).resolve().parent
d=json.loads((HERE/'foundation_counts.json').read_text(encoding='utf-8'))
rows=[]
for case in d['cases']:
    for r in case['sectors']:rows.append(dict(N=case['N'],**r))
fields=list(dict.fromkeys(k for r in rows for k in r))
with (HERE/'expected_sector_tables.csv').open('w',encoding='utf-8-sig',newline='') as f:
    w=csv.DictWriter(f,fieldnames=fields);w.writeheader();w.writerows(rows)
manifest=dict(remote_root='/nfs/work/researcher/alpha_0.1.0_memory/arpack_solver_20260922/group_n11_n12',
              jobs={'N11':2713,'N12_initial_failed':2714,'N12_robust_retry':2716,'N11_trace_audit':2717,'N12_trace_audit':2718},
              output_directories={'N11':'N11','N12':'N12_retry1'},
              allocation_per_job=dict(cpus=32,memory='128G',wall_limit='45min'),
              source_files=[dict(path=p.name,sha256=hashlib.sha256(p.read_bytes()).hexdigest())
                            for p in HERE.iterdir() if p.suffix in ('.jl','.py','.sbatch')],
              no_H=True,no_full_SO5_basis=True)
(HERE/'submission.json').write_text(json.dumps(manifest,indent=2)+'\n',encoding='utf-8')
lines=['# N11/N12 群论计算基础','',
       '精确表示计数复用已保存的 N9–N12 整数字符与 Mathematica 交叉核验产物；本轮对仍存在的清单文件重新核验 SHA256，并用独立单味占据枚举、局部 SU(2) 核维数和 Kostant 分支计算逐扇区交叉核验。旧清单中未随快照保存的 mathematica.log 已明确记录，不影响读取的计数/验证 JSON。','',
       '所有 L=0,1,2 的 SO(5) 表示维数仍保存在原 all_blocks 全表。本轮新增数值结构覆盖与 N10 流程一致的 scalar、descendant、stress、vector 四个目标扇区。下表是完整目标 SO(5) 副本空间维数和局部中间空间维数，不是低能状态数。','',
       '| N | 扇区 | 最终目标维数 | 局部 SO(4) 源维数 | C/X 后中间维数预测 |','|---|---|---:|---:|---:|']
for r in rows:lines.append(f"| {r['N']} | {r['sector']} | {r['exact_final_target_dimension']:,} | {r['local_source_dimension']:,} | {r.get('predicted_C_X_intermediate_dimension','待结构化字符计算')} |")
lines+=['','两个集群任务独立计算 N11/N12 的局部 Q、未截断根因子和结构化 C/X 字符。N11 为 2713；N12 初次 2714 在 LAPACK gesdd 失败，保留失败日志后以 2716 写入独立 retry1 目录。每任务 32 核、128 GiB、45 分钟上限，输出逐阶段保存。未构建全局 SO(5) 核、哈密顿量或能谱。','',
        'N12 仅对有限元素矩阵的 gesdd 失败增加 QRIteration SVD 回退；局部 rank、root residual、Gram 误差阈值均未放宽。实际使用的回退键和矩阵大小保存在 coefficients.svd_fallbacks。','',
        '已验证局部整数维数/Kostant 分支一致；浮点 Q、根因子及字符的完成状态需以下载的 foundation_summary.toml 为准。局部根核、字符中间基不是最终完整 SO(5) 基。','',
        '来源与复现：foundation_counts.py/json、expected_sector_tables.csv、local_coefficients.jl、run_foundations.jl、run_foundations.sbatch、submission.json。大系数产物保存在 submission.json 指向的集群目录，不复制既有 N10 数据。']
for N in (11,12):
    path=HERE/f'N{N}_reports/foundation_summary.toml'
    if not path.exists():continue
    r=tomllib.loads(path.read_text(encoding='utf-8'));c=r.get('coefficients',{})
    lines+=['',f'## N{N} 本轮保存证据','',f"状态：{r.get('status','仅部分阶段完成；以已保存键为准')}。",
            f"局部 Q：{c.get('block_count','未完成')} 块；最大 root residual={c.get('max_root_residual','未测')}；最大 Gram 误差={c.get('max_orthogonality','未测')}。"]
    for name in ('singlet_L0','singlet_L1','singlet_L2','vector_L0'):
        b=r.get('characters_'+name)
        if b:lines.append(f"- {name}：C/X 中间维数 {b['character_dimension']:,}；roundtrip {b['roundtrip_residual']:.3g}；C/X residual 最大 {max(b['C_character_residual'],b['X_character_residual']):.3g}。")
    audit=HERE/f'N{N}_reports/singlet_root_trace_audit.toml'
    if audit.exists():
        a=tomllib.loads(audit.read_text(encoding='utf-8'))
        lines+=['',f"独立 singlet 根 Frobenius 迹核验：{len(a['cases'])} 个 L 扇区通过，最大相对误差 {max(v['relative_error'] for v in a['cases']):.3g}；每个根因子文件 SHA256 已记录。此迹核验不替代逐元素 CAR/相位核验或根核完备性。"]
def payload_size(x):
    return f'{x/2**40:.3f} TiB' if x>=2**40 else f'{x/2**30:.3f} GiB'
estimates=[]
lines+=['','## 后续稠密提取的存储下界估计','',
        '以下是 Float64 数组的理论数据载荷，不是本轮测得的分配、RSS 或峰值。本轮没有构建这些数组。令 n 为 C/X 后中间空间维数、r 为完整目标 SO(5) 副本空间维数，则一个显式稠密 W 需 8nr 字节；Hd、Hp 各需 8r² 字节，两项合计 16r²。随机草图/guard、正交化副本、作用缓存、工作区及对象开销均未计入，实际峰值可能更大。','',
        '| N | 扇区 | n | r | 单份 W | Hd/Hp 每项 | Hd+Hp |','|---|---|---:|---:|---:|---:|---:|']
for row in rows:
    N=row['N'];r=row['exact_final_target_dimension'];n=row.get('predicted_C_X_intermediate_dimension')
    p=HERE/f'N{N}_reports/foundation_summary.toml'
    if p.exists():
        s=tomllib.loads(p.read_text(encoding='utf-8'))
        b=s.get(f"characters_{row['representation']}_L{row['L']}")
        if b:n=b['character_dimension']
    if n is None:continue
    w=8*n*r;h=8*r*r
    estimates.append(dict(N=N,sector=row['sector'],character_dimension=n,target_rank=r,
                          dense_W_bytes=w,dense_Hd_bytes=h,dense_Hp_bytes=h,dense_Hd_Hp_bytes=2*h,
                          status='THEORETICAL_FLOAT64_PAYLOAD_NOT_ALLOCATED'))
    lines.append(f"| {N} | {row['sector']} | {n:,} | {r:,} | {payload_size(w)} | {payload_size(h)} | {payload_size(2*h)} |")
if estimates:
    with (HERE/'dense_storage_estimates.csv').open('w',encoding='utf-8-sig',newline='') as f:
        w=csv.DictWriter(f,fieldnames=list(estimates[0]));w.writeheader();w.writerows(estimates)
(HERE/'N11_N12群论基础.md').write_text('\n'.join(lines)+'\n',encoding='utf-8')
