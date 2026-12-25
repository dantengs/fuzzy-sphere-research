import json, statistics, tomllib
from pathlib import Path
p=Path(__file__).resolve().parent
d=tomllib.loads((p/'n8_results_verified/comparison.toml').read_text())
summary=[]
for name in ['singlet','vector','tensor']:
    for nev in [8,48]:
        r={'target':name,'nev':nev}
        for solver in ['block_ritz','arpack','arpack_merged']:
            rows=[x for x in d['runs'] if x['target']==name and x['nev']==nev and x['solver']==solver]
            r[solver]=statistics.median(x['seconds'] for x in rows)
            r[solver+'_actions']=rows[0]['matvecs_with_validation']
        r['solver_speedup']=r['block_ritz']/r['arpack']
        r['combined_speedup']=r['block_ritz']/r['arpack_merged']
        summary.append(r)
(p/'n8_summary.json').write_text(json.dumps(summary,indent=2))
lines=['# N8 ARPACK 求解器对照（2026-09-22）','',
'作业2708，EPYC9755同一节点、4物理核，Julia 1线程、BLAS 4线程。每项预热后测3次并轮换执行顺序，下表为中位数。', '',
'复用 N8 L2 C+ 的 singlet/vector/tensor 投影和 Hd/Hp，g=-0.8904。8态与48态的 maxspace/ncv 分别固定160/416；两个求解器相同外部残差标准。ARPACK 是 Arpack.jl 0.5.4 + 官方 Fortran Arpack_jll 3.5.2；未调用 FuzzifiED GetEigensystem。', '',
'|表示|态数|block_ritz 秒|ARPACK 秒（同作用）|ARPACK 秒（合并H）|仅换求解器加速|合计加速|',
'|---|---:|---:|---:|---:|---:|---:|']
for r in summary:
    lines.append(f"|{r['target']}|{r['nev']}|{r['block_ritz']:.4f}|{r['arpack']:.4f}|{r['arpack_merged']:.4f}|{r['solver_speedup']:.2f}×|{r['combined_speedup']:.2f}×|")
lines+=['','所有54次测算通过外部绝对残差≤2e-8、正交性≤1e-8、完整低能簇子空间比较；另以目标矩阵完整稠密对角化核对所求能量。',
f"全部测算最大绝对残差 {max(x['max_absolute_residual'] for x in d['runs']):.4g}，最大能量差 {max(x['energy_error'] for x in d['runs']):.4g}。",'',
'|表示|态数|block_ritz H作用次数|ARPACK H作用次数|','|---|---:|---:|---:|']
for r in summary: lines.append(f"|{r['target']}|{r['nev']}|{r['block_ritz_actions']}|{r['arpack_actions']}|")
lines+=['','次数含求解器出口外部H残差检查；ARPACK每轮与block_ritz每轮含不同数量的H作用，因此迭代次数不可直接比较。', '',
'对照进程82.90秒含编译、加载、预热、54次求解及稠密参考验证；累计CPU274.83秒，峰值RSS约0.986GiB。此峰值是整项联合测试的峰值，不能拆成各求解器峰值或据此宣称某求解器更省内存。', '',
'目标基已复用，未包含历史建基成本；这里证明求解器在已有目标矩阵上的一致性和性能，不新增证明SO(5)目标基完整性。N8小块加速不可直接外推N10。', '',
'默认新入口采用合并矩阵+ARPACK；SOLVER_ACTION_MODE=components可恢复Hd/Hp分别作用的ARPACK路径。原beta_v0.3.2保持不变。']
(p/'N8求解器对照报告.md').write_text('\n'.join(lines)+'\n',encoding='utf-8')
print(json.dumps(summary,indent=2))
