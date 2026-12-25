from pathlib import Path
import json,tomllib
ROOT=Path(__file__).resolve().parent
s=json.loads((ROOT/'results/n10_acceptance.json').read_text(encoding='utf8'))
r=tomllib.loads((ROOT/'results/n10_spectrum.toml').read_text(encoding='utf8'))
monitor=json.loads((ROOT/'results/n10_spectrum.supervisor.json').read_text(encoding='utf8'))
assert s['status']=='passed'
rows=[]
for energy in s['energies_first12']:
    if rows and abs(rows[-1][0]-energy)<1e-8:rows[-1][1]+=1
    else:rows.append([energy,1])
text=f'''# 真实 n=10 计算结果：o5_v0.0.4

日期：2026-10-04。**本次实际完成619,436维目标块的两组最低12态求解、直接残差检查和本征态保存。** 结果不是由旧缓存替代，也不是由小 n 外推。

目标为六味 ordinary O5 vector model，`Ne=Norb=10, R²=10, L=Q1=Q2=0, Nv even`。这是含多个SO(5)表示的目标块，尚未预先固定R；下列最低能量是该块的最低能量。

## 保持原耦合，并核实历史调优证据

`H=H_density−0.197 H_gradient−0.0985 H_field`。

本次严格保持 `U1=0.197, h1=-0.0985`。重新核对历史原始扫描，确认该点是N=6的25点网格、N=7的15点网格各自 `cost_full` 的两轴内部最低点。该目标使用外部phi/S/T2参考值；准确含义为“沿用N=6/7历史target-informed网格调优共同点”。**没有声称N=10重新调优、连续参数最优或临界CFT已经独立验收。** 完整目标函数、全部网格行和模型归一化映射见 `coupling_audit.md/json`。

## 实际最低12态

能量以代码的原始Hamiltonian归一化给出。重数为当前固定Cartan块内的数目，不能当作完整SO(5)表示维数。

| E | E−E₀ | 本块重数 |
|---:|---:|---:|
'''
for e,m in rows:text+=f'| {e:.12f} | {e-s["energies_first12"][0]:.12f} | {m} |\n'
text+='''
## 收敛与交叉检查

两组初值不同，分别使用block/ncv=16/128和24/192；容差1e-10。每组都对返回本征态使用串行prepared H直接验残差，第一组另用冻结CompOperator验证最低态。结果如下。

| 配置 | 纯eigsolve时间 | 返回态最大H残差 | 正交性误差 |
|---|---:|---:|---:|
'''
for key in ('p16_ncv128','p24_ncv192'):
    v=s['solver_runs'][key]
    text+=f'| {key} | {v["solver_seconds"]:.2f} s | {max(v["serial_H_residuals"]):.3e} | {v["orthogonality_error"]:.3e} |\n'
text+=f'''
最低12能量的最大配置差为 **{s['lowest12_stability_error']:.3e}**；冻结内核的最低态残差 **{s['frozen_ground_state_H_residual']:.3e}**。为避免边界切断简并簇，子空间比较使用前{r['span_check_states']}态，最小重叠奇异值 `{r['span_min_singular_value']:.16f}`。双配置稳定和残差不是独立的全谱完备性证明。

另与独立历史普通O5固定点记录比较相对裸能隙；旧CSV未给每态残差，且本轮没有重新测C2，所以表中标签仅沿用旧记录，匹配按能量完成：

| 旧记录标签 | 旧裸能隙 | 新谱最近能隙 | 差值 |
|---|---:|---:|---:|
'''
for key,v in s['legacy_gap_sanity'].items():
    text+=f'| {key} | {v["historical_gap"]:.12f} | {v["nearest_computed_gap"]:.12f} | {v["absolute_difference"]:.3e} |\n'
text+=f'''
## 时间与内存

- 总进程墙钟 **{s['wall_seconds']:.2f} s**，包含启动/导入、两次求解、校验和保存；导入后为{s['elapsed_seconds_after_imports']:.2f} s。
- 实际峰值工作集 **{s['peak_rss_gib']:.3f} GiB**；监督采样的峰值提交量指标 **{max(x.get('peak_pagefile_bytes',0) for x in monitor['samples'])/2**30:.3f} GiB**。提交量不是实际换页文件占用。
- 局域native阶段请求8线程，BLAS=1；matvec短程实测选择{s['selected_workers']}个worker。

| matvec workers | 平均单次时间 |
|---:|---:|
'''
for w in sorted(s['matvec_profile_seconds'],key=int):
    t=s['matvec_profile_seconds'][w];text+=f'| {w} | {t:.6f} s |\n'
text+='''
| 构造阶段 | 时间 | 阶段结束时累计峰值工作集 |
|---|---:|---:|
'''
for key in ('model','pruned_segment_basis','composite_basis','segment_operators','cached_composite_operator','prepare_action','prepare_threaded_action'):
    v=r['stages'][key];text+=f'| {key} | {v["seconds"]:.2f} s | {v["peak_rss_bytes"]/2**30:.3f} GiB |\n'
text+='''
上一版n=10止于局域算符、没有完成求谱，故不能把其失败半程峰值与本次全流程直接换算成内存下降百分比。局域精确剪枝、装配缓存和线程数同时变化，也不能把总速度收益全部归因于单一改动。代码沿用冻结库的9j筛选阈值；本轮没有对全部高能态进行阈值敏感性普查。

## 保存的可复核结果

`results/n10_spectrum.toml` 为完整阶段/数值回执；`.supervisor.json` 为采样记录；`n10_acceptance.json` 包含最终验收和历史能隙核对。两个 `.jls` 文件保存各组本征向量及实际耦合基底，用同版本FuzzifiED/Julia环境读取；SHA在回执中。大文件保留本地，未纳入Git。

本次还完成N8集成回归：保持10442维，最低12态与v0.0.3相差不超过3e-15；全部角动量矩阵与冻结装配逐UInt64相等。原物理Hamiltonian未改变。
'''
(ROOT/'RESULTS.md').write_text(text,encoding='utf8')
with (ROOT/'RESULTS.md').open('a',encoding='utf8') as out:
    out.write('\n实际本地状态文件：\n\n')
    for key in ('p16_ncv128','p24_ncv192'):
        artifact=Path(s['solver_runs'][key]['state_artifact'])
        out.write(f'- [{artifact.name}](<{artifact.as_posix()}>)（{artifact.stat().st_size:,}字节）。\n')
