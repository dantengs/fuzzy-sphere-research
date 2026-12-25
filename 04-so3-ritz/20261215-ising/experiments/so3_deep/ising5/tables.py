"""Build descriptive tables from the current released score.json files only."""
import hashlib
import json
from pathlib import Path
import sys

HERE = Path(__file__).resolve().parent
MANIFEST = json.loads((HERE/'release_manifest.json').read_text(encoding='utf-8'))
ROOT = HERE.parents[2]/'scratch'/'ising5'/MANIFEST['run']


def datum(x):
    return f'{x:.6g}'


def show(n,score):
    names = score['names']
    outcome = []
    def line(txt=''):
        outcome.append(txt)
    def row(cells):
        line('| '+' | '.join(map(str,cells))+' |')
    def table(names):
        row(names)
        row(['---']*len(names))
    line(f"## N={n}")
    if not score:
        line("求解或参考任务未完成。该尺寸缺失，保留密文，不作推断。")
        return outcome
    audit = score['audit']
    line(f"""M=0 共 {audit['m0dim']} 个占据字，抽取 {audit['draws']} 行，实际出现 {audit['observed_words']} 个不同字。
M=1 共 {audit['m1dim']} 个占据字，抽取 {audit['draws1']} 行，实际出现 {audit['observed_words1']} 个不同字。
最大矩阵容差占比 {max(audit['max_over_tolerance'].values()):.4g}。度量矩阵最小本征值比 {score['limits'][0]:.4g}，白化本征方程绝对残差最大 {score['limits'][2]:.4g}。""")
    line()
    table(['扇区','0+','0−','2+','1−','1+','3+','2−'])
    for head,record in zip(('完整重数','A 列数','B 列数'),[audit['dims'],*audit['widths']]):
        row([head,*record])
    line()
    line('### 归属和验收')
    line()
    table(['检查','MC A 未过次数','MC B 未过次数','S A','S B','ED'])
    for flag,count in score['failed_solves'].items():
        row([flag,*count,*['通过' if src['flags'][flag] else '未过'
                        for src in [*score['detail_trial'],score['detail_ed']]]])
    line()
    for head,info in zip(('MC A','MC B','S A','S B','ED'),
                         [*score['detail_mc'],*score['detail_trial'],score['detail_ed']]):
        line(f"**{head}**　允许降能行 {info['lower_rows']}，活跃行 {info['active_rows']}，结构性零模下限 {info['structural_nullity']}。1、2、3 三个目标的前沿余量为 {', '.join(map(datum,info['frontier']))}。")
        line()
        if info['flags']['mode'] and info['flags']['calibration']:
            line(f"投影模式两根占比 {', '.join(map(datum,info['mode2']))}。维数展宽 {datum(info['spread'])}。")
            line()
        else:
            line('投影模式缺失或校准未识别，相关占位量不作物理解释。')
            line()
        if 'full_guard' in info:
            full=info['full_guard']
            line(f"全空间残差保护间隔 {', '.join(map(datum,full['bounds']))}，对应 Q 两本征值 {', '.join(map(datum,full['q']))}。")
            line()
    line('### 数值与逐项检查')
    line()
    for j,label in enumerate(('A','B')):
        line(f'**{label} 档**')
        line()
        table(['量','MC','SE','同时半宽','偏差','复本 1','复本 2','S','ED','未过项'])
        failed = score['failed_solves']
        flags = score['detail_mc'][j]['flags']
        for i,key in enumerate(names):
            errors=[]
            for test,state in score['checks'].items():
                item=state[j] if isinstance(state[0],list) else state
                if not item[i]:
                    errors.append(test)
            nums=[score['mc'][0][j][i],score['se'][0][j][i],score['w'][j][i],
                  score['bias'][0][j][i],score['mc'][1][j][i],score['mc'][2][j][i],
                  score['trial'][j][i],score['ref'][i]]
            vals=list(map(datum,nums))
            if key in ('Dp','shift','gain','Fp'):
                if failed['mode'][j] or failed['calibration'][j]:
                    vals[1:4] = ['不可验收']*3
                    if not flags['mode'] or not flags['calibration']:
                        vals[0]='缺失'
                for k,info in enumerate([score['detail_trial'][j],score['detail_ed']]):
                    if not info['flags']['mode'] or not info['flags']['calibration']:
                        vals[6+k]='缺失'
            row([key,*vals,', '.join(errors) or '—'])
        line()
    return outcome


def main():
    lines = ["# Ising 5　各尺寸完整对照（含已揭盲结果）","",
        "仅取本轮锁定后通过机器复核的分项。A 为浅档，B 为主档，S 为同试探空间确定性求和，ED 为独立精确对角化。SE 是删一块标准误。所有数值均为有限球量。各档 259 次检查含合并、两复本各自的全样本与删块求解。校准或模式缺失涉及的派生数值均为占位，不作估计。","",
        "E、g、D 分别表示能量、相对真空能隙和有效维数。s、e、t、t2、ds、de 依次对应 σ、ε、偶张量第一根、第二根、两者标量父态的一级向量候选。Dp 是投影再对角化最低根，shift 是 Dp−Dt，gain 是到 3 的绝对偏差减少量。P1、P2 是主态投影权重，F1、F2 是 ε 二级张量像权重，Fp 是该像与再对角化最低模式的重叠平方。qlow、qhigh 为 Q 两本征值，qij 是第 i 个角动量通道对第 j 根的对角贡献。Pe、Ps、Pdse、Pdee 是 ε、σ、dσ、dε 的主空间权重。Fde、Fds 是一级像权重，Dfamily 是二级张量像的平均维数。vac 是真空像的完整模方。","",
        "interval 是 MC−S，precision 是区间宽度，replica 是复本差，bias 是偏差，paired 是深度差与 S 的差，truncation 是 S−ED，stable 是 S 的深度稳定性，total 是总精度。详见[冻结方案](plan.md)。",""]
    for n,pin in MANIFEST['scores'].items():
        score=None
        if pin:
            raw=(ROOT/'released'/f'audit{n}'/'score.json').read_bytes()
            if hashlib.sha256(raw).hexdigest()!=pin:
                raise ValueError('score digest mismatch')
            score=json.loads(raw)
        lines.extend(show(n,score))
    with (HERE/'TABLES.md').open('x',encoding='utf-8',newline='\n') as f:
        f.write('\n'.join(lines).strip()+'\n')


if __name__=='__main__':
    main()
