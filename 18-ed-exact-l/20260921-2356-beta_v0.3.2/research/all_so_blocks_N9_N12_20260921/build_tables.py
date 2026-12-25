"""Complete SU(2) x Sp(4) multiplicity blocks, with optional C parity split.
Uses fresh integer exterior-power counts and a full C-inserted weight character.
No Hamiltonian, basis construction, or floating-point rank decisions.
"""
from pathlib import Path
from collections import Counter
import importlib.util
import hashlib
import json
import csv
import math
import time
import tomllib

HERE = Path(__file__).resolve().parent
prior = HERE.parent/'stress_singlet_dimensions_20260921/count_dimensions.py'
spec = importlib.util.spec_from_file_location('stress_count_source', prior)
support = importlib.util.module_from_spec(spec)
spec.loader.exec_module(support)
trace = support.trace
denominator = support.denominator

def dim(a,b):
    return (a-b+1)*(b+1)*(a+2)*(a+b+3)//6

def c_weights(n):
    """Signed trace on every weight, from C-fixed alternating cycle occupations."""
    generators = trace.dqcp_generators(n)
    c = trace.compose(generators[0],generators[4])
    weights = trace.mode_weights(n)
    base,deltas,variables = trace.particle_hole_patterns(c,weights)
    cycles = trace.permutation_cycles(c.perm)
    masks = tuple(sum(1<<i for i in cycle) for cycle in cycles)
    analytic = trace.phase_polynomial_analytic(c,base,variables)
    sampled = trace.phase_polynomial_sampled(c,base,masks)
    assert analytic == sampled
    constant,linear,quadratic = analytic
    assert not any(quadratic), 'C phase must factor before using product DP'
    character = Counter({(0,0,0):(-1)**constant})
    for k,cycle in enumerate(cycles):
        zero = tuple(sum(weights[i][axis] for i in cycle[1::2]) for axis in (1,2,3))
        one = tuple(sum(weights[i][axis] for i in cycle[::2]) for axis in (1,2,3))
        sign = (-1)**(linear>>k&1)
        updated = Counter()
        for (m,a,b),v in character.items():
            updated[m+zero[0],a+zero[1],b+zero[2]] += v
            updated[m+one[0],a+one[1],b+one[2]] += sign*v
        character = Counter({key:value for key,value in updated.items() if value})
    return character

def c_multiplicity(character,L,a,b):
    return sum(sign*(character[2*L,a+x,b+y]-character[2*L+2,a+x,b+y])
               for (x,y),sign in denominator.items())

def main():
    rows, summaries, checks = [], [], []
    for n in (9,10,11,12):
        started = time.perf_counter()
        data = tomllib.loads((HERE/'fresh_characters'/f'dimensions_N{n}.toml').read_text())
        character = c_weights(n)
        original = {(r['L'],*r['highest_weight']):r['multiplicity'] for r in data['all_irreps']}
        c_reconstruction = Counter()
        total_reconstruction = 0
        nrows = []
        for L in range(n*n//2+1):
            c_trace_L = 0
            for a in range(n+1):
                for b in range(a+1):
                    m = original.get((L,a,b),0)
                    ct = c_multiplicity(character,L,a,b)
                    assert (m+ct)%2 == 0 and abs(ct)<=m, (n,L,a,b,m,ct)
                    plus,minus = (m+ct)//2,(m-ct)//2
                    d = dim(a,b)
                    c_trace_L += d*ct
                    total_reconstruction += (2*L+1)*d*m
                    if L<=2 and m:
                        nrows.append({'N':n,'L':L,'highest_weight_a':a,'highest_weight_b':b,
                          'Sp4_Dynkin_p':a-b,'Sp4_Dynkin_q':b,
                          'SO5_irrep_dimension':d,'SO_only_matrix_dimension':m,
                          'C_trace_in_multiplicity_space':ct,'C_plus_matrix_dimension':plus,
                          'C_minus_matrix_dimension':minus,
                          'P_plus_matrix_dimension':plus if L%2==0 else minus,
                          'P_minus_matrix_dimension':minus if L%2==0 else plus})
            observed = sum(v for (m,a,b),v in character.items() if m==2*L) - sum(v for (m,a,b),v in character.items() if m==2*L+2)
            assert c_trace_L == observed, (n,L,c_trace_L,observed)
            c_reconstruction[L] = c_trace_L
        assert total_reconstruction == math.comb(4*n,2*n)
        assert sum((2*L+1)*v for L,v in c_reconstruction.items()) == sum(character.values())
        rows.extend(nrows)
        for L in (0,1,2):
            selected = [r for r in nrows if r['L']==L]
            largest = max(selected,key=lambda r:r['SO_only_matrix_dimension'])
            largest_c = max(selected,key=lambda r:max(r['C_plus_matrix_dimension'],r['C_minus_matrix_dimension']))
            summaries.append({'N':n,'L':L,'irreps_present':len(selected),
              'nonzero_C_blocks':sum((r['C_plus_matrix_dimension']>0)+(r['C_minus_matrix_dimension']>0) for r in selected),
              'dimension_at_fixed_M_all_internal_weights':sum(r['SO5_irrep_dimension']*r['SO_only_matrix_dimension'] for r in selected),
              'sum_SO_matrix_dimensions':sum(r['SO_only_matrix_dimension'] for r in selected),
              'largest_SO_block':largest,
              'largest_C_block_dimension':max(largest_c['C_plus_matrix_dimension'],largest_c['C_minus_matrix_dimension']),
              'largest_C_block_irrep':[largest_c['highest_weight_a'],largest_c['highest_weight_b']]})
        checks.append({'N':n,'full_Fock_dimension':str(total_reconstruction),
          'all_L_C_character_closure':True,'all_C_multiplicities_nonnegative_integers':True,
          'C_phase_two_implementations_agree':True,'seconds':time.perf_counter()-started})
        print(checks[-1],flush=True)
    for n,want in ((9,5863),(10,38579)):
        got = next(r['C_plus_matrix_dimension'] for r in rows if r['N']==n and r['L']==2 and r['highest_weight_a']==r['highest_weight_b']==0)
        assert got==want
    payload = {'convention':'highest weight (a,b) in Sp4 orthogonal spinor-weight coordinates; Dynkin=(a-b,b)',
      'scope':'All nonzero SO(5) irreps at L=0,1,2, half filling; both C parities also supplied',
      'rows':rows,'summaries':summaries,'checks':checks,
      'signed_trace_source':str(support.SOURCE),'signed_trace_source_sha256':hashlib.sha256(support.SOURCE.read_bytes()).hexdigest()}
    (HERE/'all_blocks.json').write_text(json.dumps(payload,indent=2)+'\n')
    with (HERE/'all_blocks.csv').open('w',newline='',encoding='utf-8-sig') as handle:
        writer=csv.DictWriter(handle,fieldnames=list(rows[0]));writer.writeheader();writer.writerows(rows)
    write_report(payload)

def fmt(number):
    return f'{number:,}'

def write_report(data):
    lines = ['# N9–N12：L=0、1、2的全部SO(5)投影矩阵维数','',
      '日期：2026-09-21。半填充Ne=2N，轨道j=(N−1)/2。精确整数群论计数，没有H装配或本征求解。','',
      '每个数字m表示需要求解的m×m哈密顿矩阵，已经消除轨道和内部表示分量的等价重复。SO(5)表示维数d不是哈密顿矩阵维数。','',
      '`H = direct_sum_(L,lambda) [ I_(2L+1) tensor I_d(lambda) tensor h_(L,lambda) ]`。','',
      '主表列出仅按SO(3)×SO(5)分解的矩阵维数m。随后提供C+与C−的进一步分块，因此不遗漏任一粒子空穴字符。','',
      '内部最高权写作(a,b)，a≥b≥0，采用spinor权(±1,0),(0,±1)约定；Sp(4) Dynkin标签为(a−b,b)。d=(a−b+1)(b+1)(a+2)(a+b+3)/6。','',
      '(0,0)为singlet，(1,1)为5维vector，(2,0)为10维adjoint，(2,2)为14维对称无迹表示。同维数但不同标签不可合并。','',
      '所有零块记作0；每个N列出在所请求三个L中至少出现一次的全部表示，没有只选常见的小表示。','',
      '## 规模概览','',
      '| N | L | 非零SO(5)表示数 | 最大SO块 | 最大块最高权 | 加C后最大块 | 非零C块数 |',
      '|---|---:|---:|---:|---|---:|---:|']
    for s in data['summaries']:
        r=s['largest_SO_block']
        lines.append(f"| {s['N']} | {s['L']} | {s['irreps_present']} | {fmt(r['SO_only_matrix_dimension'])} | ({r['highest_weight_a']},{r['highest_weight_b']}) | {fmt(s['largest_C_block_dimension'])} | {s['nonzero_C_blocks']} |")
    for n in (9,10,11,12):
        selected=[r for r in data['rows'] if r['N']==n]
        labels=sorted({(r['highest_weight_a'],r['highest_weight_b']) for r in selected})
        lookup={(r['L'],r['highest_weight_a'],r['highest_weight_b']):r for r in selected}
        lines.extend(['',f'## N={n}：仅SO(3)×SO(5)分解','',
          '| SO(5)最高权(a,b) | 表示维数d | L=0矩阵维数 | L=1矩阵维数 | L=2矩阵维数 |',
          '|---|---:|---:|---:|---:|'])
        for a,b in labels:
            values=[lookup.get((L,a,b),{}).get('SO_only_matrix_dimension',0) for L in (0,1,2)]
            lines.append(f'| ({a},{b}) | {dim(a,b)} | '+ ' | '.join(map(fmt,values))+' |')
        lines.extend(['',f'### N={n}：再按C字符分解','',
          '每格写作 **C+ / C−**；二者之和等于上表。M=0时物理粒子空穴P=C(−1)^L；因此固定P+时，L0/L2取左数，L1取右数。','',
          '| SO(5)最高权(a,b) | L=0：C+ / C− | L=1：C+ / C− | L=2：C+ / C− |',
          '|---|---:|---:|---:|'])
        for a,b in labels:
            cells=[]
            for L in (0,1,2):
                r=lookup.get((L,a,b),{})
                cells.append(fmt(r.get('C_plus_matrix_dimension',0))+' / '+fmt(r.get('C_minus_matrix_dimension',0)))
            lines.append(f'| ({a},{b}) | '+' | '.join(cells)+' |')
    lines.extend(['','## 口径与验证','',
      '不能把这些数与q00/W+++ compact空间逐项直接相减：q00及内部离散字符只选择SO(5)表示中的部分分量；一个表示可能有多个零权分量，也可能不含指定字符。完整SO(5)分解消除的是这些等价表示分量，留下副本空间。X1/X2/X是SO(5)内部变换，不会在固定SO(5)不可约表示的副本矩阵上再产生独立分块。C则与SO(3)和SO(5)对易，确实可进一步拆分副本空间。','',
      '重新运行dimensions.jl，以费米外幂整数权重动态规划及SU(2)/Sp(4) Weyl分母提取全部L的重数。每个L按表示维数重建权重空间，并检验总数Σ(2L+1)d m=binomial(4N,2N)。','',
      'C插入字符由真实粒子空穴置换的不动配置与费米符号精确计算；解析相位与单/双翻转提取相位一致。对全部L和全部允许最高权提取t=Tr C，验证m±=(m±t)/2为非负整数，并逐L重建C迹。','',
      '全Fock维数：N9=9,075,135,300；N10=137,846,528,820；N11=2,104,098,963,720；N12=32,247,603,683,100。这些不是最终矩阵维数。','',
      '本地Mathematica14.3以单味占据生成多项式的乘积独立构造多体字符，核验全部870个标签位置（包括零块）的SO重数和C迹，逐项精确一致。共有459个非零SO块，进一步按C分为873个非零块。所有C+、C−计数均为非负整数。','',
      '文件：fresh_characters/保存新运行的全表示计数；all_blocks.json/csv保存每个矩阵维数与C/P标签；build_tables.py保存推导流程。verify_all.wls及mathematica_verification.json保存Mathematica交叉核验；mathematica_N*.json保存含零项的逐标签结果。','',
      '维数计算不构造投影系数或H，不证明N11/N12求谱已可行。最大块随N明显增长；不能将维数比直接写成耗时加速比。',''])
    (HERE/'全部SO投影矩阵维数.md').write_text('\n'.join(lines),encoding='utf-8')

if __name__=='__main__':
    main()
