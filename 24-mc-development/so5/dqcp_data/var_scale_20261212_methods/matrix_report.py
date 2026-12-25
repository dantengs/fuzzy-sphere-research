"""Render all fits, including failures, and verify a direct reconstruction for every window."""
from pathlib import Path
from collections import Counter
import hashlib
import json
import numpy as np

here = Path(__file__).resolve().parent
data = json.loads((here/'matrix_results.json').read_text(encoding='utf8'))
assert hashlib.sha256((here/'matrix_fit.py').read_bytes()).hexdigest() == data['script_sha256']
assert len(data['results']) == 16
s = [r"""# 双算符实对称矩阵的多态谱拟合

在本目录运行 `python -B matrix_fit.py` 和 `python -B matrix_report.py`。依据相邻目录 `var_scale_20261212/new{8,12}.npz`，只读 id、weight 与四个矩阵通道。历史分析已存在，当前流程未读 ED，不能宣称全研究盲测。JSON 保留版本、输入与代码 SHA-256、训练及验证各初值求解状态、逐删组结果。

## 统一约定

- 训练取 id % 3 = 0，两个尺寸分别 128、256 条，验证为余下的 256、512 条。每条链的三个块先求和，矩阵取实部并对称化，按时间依次排 00、01、11。全体分子除以全体权重和，直接使用文件中的带权分子。假设链之间独立。步长 0.04，全窗从 0.04 到末点（0.80、1.00），变窗只去掉前两点。
- 各尺寸各通道分别拟合 $C(t)=D[\sum_k v_k v_k^T \exp(-E_k(t-t_{\min}))]D$。D 对角元为训练组首个窗内点相应对角元的平方根。两或三态，各能量在三个元素间共享，每个外积实对称半正定且至多秩一。能量限制在 $[0,2/0.04]$，求解后按能量排序。$E_0$ 指拟合中最低能量，未证明为物理最低态。表中能量取倒时间单位，无额外尺度换算。
- 训练比值的单链线性影响量 $u_i=(N_i-w_i C)/\bar w$ 在 D 归一化后给出跨时间与矩阵元的样本协方差 S。验证拟合固定 $V=(0.9 S+0.1\,\mathrm{diag}(S))/n_{val}$，最小化 $Q=r^T V^{-1} r$。训练首点与其后第 4 点的广义特征分解生成种子，二态两组、三态六组，验证再加入训练最优点。各删组使用验证全样本和训练最优点作为两个初值。保留 Q 最小解及其求解状态，评估上限 300 次。局部多起点无法保证全局最小。
- 验证链按 id 排序，均分 32 组，每删 8 或 16 条整链重算比值与拟合，固定训练和拟合度量。SE 为 $\sqrt{31/32\sum_g(E_{(-g)}-\bar E_{(-)})^2}$，中心值取全验证拟合。两窗差用相同删组配对。与逐链 jackknife 不同，只有 32 个重复值。误差未包含重训权重、谱截断或链间相关。删组最优解有未收敛时 SE 标为缺失，JSON 的 raw 仅留诊断，绝不剔除不良重复后缩小误差。
- 收缩后 Q/自由度不能按标准卡方解释。用验证组未收缩的影响协方差 $S_v$ 和白化矩阵 W 计算局部噪声参照，P 将白化残差投影到白化雅可比列空间的正交补，$A=PWS_v W^T P/n_{val}$，$Z_Q=(Q-\mathrm{tr} A)/\sqrt{2\mathrm{tr}(A^2)}$。只作为局部线性高斯近似诊断，边界或弱可识别时更需谨慎，未做显著性或多重检验校准。
- 统一预警项为 misfit（$Z_Q>3$ 或 Q/自由度 >2）、window（窗差绝对值超 2 个配对 SE）、wide（原始删组 SE 超 E0 的 25%）、solver（未收敛）、boundary（任一能量距界小于 0.01）、rank（相邻能量差小于 0.01、某态归一化后首点迹份额低于 0.1% 或雅可比最小与最大奇异值比低于 $10^{-7}$）、branch（Q 差不超过 1 的另一初值给出 E0 差大于 0.1）、jk（任一删组最优解有 solver、boundary、rank 或 branch）。若删组失效，wide 或 window 仅为附带诊断。预警不能通过平均消除。空白预警表示本筛查未报警，不能据此确认物理态归属。

## 两窗逐项对照

各项均为验证组。差取变窗减全窗。下表中的 ± 为条件统计误差，预警项保留作诊断。

|尺寸|通道|态数|全窗 E0|变窗 E0|配对差|两窗合并预警|
|---|---|---|---|---|---|---|"""]


def stat(value, err):
    return f"{value:.5f} ± {err:.5f}" if err is not None else f"{value:.5f}（SE 缺失）"


for it in data['results']:
    x,y = it['main'], it['late']
    dse = None if x['jk_failed']+y['jk_failed'] else it['paired_delta_jk_raw']
    s.append(f"|{it['size']}|{it['channel']}|{it['K']}|{stat(x['E0'],x['jk_se'])}|{stat(y['E0'],y['jk_se'])}|{stat(it['delta'],dse)}|{', '.join(it['flags']) or '—'}|")

s.append("""
## 拟合质量与异常明细

Q/d 使用名义自由度 d = 3 × 时间点数 − 3 × 态数。中心异常只列验证拟合的预警。删组统计允许同一组有多个异常。初值失败列统计验证中心所有起点中失败个数，含非最优解。

|尺寸|通道|态数|起点|训练 E0|验证能量序列|Q/d|Z_Q|中心异常|初值失败|删组异常组数和类型|
|---|---|---|---|---|---|---|---|---|---|---|""")
for it in data['results']:
    f = here.parent/'var_scale_20261212'/f"new{it['size']}.npz"
    assert hashlib.sha256(f.read_bytes()).hexdigest() == data['files'][f.name]['sha256']
    with np.load(f) as z:
        m = z['id'] % 3 != 0
        w = z['weight'][m]
        src = z[it['channel']][m].real
    for r in [it['main'],it['late']]:
        b = r['full']
        assert len(r['replicas'])==32
        flags = Counter(flag for rep in r['replicas'] for flag in rep['flags'])
        counts = ', '.join(f"{x} {n}" for x,n in sorted(flags.items()))
        energies = ', '.join(f"{x:.4f}" for x in b["E"])
        fail = sum(status<=0 for _,_,status in b['trials'])
        s.append(f"|{it['size']}|{it['channel']}|{it['K']}|{r['start']:.2f}|{r['training']['E'][0]:.4f}|{energies}|{b['Q_dof']:.3f}|{b['Qz']:.2f}|{', '.join(b['flags']) or '—'}|{fail}/{len(b['trials'])}|{r['jk_flagged']}/32 {counts}|")
        # Independent reconstruction without D normalization or packed-matrix implementation.
        src_window = src[:,:,round(r['start']/.04):]
        y = src_window.sum(axis=(0,1))/w.sum()
        y = (y+y.transpose(0,2,1))/2
        t = np.arange(len(y))*.04
        pred = sum(np.exp(-e*t[:,None,None])*np.outer(v,v) for e,v in zip(b['E'],np.array(b['amplitudes'])*r['scale']))
        u = (src_window.sum(axis=1)-w.sum(axis=1)[:,None,None,None]*y)/w.sum(axis=1).mean()
        sig = (u+u.transpose(0,1,3,2)).std(axis=0,ddof=1)/2/np.sqrt(len(u))
        np.testing.assert_allclose(np.max(abs(pred-y)/sig),b['max_abs_pull'],rtol=1e-9)
s.append("""
## 解释与核验

两个尺寸的二态 tensor_T 和 dT、尺寸 12 的二态 phi_perp 都出现失拟和变窗漂移。三态在尺寸 12 的 phi_perp、tensor_T、dT 获得相对稳定的验证组结果，但训练与验证最低能量仍可能不同，尤其是 phi_perp 变窗。尺寸 8 的三态 tensor_T 与 dT 在变窗后误差很大，dT 有未收敛删组。三态 dJ 两个尺寸均不稳定，尺寸 8 可出现权重很小的低能态，尺寸 12 变窗还有高能态贴上界。二态 dJ 通过本组筛查只说明在二态约束内较稳定，三态不稳使低态归属仍缺乏保证。

已用构造数据分别验证两态、三态外积与能量恢复，并用有限差分核验解析雅可比。报告生成时在原始矩阵单位中独立重建所有 32 个验证拟合，逐项核对最大标准化残差。相同链、重叠窗、不同态数的结果彼此相关，未作模型平均。
""")
(here/'matrix_report.md').write_text('\n'.join(s),encoding='utf8')
