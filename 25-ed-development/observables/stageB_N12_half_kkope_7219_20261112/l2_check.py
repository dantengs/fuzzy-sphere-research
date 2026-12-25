"""N12 half L2 window (5824, 183 states) sanity checks against the 6436 prelim81 run (6194's 81-state L2)."""
import csv, collections, sys
def load(p):
    return [r for r in csv.DictReader(open(p, encoding='utf-8-sig'))]
new = load('outputs/raw_spectrum_Lle2.csv')
old = load('../phiphiJ_N12_prelim81_20261104/n12_prelim81_outputs/raw_spectrum_Lle2.csv')
for L in '012':
    a = [r for r in new if r['L'] == L]; b = [r for r in old if r['L'] == L]
    n = min(len(a), len(b))
    dE = max(abs(float(x['energy']) - float(y['energy'])) for x, y in zip(a[:n], b[:n]))
    dc = max(abs(float(x['C2']) - round(float(x['C2']))) for x in a)
    same_c2 = all(round(float(x['C2'])) == round(float(y['C2'])) and x['P'] == y['P'] for x, y in zip(a[:n], b[:n]))
    print(f"L{L}: states new={len(a)} old={len(b)}  max|dE| over first {n} = {dE:.2e}  C2/P labels equal: {same_c2}  max C2 off-integer = {dc:.1e}")
a = [r for r in new if r['L'] == '2']
D = [float(r['Delta']) for r in a]
print(f"L2 Delta range {D[0]:.4f} .. {D[-1]:.4f}; 81st state Delta {D[80]:.4f}")
gaps = sorted((D[i+1]-D[i], i+1) for i in range(len(D)-1))[:5]
print("smallest L2 level gaps (dDelta, index):", [(f"{g:.2e}", i) for g, i in gaps])
cnt = collections.Counter((round(float(r['C2'])), int(r['P'])) for r in a)
cnt81 = collections.Counter((round(float(r['C2'])), int(r['P'])) for r in a[:81])
print("L2 counts by (C2, P): all 183 | first 81")
for k in sorted(cnt): print(f"  C2={k[0]:>3} P={k[1]:+d}: {cnt[k]:>3} | {cnt81.get(k,0):>3}")
c3 = [(float(r['Delta'])) for r in a if round(float(r['C2'])) == 3]
print("L2 C2=3 Deltas (lowest 5):", [f"{x:.4f}" for x in c3[:5]])
