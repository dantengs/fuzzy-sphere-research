"""Plot the retained N5 final aggregates; no fitting or data selection."""
import csv
from pathlib import Path
import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt

root = Path(__file__).parent / 'results/n5-r1'
with (root/'mc/results/levels.csv').open(newline='') as f:
    mc = list(csv.DictReader(f))
ed = {}
for p in range(9):
    with (root/f'ed/results/point{p}.csv').open(newline='') as f:
        for row in csv.DictReader(f):
            ed[p, float(row['beta']), row['label']] = row

fig, axes = plt.subplots(2, 2, figsize=(9.2, 6.5), sharex=True, layout='constrained')
colors = ['#0072B2', '#D55E00', '#009E73']
labels = ['L0+', 'L0-', 'L1-', 'L2-']
for ax, label in zip(axes.flat, labels):
    for h, color in zip([2.844, 3.160, 3.476], colors):
        rows = [r for r in mc if r['label'] == label and float(r['h']) == h
                and float(r['beta']) == .02 and float(r['dt']) == .00125]
        x, delta, se, exact = [], [], [], []
        for r in rows:
            ref = ed[int(r['point']), .02, label]
            x.append(float(r['V1']))
            delta.append(float(r['energy']) - float(ref['energy']))
            se.append(float(r['energy_se']))
            exact.append(float(ref['finite']) - float(ref['energy']))
        ax.errorbar(x, delta, yerr=se, marker='o', ms=4, capsize=3, color=color,
                    lw=1.2, label=f'h = {h:.3f}')
        ax.plot(x, exact, '--', color=color, lw=1.1)
    ax.axhline(0, color='0.35', lw=.8)
    ax.set_title(label)
    ax.set_xticks([1.8, 2.0, 2.2])
    ax.set_ylabel('Energy minus ED sector minimum')
    ax.grid(alpha=.18)
for ax in axes[1]:
    ax.set_xlabel(r'$V_1$')
axes[0, 0].legend(frameon=False, fontsize=9)
fig.suptitle('Ising N = 5, V0 = 9.5, beta = 0.02, dt = 0.00125\n'
             'Points: auxiliary-field MC (1 SE); dashed: exact finite-time bias', fontsize=12)
out = root/'figures'
out.mkdir(exist_ok=True)
fig.savefig(out/'energy_bias_grid.png', dpi=180)
fig.savefig(out/'energy_bias_grid.pdf')
plt.close(fig)
print(out/'energy_bias_grid.png')
