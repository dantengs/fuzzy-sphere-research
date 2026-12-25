"""Plots of all retained full-repeat estimates; no pooling or fits."""
import csv
from pathlib import Path
import math
import numpy as np
import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt
from matplotlib.backends.backend_pdf import PdfPages

root = Path(__file__).parent / 'results/n5-r1'
with (root/'comparison/comparison.csv').open(newline='', encoding='utf-8') as f:
    rows = [r for r in csv.DictReader(f) if r['group'] == 'full']
def value(r, key):
    return float(r[key]) if r[key] else float('nan')
betas = [.04, .08, .16, .32, .64]
labels = ['L0+', 'L0-', 'L1-', 'L2-']
dts = [.0025, .00125]
colors = ['#0072B2', '#D55E00']
out = root/'figures'
out.mkdir(exist_ok=True)
fig, axes = plt.subplots(2, 2, figsize=(10, 7), layout='constrained')
for k, ax in enumerate(axes.flat[:2]):
    key = ['energy_ritz_offset', 'gap_ritz_offset'][k]
    worst = [max(abs(value(r, key)) for r in rows if value(r, 'beta') == b) for b in betas]
    ax.plot(betas, worst, 'o-', color='#009E73')
    ax.axhline(.05, ls='--', color='0.4', label='depth goal 0.05')
    ax.set_title(['Largest exact energy projection bias', 'Largest exact gap projection bias'][k])
    ax.set_ylabel('Absolute bias, all nine couplings')
    ax.legend(frameon=False, fontsize=8)
for key, color in zip(['energy_se', 'gap_se'], colors):
    worst = [max([value(r, key) for r in rows if value(r, 'beta') == b
                  and math.isfinite(value(r, key))], default=float('nan')) for b in betas]
    axes[1, 0].plot(betas, worst, 'o-', color=color, label=key)
axes[1, 0].axhline(.035, ls='--', color='0.4', label='full SE goal 0.035')
axes[1, 0].set_title('Largest finite reported MC standard error')
axes[1, 0].set_yscale('log')
axes[1, 0].legend(frameon=False, fontsize=8)
for key, color in zip(['ess_G', 'ess_K'], colors):
    smallest = [min([value(r, key)/8192 for r in rows if value(r, 'beta') == b
                    and math.isfinite(value(r, key))], default=float('nan')) for b in betas]
    axes[1, 1].plot(betas, smallest, 'o-', color=color, label=key)
axes[1, 1].axhline(.05, ls='--', color='0.4', label='magnitude ESS goal 5%')
axes[1, 1].set_title('Smallest magnitude ESS fraction')
axes[1, 1].set_yscale('log')
axes[1, 1].legend(frameon=False, fontsize=8)
for ax in axes.flat:
    ax.set_xscale('log', base=2)
    ax.set_xticks(betas, [str(b) for b in betas])
    ax.set_xlabel('Projection time beta')
    ax.grid(alpha=.2)
missing = sum(not math.isfinite(value(r, 'energy')) for r in rows)
fig.suptitle(f'Ising N=5 projection scan: nine couplings, two steps, three repeats\n'
             f'All failures retained in tables; undefined full energies: {missing}/{len(rows)}', fontsize=11)
fig.savefig(out/'convergence_overview.png', dpi=180)
fig.savefig(out/'convergence_overview.pdf')
plt.close(fig)

with PdfPages(out/'all_nine_couplings.pdf') as pdf:
    for p in range(9):
        point = [r for r in rows if int(r['point']) == p]
        fig, axes = plt.subplots(2, 2, figsize=(10, 7), layout='constrained')
        for label, ax in zip(labels, axes.flat):
            for dt, color in zip(dts, colors):
                for rep in range(3):
                    cell = sorted([r for r in point if r['label'] == label and value(r, 'dt') == dt
                                   and int(r['repeat']) == rep], key=lambda r: value(r, 'beta'))
                    x = np.array([value(r, 'beta') for r in cell])*2**((rep-1)*.035)
                    ax.errorbar(x, [value(r, 'energy_minus_minimum') for r in cell],
                                yerr=[value(r, 'energy_se') for r in cell], color=color,
                                fmt='o', ms=3, capsize=2, alpha=.55,
                                label=f'MC dt={dt}, 3 repeats' if rep == 0 else None)
            exact = sorted([r for r in point if r['label'] == label and value(r, 'dt') == dts[0]
                            and int(r['repeat']) == 0], key=lambda r: value(r, 'beta'))
            ax.plot(betas, [value(r, 'energy_ritz_offset') for r in exact], 'k--', label='Exact finite-time bias')
            ax.axhline(0, color='0.4', lw=.8)
            ax.set_title(label)
            ax.set_xscale('log', base=2)
            ax.set_xticks(betas, [str(b) for b in betas])
            ax.set_xlabel('beta (replica markers slightly offset)')
            ax.set_ylabel('Energy minus sector minimum')
            ax.grid(alpha=.2)
        axes[0, 0].legend(frameon=False, fontsize=7)
        fig.suptitle(f'N=5, V0=9.5, V1={point[0]["V1"]}, h={point[0]["h"]}\n'
                     'Independent MC estimates with 1 SE; no pooling or exclusion of flagged values', fontsize=11)
        pdf.savefig(fig)
        plt.close(fig)
print(out)
