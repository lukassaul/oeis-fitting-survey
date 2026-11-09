"""Optional figure renderer; install matplotlib to regenerate."""
import json
from pathlib import Path
import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt

ROOT = Path(__file__).resolve().parents[1]
fig, axes = plt.subplots(1, 2, figsize=(10, 4), sharey=True, layout='constrained')
for ax, mode, title in zip(axes, ('native', 'fixed_depth_and_coordinates'),
                            ('Native preprocessing and coordinates', 'Common depth and coordinate grid')):
    for seq in ('A000001', 'A000002', 'A000003'):
        r = json.loads((ROOT/f'results/pilot/{seq}.json').read_text())
        c = next(c for c in r['curves'] if c['mode'] == mode and c['family'] == 'best_family' and c['budget'] == 2)
        ax.plot([p['N'] for p in c['points']], [p['error'] for p in c['points']], marker='o', label=seq)
    ax.set_xscale('log', base=2)
    ax.set_xticks([8, 32, 64, 128], ['8', '32', '64', '128'])
    ax.set_ylim(0, 1)
    ax.set_xlabel('Window length N')
    ax.set_title(title, fontsize=11)
    ax.grid(alpha=.2)
axes[0].set_ylabel('Energy-normalized reconstruction error')
axes[1].legend(frameon=False, fontsize=9)
fig.suptitle('OEIS pilot: best eligible family at two coefficients', fontsize=13)
(ROOT/'figures').mkdir(exist_ok=True)
fig.savefig(ROOT/'figures/pilot-error-curves.svg', metadata={'Date': None})
fig.savefig(ROOT/'figures/pilot-error-curves.png', dpi=160)
