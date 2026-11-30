"""Figures for round v2."""
import os, sys, json
import numpy as np, pandas as pd
import matplotlib; matplotlib.use('Agg'); import matplotlib.pyplot as plt
sys.path.insert(0, os.path.dirname(__file__))
from v2common import T2, F2

# V2-A: ratios at target and off-target windows
d = pd.read_csv(os.path.join(T2, 'v2a_targeted.tsv'), sep='\t')
fig, ax = plt.subplots(1, 2, figsize=(12, 4.2), sharey=True)
for a, obj in zip(ax, ('O2', 'O1')):
    p = d[d.object == obj].pivot_table(index=['N', 'target', 'w', 'on_target'], columns='ordering', values='NRMSE').reset_index()
    for k, (nm, c) in enumerate((('grid-targeted', 'C3'), ('SILVER-style', 'C0'), ('Zaremba', 'C2'))):
        for j, on in enumerate((True, False)):
            r = (p[p.on_target == on][nm] / p[p.on_target == on]['golden angle']).values
            x = j * 4 + k + np.random.default_rng(0).uniform(-0.15, 0.15, len(r))
            a.scatter(x, r, s=12, color=c, alpha=0.7, label=nm if j == 0 else None)
    a.axhline(1, color='k', lw=0.8); a.axhline(0.95, color='k', lw=0.6, ls=':')
    a.set_xticks([1, 5]); a.set_xticklabels(['target windows', 'off-target windows'])
    a.set_title(f'V2-A, object {obj}: NRMSE / golden angle'); a.set_yscale('log')
ax[0].legend(fontsize=8); plt.tight_layout(); plt.savefig(os.path.join(F2, 'v2a_targeted.png'), dpi=110); plt.close()

# V2-C sim
p = os.path.join(T2, 'v2c_sim.tsv')
if os.path.exists(p):
    s = pd.read_csv(p, sep='\t')
    fig, axs = plt.subplots(2, 5, figsize=(18, 6.5))
    for i, obj in enumerate(('O2', 'O1')):
        for j, N in enumerate(sorted(s.N.unique())):
            a = axs[i, j]; sub = s[(s.object == obj) & (s.N == N)]
            for nm, g in sub.groupby('label'):
                g = g.sort_values('w'); a.plot(g.w, g.NRMSE, 'o-', ms=3, label=nm)
            a.set_xscale('log'); a.set_yscale('log'); a.set_title(f'{obj}, N = {N}', fontsize=9)
            if j == 0: a.set_ylabel('CG-SENSE NRMSE')
            a.legend(fontsize=6)
    plt.suptitle('V2-C: CG-SENSE, fresh spoke counts, objects O2 (new) and O1'); plt.tight_layout()
    plt.savefig(os.path.join(F2, 'v2c_sim.png'), dpi=90); plt.close()
# V2-C real
p = os.path.join(T2, 'v2c_real233.tsv')
if os.path.exists(p):
    sys.path.insert(0, os.path.join(os.path.dirname(__file__), '..', '..', 'results', 'code'))
    from arith import gap_stats_mult, Astar
    r = pd.read_csv(p, sep='\t'); fib = r[r.p == 144].set_index('w').NRMSE
    a = r[r.p != 144].groupby('p').apply(lambda g: (g.set_index('w').NRMSE / fib).mean()).rename('ratio').reset_index()
    a['M'] = [gap_stats_mult(int(q), 233, 3)[0] for q in a.p]; a['A'] = [Astar(int(q), 233) for q in a.p]
    g = pd.read_csv(os.path.join(os.path.dirname(__file__), '..', '..', 'results', 'tables', 'posthoc_allp233_summary.tsv'), sep='\t')
    fig, ax = plt.subplots(1, 2, figsize=(11, 4.2))
    sc = ax[0].scatter(a.M, a.ratio, c=np.minimum(a.A, 12), cmap='viridis', s=14); plt.colorbar(sc, ax=ax[0], label='A* (capped 12)')
    ax[0].set_xscale('log'); ax[0].set_xlabel('M (worst-window coverage, log scale)'); ax[0].set_ylabel('mean NRMSE / Fibonacci p=144'); ax[0].set_title('CG-SENSE, real data N = 233')
    gg = g[g.p <= 116].set_index('p').mean_ratio
    ax[1].scatter(gg.reindex(a.p).values, a.ratio, s=12); ax[1].plot([1, 3], [1, 3], 'k:'); ax[1].set_xscale('log'); ax[1].set_yscale('log')
    ax[1].set_xlabel('gridding ratio (post-hoc v1)'); ax[1].set_ylabel('CG-SENSE ratio (v2)'); ax[1].set_title('same multipliers, two reconstructions')
    plt.tight_layout(); plt.savefig(os.path.join(F2, 'v2c_real233.png'), dpi=110); plt.close()
print('figures done')
