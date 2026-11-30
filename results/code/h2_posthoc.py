"""POST-HOC (added after the red-team review; exploratory lane). Not part of the pre-registration.
(a) From the existing H2 tables: within-w Spearman for multiplicative orderings only; Fibonacci vs non-Fibonacci windows.
(b) All 232 multipliers at N = 233 (prefix windows, same pipeline): association of NRMSE with A*, M and M over w >= 10;
    mirror-pair floor."""
import os, sys, math, json
import numpy as np
import pandas as pd
from scipy.stats import spearmanr
sys.path.insert(0, os.path.dirname(__file__))
from mriio import RES
from arith import Astar, mult_order, gap_stats_mult, prefix_gaps
from recon import grid_recon, nrmse
from prep import GridData
import h2_realdata as h2

T = os.path.join(RES, 'tables')
FIBW = {5, 8, 13, 21, 34, 55, 89}
out = {}

# (a)
for name, path in (('H2', 'h2_window_metrics.tsv'), ('holdout_N89', 'holdout_N89_window_metrics.tsv')):
    df = pd.read_csv(os.path.join(T, path), sep='\t')
    d0 = df[(df.start == 0) & (df.kind == 'primary')]
    res = {}
    for N, dn in d0.groupby('N'):
        mult = dn[dn.role != 'rand']; rnd = dn[dn.role == 'rand']
        wm = [spearmanr(g.normgap, g.NRMSE).correlation for _, g in mult.groupby('w') if g.normgap.nunique() > 2]
        wr = [spearmanr(g.normgap, g.NRMSE).correlation for _, g in rnd.groupby('w') if g.normgap.nunique() > 2]
        fib = dn[dn.role == 'fib'].set_index('w').NRMSE
        split = {}
        for role, g in dn[dn.role.isin(['A2', 'A3', 'A4', 'A5'])].groupby('role'):
            r = g.set_index('w').NRMSE / fib
            split[g.ordering.iloc[0]] = dict(fib_windows=float(r[[w for w in r.index if w in FIBW]].median()),
                                              nonfib_windows=float(r[[w for w in r.index if w not in FIBW]].median()))
        res[int(N)] = dict(within_w_rho_multiplicative_only=float(np.nanmedian(wm)) if wm else None,
                           within_w_rho_random_only=float(np.nanmedian(wr)) if wr else None,
                           ratio_vs_fib_by_window_type=split)
    out[name] = res

# (b) all multipliers at N = 233
N = 233
g = GridData(N)
ref = grid_recon(g.k, g.theta_col, shift=g.shift_col)
mask = h2.make_mask(ref)
W = [w for w in h2.WIN if w < N]
rows = []
for p in range(1, N):
    seq = mult_order(p, N)
    for w in W:
        k, th, sh = g.subset_by_lines(seq[:w])
        rows.append(dict(p=p, w=w, NRMSE=nrmse(grid_recon(k, th, shift=sh), ref, mask)))
df = pd.DataFrame(rows)
df.to_csv(os.path.join(T, 'posthoc_allp233_window_metrics.tsv'), sep='\t', index=False, float_format='%.6g')
fib = df[df.p == 144].set_index('w').NRMSE
agg = []
for p, gp in df.groupby('p'):
    r = gp.set_index('w').NRMSE / fib
    M3 = gap_stats_mult(p, N, 3)[0]; M10 = gap_stats_mult(p, N, 10)[0]
    agg.append(dict(p=p, Astar=Astar(min(p, N - p), N), M=M3, M_w10=M10, mean_ratio=float(r.mean()),
                    ratio_fibw=float(r[[w for w in r.index if w in FIBW]].mean()),
                    ratio_nonfibw=float(r[[w for w in r.index if w not in FIBW]].mean())))
a = pd.DataFrame(agg).sort_values('mean_ratio')
a['rank'] = np.arange(1, len(a) + 1)
a.to_csv(os.path.join(T, 'posthoc_allp233_summary.tsv'), sep='\t', index=False, float_format='%.5g')
good = a[a.Astar <= 5]
mir = []
for p in range(1, N // 2 + 1):
    if math.gcd(p, N) == 1:
        x = a.set_index('p').mean_ratio
        mir.append(abs(x[p] / x[N - p] - 1))
out['allp233'] = dict(
    n=len(a), rank_of_144=int(a[a.p == 144]['rank'].iloc[0]), rank_of_89=int(a[a.p == 89]['rank'].iloc[0]),
    rank_of_55_acquired=int(a[a.p == 55]['rank'].iloc[0]),
    spearman_Astar=float(spearmanr(a.Astar, a.mean_ratio).correlation),
    spearman_M=float(spearmanr(a.M, a.mean_ratio).correlation),
    spearman_M_w10=float(spearmanr(a.M_w10, a.mean_ratio).correlation),
    spearman_Astar_within_Astar_le5=float(spearmanr(good.Astar, good.mean_ratio).correlation),
    spearman_M_within_Astar_le5=float(spearmanr(good.M, good.mean_ratio).correlation),
    spearman_M_w10_within_Astar_le5=float(spearmanr(good.M_w10, good.mean_ratio).correlation),
    median_excess_by_Astar={int(k): float(v) for k, v in a.groupby('Astar').mean_ratio.median().items() if k <= 12},
    count_by_Astar={int(k): int(v) for k, v in a.groupby('Astar').size().items() if k <= 12},
    mirror_floor=dict(median=float(np.median(mir)), p90=float(np.percentile(mir, 90)), max=float(np.max(mir))),
    top10=a.head(10)[['p', 'Astar', 'M', 'M_w10', 'mean_ratio']].round(4).to_dict('records'))
with open(os.path.join(T, 'posthoc_h2.json'), 'w') as f:
    json.dump(out, f, indent=1)
print(json.dumps(out, indent=1))
