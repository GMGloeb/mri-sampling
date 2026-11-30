import numpy as np, pandas as pd
from scipy.stats import spearmanr
d = pd.read_csv('allp233.tsv', sep='\t'); N=233
a = d[d.start==0].copy()
print('orderings:', a.p.nunique(), 'windows:', sorted(a.w.unique()))
# mirror-pair log ratios (identical gap structure)
piv = a.pivot_table(index='p', columns='w', values='NRMSE')
mir = []
for p in range(1, N//2+1):
    r = np.log(piv.loc[p]/piv.loc[N-p]); mir.append(r.values)
mir = np.array(mir)
print('MIRROR floor: |log ratio| median %.3f, 90th pct %.3f, max %.3f  (in %%: median %.1f%%, p90 %.1f%%, max %.1f%%)'%(
    np.median(np.abs(mir)), np.percentile(np.abs(mir),90), np.abs(mir).max(), 100*np.expm1(np.median(np.abs(mir))),
    100*np.expm1(np.percentile(np.abs(mir),90)), 100*np.expm1(np.abs(mir).max())))
# Is p<=N/2 vs mirror systematically different? fraction with log ratio>0
print('fraction of (p,w) with NRMSE(p)>NRMSE(N-p), p<=N/2:', (mir>0).mean())
# within-w correlations across all 232 orderings
for name, sub in (('all p', a), ('A*<=5', a[a.Astar<=5]), ('A*<=8', a[a.Astar<=8]), ('M<=2.5', a[a.M<=2.5])):
    rg=[]; rA=[]; rM=[]
    for w, g in sub.groupby('w'):
        rg.append(spearmanr(g.normgap, g.NRMSE).correlation); rA.append(spearmanr(g.Astar, g.NRMSE).correlation)
        rM.append(spearmanr(g.M, g.NRMSE).correlation)
    print(f'{name:7s} n={sub.p.nunique():3d}: within-w rho(normgap(w),NRMSE) median {np.median(rg):.2f} [{min(rg):.2f},{max(rg):.2f}]; '
          f'rho(A*,NRMSE) median {np.median(rA):.2f}; rho(M,NRMSE) median {np.median(rM):.2f}')
# Per-ordering mean log NRMSE ratio vs Fibonacci, by A* class
fib = piv.loc[144]
lr = np.log(piv.div(fib, axis=1)).mean(1)
cls = a.groupby('p').Astar.first(); Ms = a.groupby('p').M.first()
t = pd.DataFrame(dict(lr=lr, A=cls, M=Ms))
print('mean over windows of NRMSE ratio vs p=144, by A* class (n orderings, median, IQR, min, max):')
for A_, g in t.groupby('A'):
    if A_<=10:
        v=np.expm1(g.lr)
        print(f'  A*={A_:2d} n={len(g):3d} median {v.median():+.3f} IQR [{v.quantile(.25):+.3f},{v.quantile(.75):+.3f}] min {v.min():+.3f} max {v.max():+.3f}')
print('Spearman(mean log ratio, A*) over all p:', spearmanr(t.lr, t.A).correlation, '; restricted A*<=5:', spearmanr(t[t.A<=5].lr, t[t.A<=5].A).correlation)
print('Spearman(mean log ratio, M) over all p:', spearmanr(t.lr, t.M).correlation, '; restricted M<=2.5:', spearmanr(t[t.M<=2.5].lr, t[t.M<=2.5].M).correlation)
# rank of Fibonacci among all
print('Fibonacci p=144 rank by mean NRMSE among 232 (0=best):', int((t.lr < t.lr.loc[144]).sum()), ' mirror 89 rank:', int((t.lr < t.lr.loc[89]).sum()))
print('best 8 orderings by mean NRMSE ratio:'); print(t.sort_values('lr').head(8).assign(ratio=lambda x: np.expm1(x.lr)).round(3))
# Transient check: s=1 vs s=0 for preregistered orderings
b = d[d.start>=100]
pv = b.pivot_table(index=['p','w'], columns='start', values='NRMSE')
pv['ratio_s1_s0'] = pv[101]/pv[100]
print('s=1 (excl. line 0) / s=0 NRMSE ratio by ordering (median over w):'); print(pv.groupby('p').ratio_s1_s0.median().round(3))
# ratios vs Fibonacci at s=1
s1 = b[b.start==101].pivot_table(index='w', columns='p', values='NRMSE')
print('s=1 windows: median NRMSE ratio vs p=144:'); print((s1.div(s1[144],axis=0)).median().round(3))
