import numpy as np, pandas as pd
from scipy.stats import spearmanr, wilcoxon
df = pd.read_csv('/home/claude/mm/mri_sampling/results/tables/h2_window_metrics.tsv', sep='\t')
d0 = df[df.start==0]
for N in (233,377,987,1597):
    sub = d0[d0.N==N]
    fib = sub[sub.role=='fib'].set_index('w')
    print(f'===== N={N}')
    # normgap per deterministic ordering
    piv = sub[sub.role.isin(['fib','A2','A3','A4','A5','acq','Z'])].pivot_table(index='w', columns='ordering', values='normgap')
    print('normgap (w*G/N) at each w:'); print(piv.round(2).to_string())
    pivn = sub[sub.role.isin(['fib','A2','A3','A4','A5','acq','Z'])].pivot_table(index='w', columns='ordering', values='NRMSE')
    print('NRMSE ratio vs Fibonacci:'); print((pivn.div(fib.NRMSE, axis=0)).round(3).to_string())
    # mirror Wilcoxon
    z = sub[sub.role=='Z'].set_index('w').NRMSE.reindex(fib.index)
    print('Mirror (p_Z = N-F(k-1)) vs Fibonacci: Wilcoxon p =', wilcoxon(z.values, fib.NRMSE.values).pvalue,
          ' ratios min/med/max', (z/fib.NRMSE).min().round(3), (z/fib.NRMSE).median().round(3), (z/fib.NRMSE).max().round(3))
    # within-w rho among random perms only and among deterministic multiplicative only
    prim = sub[sub.kind=='primary']
    rr = [spearmanr(g.normgap, g.NRMSE).correlation for _, g in prim[prim.role=='rand'].groupby('w')]
    mult = sub[sub.role.isin(['fib','A2','A3','A4','A5','acq','Z'])]
    rm = [spearmanr(g.normgap, g.NRMSE).correlation for _, g in mult.groupby('w') if g.normgap.nunique()>1]
    print('within-w rho, random perms only: median %.2f  range %.2f..%.2f' % (np.nanmedian(rr), np.nanmin(rr), np.nanmax(rr)))
    print('within-w rho, multiplicative orderings only (n=%d per w): median %.2f' % (mult.ordering.nunique(), np.nanmedian(rm)), np.round(rm,2))
