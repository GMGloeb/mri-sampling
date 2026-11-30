import sys, numpy as np, pandas as pd, math
from scipy.stats import spearmanr
sys.path.insert(0,'/home/claude/mm/mri_sampling/results/code')
from arith import gap_stats_mult, Astar, cf
d = pd.read_csv('allp233.tsv', sep='\t'); N=233
a=d[d.start==0]; piv=a.pivot_table(index='p',columns='w',values='NRMSE'); fib=piv.loc[144]
lr=np.log(piv.div(fib,axis=1)).mean(axis=1)
rows=[]
for p in piv.index:
    _,_,_,mx,_=gap_stats_mult(p,N,3)
    w=np.arange(N+1); v=w*mx/N
    rows.append(dict(p=p, A=Astar(p,N), M3=v[3:].max(), M10=v[10:].max(), M10_75=v[10:76].max(), mean10_75=v[10:76].mean(), lr=lr.loc[p]))
t=pd.DataFrame(rows)
for c in ('A','M3','M10','M10_75','mean10_75'):
    print(f'Spearman(mean log NRMSE ratio, {c:9s}) all p: {spearmanr(t.lr,t[c]).correlation:.3f};  among M3<=2.5: {spearmanr(t[t.M3<=2.5].lr,t[t.M3<=2.5][c]).correlation:.3f}; among A*<=5: {spearmanr(t[t.A<=5].lr,t[t.A<=5][c]).correlation:.3f}')
print(t.set_index('p').loc[[144,89,209,22,128,142,55,189,64,40,34]].round(3))
print('cf 209/233', cf(209,233), ' 24/233', cf(24,233), ' 22/233', cf(22,233))
