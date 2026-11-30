import sys, numpy as np, pandas as pd
sys.path.insert(0,'/home/claude/mm/mri_sampling/results/code')
from scipy.stats import spearmanr, kendalltau
from arith import Astar, gap_stats_mult
df=pd.read_csv('/home/claude/mm/mri_sampling/results_v2/tables/v2c_real233.tsv',sep='\t')
N=233
fib=df[df.p==144].set_index('w').NRMSE
print('p=144 NRMSE', fib.to_dict())
agg=[]
for p,gp in df[df.p!=144].groupby('p'):
    r=gp.set_index('w').NRMSE/fib
    agg.append(dict(p=p,Astar=Astar(p,N),M=gap_stats_mult(p,N,3)[0],mean_ratio=r.mean(),r13=r[13],r34=r[34],r55=r[55]))
a=pd.DataFrame(agg)
def rep(sub,lab):
    print(f'{lab:28s} n={len(sub):3d} spearman(M)={spearmanr(sub.M,sub.mean_ratio)[0]:.3f} kendall(M)={kendalltau(sub.M,sub.mean_ratio)[0]:.3f} spearman(A*)={spearmanr(sub.Astar,sub.mean_ratio)[0]:.3f}')
rep(a,'all')
rep(a[a.Astar<=10],'A*<=10')
rep(a[a.Astar<=5],'A*<=5')
rep(a[a.Astar<=3],'A*<=3')
rep(a[a.M<=a.M.quantile(.75)],'M<=Q3')
rep(a[a.M<=a.M.median()],'M<=median')
rep(a[a.p>=5],'p>=5')
for w in (13,34,55):
    print('window',w,'spearman(M, r_w)',round(spearmanr(a.M,a[f'r{w}'])[0],3))
print(a.sort_values('mean_ratio').head(8).round(4).to_string())
print(a.sort_values('mean_ratio').tail(6).round(3).to_string())
print('Astar counts',a.Astar.value_counts().sort_index().to_dict())
print('M range', a.M.min(), a.M.max(), 'ratio range', a.mean_ratio.min(), a.mean_ratio.max())
# bootstrap CI of spearman
rng=np.random.default_rng(0); bs=[]
for _ in range(2000):
    i=rng.integers(0,len(a),len(a)); bs.append(spearmanr(a.M.values[i],a.mean_ratio.values[i])[0])
print('bootstrap 95% CI spearman', np.percentile(bs,[2.5,97.5]))
a.to_csv('c1_agg.tsv',sep='\t',index=False)
