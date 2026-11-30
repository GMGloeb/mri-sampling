"""Red-team: NRMSE for every multiplier p at N=233 (prefix windows, same pipeline as h2_realdata), plus s=1 windows
(excluding the transient line 0) for the pre-registered deterministic orderings."""
import sys, math, numpy as np, pandas as pd
sys.path.insert(0,'/home/claude/mm/mri_sampling/results/code')
from prep import GridData
from recon import grid_recon, nrmse
from arith import Astar, gap_stats_mult, prefix_gaps
from h2_realdata import make_mask
N=233
g = GridData(N)
ref = grid_recon(g.k, g.theta_col, shift=g.shift_col); mask = make_mask(ref)
W = [10, 13, 20, 21, 34, 40, 55, 75]
rows=[]
for p in range(1, N):
    seq = (np.arange(N)*p) % N
    A = Astar(p, N); M = gap_stats_mult(p, N, 3)[0]
    for w in W:
        lines = seq[:w]
        k, th, sh = g.subset_by_lines(lines)
        img = grid_recon(k, th, shift=sh)
        G = prefix_gaps(lines.astype(float), N).max()
        rows.append(dict(p=p, Astar=A, M=M, w=w, start=0, normgap=w*G/N, NRMSE=nrmse(img, ref, mask)))
    if p % 20 == 0: print(p, flush=True)
# s = 1 windows for preregistered deterministic orderings (exclude transient spoke line 0)
for p in (144, 89, 64, 40, 34, 55, 1):
    seq = (np.arange(N+1)*p) % N
    for w in [5,8,10,13,20,21,30,34,40,55,60,75,89,100]:
        for s in (0, 1):
            lines = seq[s:s+w]
            k, th, sh = g.subset_by_lines(lines)
            img = grid_recon(k, th, shift=sh)
            G = prefix_gaps(lines.astype(float), N).max()
            rows.append(dict(p=p, Astar=Astar(p,N), M=gap_stats_mult(p,N,3)[0], w=w, start=s+100, normgap=w*G/N, NRMSE=nrmse(img, ref, mask)))
pd.DataFrame(rows).to_csv('/home/claude/redteam/allp233.tsv', sep='\t', index=False)
print('done')
