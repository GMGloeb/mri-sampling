import sys, math, numpy as np
from numba import njit
sys.path.insert(0,'/home/claude/mm/mri_sampling/results/code')
from arith import gap_stats_mult
@njit(cache=True)
def best_small_step(N, smax_deg, wmin):
    best=1e9
    for p in range(1, N//2+1):
        a,b=p,N
        while b:
            a,b=b,a%b
        if a!=1: continue
        if p*180.0/N > smax_deg: continue
        _,_,_,mx,_=gap_stats_mult(p,N,3)
        m=0.0
        for w in range(wmin,N+1):
            v=w*mx[w]/N
            if v>m: m=v
        if m<best: best=m
    return best
for smax in (15, 20, 30):
    b3=[]; b10=[]; b20=[]
    for N in range(100,2001,3):
        b3.append(best_small_step(N,smax,3)); b10.append(best_small_step(N,smax,int(math.ceil(180/smax))+1)); b20.append(best_small_step(N,smax,20))
    b3=np.array(b3); b10=np.array(b10); b20=np.array(b20)
    print(f'step<={smax} deg: best M (w>=3) median {np.median(b3):.3f} max {b3.max():.3f} | (w>={int(math.ceil(180/smax))+1}) median {np.median(b10):.3f} max {b10.max():.3f} | (w>=20) median {np.median(b20):.3f} max {b20.max():.3f}  [N=100..2000 step 3]')
