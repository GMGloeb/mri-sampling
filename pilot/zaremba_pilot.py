import numpy as np, math, sys
def cf(p,N):
    a=[]; x,y=p,N
    while y: a.append(x//y); x,y=y,x%y
    return a  # p/N = [a0; a1, ...], a0 = 0
def A(p,N): return max(cf(p,N)[1:])
def M(p,N,wmin=3):
    # worst normalized max gap over all prefix lengths w (exact, incremental via sorted insertion)
    import bisect
    pts=[0]; worst=0.0
    gaps_max=N  # with one point, gap = N
    import heapq
    for n in range(1,N):
        x=(n*p)%N; i=bisect.bisect(pts,x); pts.insert(i,x)
        w=n+1
        if w>=wmin:
            arr=np.array(pts); g=np.diff(np.append(arr,arr[0]+N)); val=w*g.max()/N
            worst=max(worst,val)
    return worst
# rotation-equivalence check
N,p=233,144
seq=[(n*p)%N for n in range(N)]
for s in [5,77,200]:
    for w in [10,50,120]:
        a=sorted(seq[s:s+w] if s+w<=N else seq[s:]+seq[:s+w-N]); b=sorted(seq[:w])
        ga=np.diff(np.append(a,a[0]+N)); gb=np.diff(np.append(b,b[0]+N))
        assert sorted(ga)==sorted(gb)
print("rotation-equivalence holds on tests")
from scipy.stats import spearmanr
for N in [233,200,256,360]:
    ps=[p for p in range(1,N) if math.gcd(p,N)==1 and p<=N//2]  # p and N-p are mirror images
    Ms=np.array([M(p,N) for p in ps]); As=np.array([A(p,N) for p in ps])
    best=ps[int(Ms.argmin())]
    rho=spearmanr(Ms,As).correlation
    print(f"N={N}: #p={len(ps)} spearman(M,A)={rho:.3f}  best p={best} A={A(best,N)} M={Ms.min():.3f} cf={cf(best,N)[1:]}  minA={As.min()}  M at minA={Ms[As==As.min()].min():.3f}")
    for a in [1,2,3,4,5,8]:
        sel=As==a
        if sel.any(): print(f"   A={a}: n={sel.sum():3d} M range {Ms[sel].min():.3f}-{Ms[sel].max():.3f}")
