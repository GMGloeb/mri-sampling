import sys, math, numpy as np
sys.path.insert(0,'/home/claude/mm/mri_sampling/results/code')
from arith import Astar, Astar_nb, gap_stats_mult, cf, A_of
rng = np.random.default_rng(1)
# 1) Astar (python) vs Astar_nb (numba) for all pairs N<=600
bad=0; tot=0
for N in range(3,601):
    for p in range(1,N):
        if math.gcd(p,N)!=1: continue
        tot+=1
        if Astar(p,N)!=Astar_nb(p,N): bad+=1
print('Astar vs Astar_nb mismatches', bad, 'of', tot)
# 2) brute-force M (independent: sort prefixes) for random pairs with N up to 2000
def M_brute(p,N,wmin=3):
    x = (np.arange(N)*p)%N
    best=0.0
    srt=[]
    import bisect
    for w in range(1,N+1):
        bisect.insort(srt, int(x[w-1]))
        if w>=wmin:
            a=np.array(srt); g=np.diff(np.append(a,a[0]+N)).max()
            best=max(best, w*g/N)
    return best
mism=0
pairs=[]
for _ in range(150):
    N=int(rng.integers(400,2001)); 
    while True:
        p=int(rng.integers(1,N))
        if math.gcd(p,N)==1: break
    pairs.append((N,p))
for N,p in pairs:
    a=M_brute(p,N); b=gap_stats_mult(p,N,3)[0]
    if abs(a-b)>1e-12: mism+=1
print('brute M vs gap_stats_mult mismatches', mism, 'of', len(pairs))
# 3) Prop 3 bound with independent A_eff and brute M on those pairs + adversarial small-A pairs
def Aeff1(p,N):
    a=cf(p,N)[1:]; b=a[:-1]+[a[-1]-1]; return max(b)
def g(A): return (A+4)**2/(4*(A+2))
viol=0; worst=0
for N,p in pairs:
    A=min(Aeff1(p,N),Aeff1(N-p,N)); m=M_brute(p,N); worst=max(worst,m/g(A)); viol+= m>=g(A)
print('Prop3 brute-check violations', viol, 'max ratio', worst)
