import sys, math, numpy as np, pandas as pd
sys.path.insert(0,'/home/claude/mm/mri_sampling/results/code')
from arith import gap_stats_mult, Astar, PHI
df = pd.read_csv('/home/claude/mm/mri_sampling/results/tables/zaremba_orderings.tsv', sep='\t')
def isprime(n): return n>1 and all(n%k for k in range(2,int(n**0.5)+1))
# Stemmer variant 2: Delta_k = prime nearest N/gamma (must be coprime to N)
rows=[]
for N in range(20,2001):
    x=N/PHI
    c=sorted([q for q in range(2,N) if isprime(q) and math.gcd(q,N)==1], key=lambda q:(abs(q-x),q))[0]
    Mpr=gap_stats_mult(c,N,3)[0]
    rows.append((N,c,Mpr))
pr=pd.DataFrame(rows,columns=['N','p_prime','M_prime']).merge(df[['N','p','M','p_golden_nearest','M_golden','mean_w']],on='N')
pr['dM_prime']=pr.M_prime-pr.M
print('Variant 2 (prime nearest N/phi): fraction dM>=0.2: %.3f  median dM %.3f'%((pr.dM_prime>=0.2).mean(), pr.dM_prime.median()))
pN=pr[pr.N.apply(isprime)]
print('Variant 1 (N prime, round(N/phi)): n=%d fraction dM>=0.2: %.3f median %.3f'%(len(pN),(pN.M_golden-pN.M>=0.2).mean(), (pN.M_golden-pN.M).median()))
# best of the two patent variants per N
best=np.minimum(pr.M_prime, pr.M_golden)
print('best-of-two patent variants: fraction dM>=0.2: %.3f'%((best-pr.M>=0.2).mean()))
# 'golden-ish' alternative: best p among the 5 integers nearest N/phi (coprime) -> how close to Zaremba?
alt=[]
for N in range(20,2001):
    x=N/PHI; cands=[q for q in range(int(x)-3,int(x)+5) if 0<q<N and math.gcd(q,N)==1]
    alt.append(min(gap_stats_mult(q,N,3)[0] for q in cands))
alt=np.array(alt)
print('best of ~8 integers nearest N/phi: fraction dM>=0.2: %.3f, median dM %.3f'%(((alt-df.M.values)>=0.2).mean(), np.median(alt-df.M.values)))
# H2 orderings: M values at N=233
for p in (144,89,64,40,34,55,1):
    print('N=233 p=%d A*=%d M=%.3f'%(p,Astar(p,233),gap_stats_mult(p,233,3)[0]))
print(df[df.N.isin([64,100,128,200,256,360,400,512,300,500])][['N','p','Astar','M','mean_w','p_golden_nearest','M_golden','step_deg']].to_string())
