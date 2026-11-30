"""H1c sensitivity (exploratory): the patent's stated variants. (a) prime N with Δk = round(N/γ);
(b) any N with Δk = the prime closest to N/γ that is coprime to N."""
import os, sys, math, json
import numpy as np, pandas as pd
sys.path.insert(0, os.path.dirname(__file__))
from mriio import RES
from arith import PHI
T = os.path.join(RES, 'tables')
d = np.load(os.path.join(T, 'h1_all_pairs.npz')); Nn, Pp, Aa, Mm = d['N'], d['p'], d['Astar'], d['M']
zt = pd.read_csv(os.path.join(T, 'zaremba_orderings.tsv'), sep='\t').set_index('N')
isprime = lambda n: n > 1 and all(n % k for k in range(2, int(n ** .5) + 1))
key = {(int(a), int(b)): i for i, (a, b) in enumerate(zip(Nn, Pp))}
rows = []
for N in range(20, 2001):
    x = N / PHI
    cands = sorted([q for q in range(2, N) if isprime(q) and math.gcd(q, N) == 1], key=lambda q: (abs(q - x), q))
    q = cands[0]; qq = min(q, N - q)
    i = key[(N, qq)]
    rows.append(dict(N=N, prime_N=isprime(N), p_primevariant=q, A=int(Aa[i]), M=float(Mm[i]), M_Z=float(zt.loc[N, 'M']),
                     dM=float(Mm[i] - zt.loc[N, 'M'])))
df = pd.DataFrame(rows)
out = dict(variant_b_fraction_dM_ge_0_2=float((df.dM >= 0.2).mean()), variant_b_median_dM=float(df.dM.median()),
           variant_b_fraction_A_gt5=float((df.A > 5).mean()),
           variant_a_prime_N_fraction_dM_ge_0_2=float((df[df.prime_N].dM >= 0.2).mean()))
df.to_csv(os.path.join(T, 'h1c_patent_variants.tsv'), sep='\t', index=False, float_format='%.4f')
json.dump(out, open(os.path.join(T, 'h1c_patent_variants.json'), 'w'), indent=1)
print(json.dumps(out, indent=1))
