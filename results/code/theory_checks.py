"""Checks for results/theory.md:
 (1) the three-distance largest-gap formula G(n) = eta_{k-1} - (r-1) eta_k for rational rotations, all p, N <= 400;
 (2) Proposition 3: M(p,N) < floor((A+4)^2/4) / (A+2) with A = A_eff (last quotient counted as a_m - 1), all pairs N <= 2000;
 (3) tightness of that bound against f(A)."""
import os, sys, math, json
import numpy as np
sys.path.insert(0, os.path.dirname(__file__))
from mriio import RES
from arith import cf, gap_stats_mult

T = os.path.join(RES, 'tables')


def convergents(p, N):
    a = cf(p, N)            # [0; a1..am]
    q = [0, 1]              # q_{-1}, q_0
    for ai in a[1:]:
        q.append(ai * q[-1] + q[-2])
    # eta_k = |q_k p - p_k N| ; eta_{-1} = N, eta_0 = p
    eta = [N, p]
    for ai in a[1:]:
        eta.append(eta[-2] - ai * eta[-1])
    return a[1:], q, eta      # q[k+1] = q_k, eta[k+1] = eta_k


def G_formula(p, N, n):
    a, q, eta = convergents(p, N)
    for k in range(0, len(a)):
        qk, qkm1 = q[k + 1], q[k]
        lo = qk + qkm1
        hi = a[k] * qk + qkm1 + qk - 1 if k < len(a) else N
        # level k uses a_{k+1} = a[k]
        if lo <= n <= a[k] * qk + qkm1 + qk - 1:
            r = (n - qkm1) // qk
            r = min(r, a[k])
            s = n - r * qk - qkm1
            if s >= qk:
                continue
            return eta[k] - (r - 1) * eta[k + 1]
    return None


def A_eff(p, N):
    a = cf(p, N)[1:]
    if not a:
        return 0
    b = a[:-1] + [a[-1] - 1]
    return max(b) if b else 0


bad = 0; checked = 0
for N in range(3, 401):
    for p in range(1, N):
        if math.gcd(p, N) != 1:
            continue
        _, _, _, mx, _ = gap_stats_mult(p, N, 3)
        for n in range(1, N):
            g = G_formula(p, N, n)
            checked += 1
            if g != mx[n]:
                bad += 1
out = dict(formula_checked=checked, formula_mismatches=bad)

d = np.load(os.path.join(T, 'h1_all_pairs.npz'))
Nn, Pp, Mm = d['N'], d['p'], d['M']
Aeff = np.array([min(A_eff(int(p), int(N)), A_eff(int(N - p), int(N))) for N, p in zip(Nn, Pp)])
bound = np.floor((Aeff + 4.0) ** 2 / 4) / (Aeff + 2.0)
out['prop2_pairs'] = int(len(Mm))
out['prop2_violations'] = int((Mm >= bound).sum())
out['prop2_max_ratio'] = float((Mm / bound).max())
tight = {}
for A in range(1, 16):
    s = Aeff == A
    if s.any():
        tight[A] = dict(fA_eff=float(Mm[s].max()), bound=float(((A + 4) ** 2 // 4) / (A + 2)),
                        ratio=float(Mm[s].max() / (((A + 4) ** 2 // 4) / (A + 2))))
out['prop2_tightness_by_Aeff'] = tight
np.save(os.path.join(T, 'h1_Aeff.npy'), Aeff.astype(np.int32))
with open(os.path.join(T, 'theory_checks.json'), 'w') as f:
    json.dump(out, f, indent=1)
print(json.dumps(out, indent=1))
