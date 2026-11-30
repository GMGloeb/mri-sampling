"""H1 follow-ups: bound check (Proposition), H1c prime-N subset, TC05 details, TC07 irrational nobles / tiny golden angles,
TC09 bit-reversal vs Zaremba (sliding windows), TC02 Korobov discrepancy, figures for H1."""
import os, sys, math, json
import numpy as np
import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt
import pandas as pd
from numba import njit
sys.path.insert(0, os.path.dirname(__file__))
from mriio import RES
from arith import gap_stats, gap_stats_mult, PHI, Astar, cf, mult_order

T = os.path.join(RES, 'tables'); F = os.path.join(RES, 'figures')
d = np.load(os.path.join(T, 'h1_all_pairs.npz'))
Nn, Pp, Aa, Mm, MU = d['N'], d['p'], d['Astar'], d['M'], d['mean_w']
df = pd.read_csv(os.path.join(T, 'zaremba_orderings.tsv'), sep='\t')
out = {}

# ---- Proposition 3 check in A* terms: M < floor((A*+4)^2/4) / (A*+2)  (A_eff version: theory_checks.py)
bound = np.floor((Aa + 4.0) ** 2 / 4) / (Aa + 2.0)
out['bound_violations'] = int((Mm > bound + 1e-12).sum())
out['bound_tightness_max_ratio_M_over_bound'] = float((Mm / bound).max())
# empirical fit of f(A) for A = 1..15
fA = {}
for A in range(1, 16):
    s = Aa == A
    fA[A] = float(Mm[s].max())
As = np.arange(1, 16); fv = np.array([fA[a] for a in As])
sl, ic = np.polyfit(As[4:], fv[4:], 1)
out['f_linear_fit_A5_15'] = dict(slope=float(sl), intercept=float(ic))
out['f_values'] = fA

# ---- H1c restricted to prime N (Stemmer's patent prescribes prime N)
def isprime(n):
    return n > 1 and all(n % k for k in range(2, int(n ** 0.5) + 1))
pr = df[df.N.apply(isprime)]
out['H1c_prime_N_count'] = int(len(pr))
out['H1c_prime_fraction_dM_ge_0.2'] = float((pr.dM_golden_minus_Z >= 0.2).mean())
out['H1c_prime_median_dM'] = float(pr.dM_golden_minus_Z.median())
out['H1c_example_409'] = df[df.N == 409][['N', 'p', 'Astar', 'M', 'p_golden_nearest', 'Astar_golden', 'M_golden']].to_dict('records')

# ---- TC05: fraction of N >= 100 with an ordering of step <= 30 deg and M <= 2.2
steps = np.minimum(Pp, Nn - Pp) * 180.0 / Nn
cnt = tot = 0
for N in range(100, 2001):
    s = (Nn == N) & (steps <= 30)
    tot += 1
    cnt += bool((Mm[s] <= 2.2).any())
out['TC05_fraction_N_with_step_le30_and_M_le_2.2'] = cnt / tot


# ---- TC07 / TC05: irrational orderings, prefixes up to n = 2000 on the unit circle (lines over pi)
def irr_M(alpha, n=2000, wmin=3, wlo=None):
    pts = np.mod(np.arange(n) * alpha, 1.0)
    srt = []
    import bisect
    best = 0.0
    for w in range(1, n + 1):
        bisect.insort(srt, pts[w - 1])
        if w >= wmin and (wlo is None or w >= wlo):
            a = np.asarray(srt)
            g = np.diff(np.append(a, a[0] + 1.0)).max()
            best = max(best, w * g)
    return best
nobles = {}
for a in range(1, 8):
    x = 1.0 / (a + 1 / PHI)                  # [0; a, 1, 1, 1, ...]
    nobles[f'[0;{a},1,1,...] ({180*x:.2f} deg)'] = dict(M_all=irr_M(x), M_w_ge_50=irr_M(x, wlo=50))
lucas = 99.5 / 180.0  # Lucas angle as a fraction of pi (approximate; exact 360/(3+1/phi) deg)
lucas = (360.0 / (3 + 1 / PHI)) / 180.0
nobles[f'Lucas angle 360/(3+1/phi) = {180*lucas:.2f} deg on lines'] = dict(M_all=irr_M(lucas), M_w_ge_50=irr_M(lucas, wlo=50),
                                                                         cf_head=None)
out['TC07_nobles_irrational_M_n2000'] = nobles
out['golden_irrational_M_n2000'] = irr_M(1 / PHI)
out['tiny_golden_psi7_M_n2000'] = irr_M(1 / (PHI + 6))
out['tiny_golden_psi2_M_n2000'] = irr_M(1 / (PHI + 1))
out['doubled_golden_lines_1_over_phi3_M_n2000'] = irr_M(1 / PHI ** 3)


# ---- TC09: bit-reversal vs Zaremba, prefix and sliding windows
@njit(cache=True)
def slide_M(order, N, wmin=3):
    best = 0.0
    oo = np.concatenate((order, order))
    for s in range(N):
        sub = oo[s:s + N]
        M, _, _, _, _ = _gs(sub, N, wmin)
        if M > best:
            best = M
    return best


from arith import gap_stats as _gs_py
_gs = _gs_py


def bitrev(N):
    m = int(round(math.log2(N)))
    return np.array([int(format(i, f'0{m}b')[::-1], 2) for i in range(N)], np.int64)
tc09 = {}
for N in (256, 512):
    br = bitrev(N)
    pz = int(df[df.N == N].p.iloc[0])
    zo = mult_order(pz, N)
    tc09[N] = dict(bitrev_M_prefix=float(gap_stats(br, N)[0]), bitrev_M_slide=float(slide_M(br, N)),
                   zaremba_p=pz, zaremba_M_prefix=float(gap_stats(zo, N)[0]), zaremba_M_slide=float(slide_M(zo, N)))
out['TC09'] = tc09


# ---- TC02: exact 2D star discrepancy of Korobov lattices (n/N, np/N) vs M across p
@njit(cache=True)
def star_disc_2d(x, y):
    # exact for point sets on the grid {0..N-1}/N: evaluate boxes [0,a)x[0,b) and closed versions at grid corners
    n = len(x)
    best = 0.0
    xs = np.unique(np.concatenate((x, np.array([1.0]))))
    ys = np.unique(np.concatenate((y, np.array([1.0]))))
    for a in xs:
        for b in ys:
            open_c = 0
            closed_c = 0
            for i in range(n):
                if x[i] < a and y[i] < b:
                    open_c += 1
                if x[i] <= a and y[i] <= b:
                    closed_c += 1
            v1 = a * b - open_c / n
            v2 = closed_c / n - a * b
            if v1 > best:
                best = v1
            if v2 > best:
                best = v2
    return best
from scipy.stats import spearmanr
tc02 = {}
for N in (101, 144, 233, 256):
    ps = [p for p in range(1, N // 2 + 1) if math.gcd(p, N) == 1]
    Ms = []; Ds = []
    for p in ps:
        n = np.arange(N)
        Ds.append(star_disc_2d(n / N, ((n * p) % N) / N))
        Ms.append(gap_stats_mult(p, N, 3)[0])
    Ms = np.array(Ms); Ds = np.array(Ds)
    rho = spearmanr(Ms, Ds).correlation
    ibest = int(np.argmin(Ms))
    rank = int((Ds < Ds[ibest]).sum())
    tc02[N] = dict(spearman_M_D=float(rho), n_p=len(ps), rank_of_M_optimal_p_by_D=rank,
                   top10pct=bool(rank < 0.1 * len(ps)))
out['TC02'] = tc02

with open(os.path.join(T, 'h1_extras.json'), 'w') as f:
    json.dump(out, f, indent=1, default=str)
print(json.dumps(out, indent=1, default=str))

# ---- Figures
fig, ax = plt.subplots(1, 3, figsize=(16, 4.6))
sel = Aa <= 15
data = [Mm[Aa == a] for a in range(1, 16)]
ax[0].boxplot(data, positions=range(1, 16), widths=0.6, whis=(0, 100), showfliers=False)
ax[0].plot(As, fv, 'o-', color='C3', label='f(A) = max M')
ax[0].plot(As, np.floor((As + 4.0) ** 2 / 4) / (As + 2), 'k--', label='Proposition 3 bound ⌊(A+4)²/4⌋/(A+2)')
ax[0].set_xlabel('A* (largest partial quotient, mirror-minimised)'); ax[0].set_ylabel('M(p, N)')
ax[0].set_title('H1: worst-window coverage vs A*\n(all 608,234 pairs, 20 ≤ N ≤ 2000)'); ax[0].legend(fontsize=8)
for A, c in zip((1, 3, 5, 8, 12), ('C0', 'C1', 'C2', 'C4', 'C5')):
    s = Aa == A
    Ns = np.arange(20, 2001)
    mx = np.full(len(Ns), np.nan)
    sub = pd.DataFrame(dict(N=Nn[s], M=Mm[s])).groupby('N').M.max()
    mx[sub.index.values - 20] = sub.values
    run = np.fmax.accumulate(np.nan_to_num(mx, nan=0.0))
    ax[1].plot(Ns, run, color=c, label=f'A*={A}')
ax[1].set_xlabel('N'); ax[1].set_ylabel('running max of M over N'); ax[1].set_title('H1b(i): f(A) stabilises in N')
ax[1].legend(fontsize=8); ax[1].set_ylim(1.8, 5)
ax[2].scatter(df.N, df.M_golden, s=3, color='0.6', label='nearest-golden p = round(N/φ) (Stemmer 2014)')
ax[2].scatter(df.N, df.M, s=3, color='C3', label='Zaremba ordering p_Z(N)')
ax[2].set_yscale('log'); ax[2].set_xlabel('N'); ax[2].set_ylabel('M'); ax[2].legend(fontsize=8, markerscale=3)
ax[2].set_title('H1c: best multiplier vs nearest-golden multiplier')
plt.tight_layout(); plt.savefig(os.path.join(F, 'h1_M_vs_Astar.png'), dpi=110); plt.close()
