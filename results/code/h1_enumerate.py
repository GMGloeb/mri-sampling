"""H1 (confirmatory) + H1c (pre-registered secondary) + TC04/TC05 (exploratory): exhaustive enumeration of
multiplicative orderings x_n = n p mod N for 20 <= N <= 2000 and every p <= N/2 coprime to N."""
import os, sys, math, json, time
import numpy as np
from numba import njit
sys.path.insert(0, os.path.dirname(__file__))
from mriio import RES
from arith import gap_stats_mult, Astar_nb, Astar, cf, PHI

T = os.path.join(RES, 'tables')
NMIN, NMAX = 20, 2000
PILOT = {200, 233, 256, 360}


@njit(cache=True)
def per_N(N):
    ps = []
    for p in range(1, N // 2 + 1):
        a, b = p, N
        while b:
            a, b = b, a % b
        if a == 1:
            ps.append(p)
    k = len(ps)
    P = np.empty(k, np.int64); A = np.empty(k, np.int64)
    M = np.empty(k); MU = np.empty(k); R = np.empty(k)
    for i in range(k):
        p = ps[i]
        m, mu, r, _, _ = gap_stats_mult(p, N, 3)
        P[i] = p; A[i] = Astar_nb(p, N); M[i] = m; MU[i] = mu; R[i] = r
    return P, A, M, MU, R


def nearest_golden(N):
    x = N / PHI
    cands = sorted({int(math.floor(x)) - d for d in range(0, 50)} | {int(math.ceil(x)) + d for d in range(0, 50)},
                   key=lambda c: (abs(c - x), c))
    for c in cands:
        if 0 < c < N and math.gcd(c, N) == 1:
            return c


def main():
    t0 = time.time()
    allN, allP, allA, allM, allMU, allR = [], [], [], [], [], []
    for N in range(NMIN, NMAX + 1):
        P, A, M, MU, R = per_N(N)
        allN.append(np.full(len(P), N, np.int32)); allP.append(P.astype(np.int32)); allA.append(A.astype(np.int32))
        allM.append(M); allMU.append(MU); allR.append(R)
    Nn = np.concatenate(allN); Pp = np.concatenate(allP); Aa = np.concatenate(allA)
    Mm = np.concatenate(allM); MUu = np.concatenate(allMU); Rr = np.concatenate(allR)
    np.savez_compressed(os.path.join(T, 'h1_all_pairs.npz'), N=Nn, p=Pp, Astar=Aa, M=Mm, mean_w=MUu, worst_ratio=Rr)
    elapsed = time.time() - t0
    out = {'pairs': int(len(Nn)), 'elapsed_s': elapsed}

    # ---- H1a
    minA = {}
    for N in range(NMIN, NMAX + 1):
        sel = Nn == N
        minA[N] = int(Aa[sel].min())
    out['H1a_all_N_have_Astar_le_5'] = bool(all(v <= 5 for v in minA.values()))
    out['H1a_max_over_N_of_min_Astar'] = int(max(minA.values()))
    out['H1a_N_with_min_Astar'] = {str(a): int(sum(1 for v in minA.values() if v == a)) for a in sorted(set(minA.values()))}
    out['H1a_N_needing_Astar_gt_4'] = [N for N, v in minA.items() if v > 4]

    # ---- H1b
    def fA(mask):
        res = {}
        for A in range(1, 16):
            s = mask & (Aa == A)
            if s.any():
                i = np.flatnonzero(s)[np.argmax(Mm[s])]
                res[A] = dict(f=float(Mm[i]), N=int(Nn[i]), p=int(Pp[i]), count=int(s.sum()))
        return res
    full = np.ones(len(Nn), bool)
    nopilot = ~np.isin(Nn, list(PILOT))
    out['H1b_f'] = fA(full)
    out['H1b_f_without_pilot_N'] = fA(nopilot)
    lo = fA(Nn <= 1000); hi = fA(Nn > 1000)
    halves = {}
    ok_i = True
    for A in range(1, 11):
        if A in lo and A in hi:
            d = hi[A]['f'] - lo[A]['f']
            halves[A] = dict(lower=lo[A]['f'], upper=hi[A]['f'], diff=d)
            ok_i &= d <= 0.05
        else:
            halves[A] = dict(lower=lo.get(A, {}).get('f'), upper=hi.get(A, {}).get('f'), diff=None)
    f = {A: out['H1b_f'][A]['f'] for A in range(1, 11) if A in out['H1b_f']}
    inc = sum(1 for A in range(1, 10) if A in f and A + 1 in f and f[A + 1] > f[A])
    out['H1b_halves'] = halves
    out['H1b_i_supported'] = bool(ok_i)
    out['H1b_ii_increasing_pairs'] = inc
    out['H1b_ii_supported'] = bool(inc >= 8 and f[10] > f[1])
    out['H1b_iii_rel_diff_f5_f1'] = (f[5] - f[1]) / f[1]
    out['H1b_iii_supported'] = bool((f[5] - f[1]) / f[1] <= 0.5)
    # TC01 prediction curve for reference (not a test statistic)
    out['TC01_prediction'] = {A: (A + 2 + 0.3) ** 2 / (4 * (A + 0.3)) for A in range(1, 11)}

    # ---- Zaremba table and H1c
    rows = []
    for N in range(NMIN, NMAX + 1):
        sel = np.flatnonzero(Nn == N)
        z = sel[Aa[sel] <= 5]
        order = np.lexsort((Pp[z], MUu[z], Mm[z]))
        iz = z[order[0]]
        ib = sel[np.lexsort((Pp[sel], MUu[sel], Mm[sel]))[0]]
        pg = nearest_golden(N); pgc = min(pg, N - pg)
        ig = sel[Pp[sel] == pgc][0]
        pz = int(Pp[iz])
        step = min(pz, N - pz) * 180.0 / N
        rows.append(dict(N=N, p=pz, Astar=int(Aa[iz]), M=float(Mm[iz]), mean_w=float(MUu[iz]),
                         worst_gap_ratio=float(Rr[iz]), step_deg=step, step_deg_alt=180 - step,
                         cf='[' + ','.join(map(str, cf(pz, N)[1:])) + ']',
                         n_p_Astar_le5=int(len(z)), best_any_p=int(Pp[ib]), best_any_M=float(Mm[ib]),
                         best_any_Astar=int(Aa[ib]), p_golden_nearest=pg, Astar_golden=int(Aa[ig]),
                         M_golden=float(Mm[ig]), dM_golden_minus_Z=float(Mm[ig] - Mm[iz])))
    import pandas as pd
    df = pd.DataFrame(rows)
    df.to_csv(os.path.join(T, 'zaremba_orderings.tsv'), sep='\t', index=False, float_format='%.4f')
    frac = float((df.dM_golden_minus_Z >= 0.2).mean())
    out['H1c_fraction_N_dM_ge_0.2'] = frac
    out['H1c_fraction_N_dM_ge_0.2_without_pilot'] = float((df[~df.N.isin(PILOT)].dM_golden_minus_Z >= 0.2).mean())
    out['H1c_fraction_golden_Astar_gt5'] = float((df.Astar_golden > 5).mean())
    out['H1c_median_dM'] = float(df.dM_golden_minus_Z.median())
    out['H1c_max_dM'] = float(df.dM_golden_minus_Z.max())
    out['H1c_N_at_max_dM'] = int(df.N[df.dM_golden_minus_Z.idxmax()])
    out['H1c_supported'] = bool(frac >= 0.2)
    out['Zaremba_M_range'] = [float(df.M.min()), float(df.M.max())]
    out['Zaremba_M_quantiles'] = [float(x) for x in df.M.quantile([0.5, 0.9, 0.99])]
    out['best_any_p_has_Astar_le5_fraction'] = float((df.best_any_Astar <= 5).mean())
    out['best_any_eq_Zaremba_fraction'] = float((df.best_any_p == df.p).mean())

    # ---- TC04 counts (exploratory)
    cnt = df.n_p_Astar_le5.values.astype(float); Ns = df.N.values.astype(float)
    sel = Ns >= 100
    slope, icpt = np.polyfit(np.log(Ns[sel]), np.log(cnt[sel]), 1)
    out['TC04_count_exponent_N_ge_100'] = float(slope)
    out['TC04_min_count_N_ge_500'] = int(cnt[Ns >= 500].min())

    # ---- TC05 Pareto (exploratory): for step thresholds, best M available per N
    steps = np.minimum(Pp, Nn - Pp) * 180.0 / Nn
    par = {}
    for thr in (15, 20, 25, 30, 36, 45, 60, 90):
        bestM = []
        minAst = []
        for N in range(100, NMAX + 1):
            s = (Nn == N) & (steps <= thr)
            if s.any():
                bestM.append(Mm[s].min()); minAst.append(Aa[s].min())
        par[thr] = dict(median_best_M=float(np.median(bestM)), max_best_M=float(np.max(bestM)),
                        min_Astar_min=int(np.min(minAst)), min_Astar_median=float(np.median(minAst)),
                        bound_floor_180_over_s_minus_1=int(180 // thr - 1))
    out['TC05_pareto_by_max_step_deg'] = par
    with open(os.path.join(T, 'h1_summary.json'), 'w') as fjs:
        json.dump(out, fjs, indent=1, default=str)
    print(json.dumps({k: v for k, v in out.items() if k not in ('TC05_pareto_by_max_step_deg',)}, indent=1, default=str))
    print(json.dumps(out['TC05_pareto_by_max_step_deg'], indent=1))


if __name__ == '__main__':
    main()
