"""P4 holdout confirmation (run once). H2 holdout N = 89: E1 (within-w Spearman) and E2 (A* dose-response), specified in
research_log.md (2026-11-30T19:15Z) before N = 89 outcomes were computed. H3 holdout (N = 300, 500) is run by
`h3_sim.py holdout` and evaluated in h3_holdout_eval() below if present."""
import os, sys, json
import numpy as np
import pandas as pd
from scipy.stats import spearmanr
sys.path.insert(0, os.path.dirname(__file__))
from mriio import RES
import h2_realdata as h2

T = os.path.join(RES, 'tables')


def main():
    out = {}
    df, ref, mask, _ = h2.run_N(89, starts_sens=False)
    df.to_csv(os.path.join(T, 'holdout_N89_window_metrics.tsv'), sep='\t', index=False, float_format='%.6g')
    d0 = df[df.start == 0]; prim = d0[d0.kind == 'primary']
    within = [spearmanr(g.normgap, g.NRMSE).correlation for _, g in prim.groupby('w') if g.normgap.nunique() > 1]
    e1 = float(np.nanmedian(within))
    out['E1'] = dict(id='L22', lens='H2 holdout', idea='within-w Spearman(normgap, NRMSE) >= 0.6',
                     prediction='median over w >= 0.6', test='N=89 primary orderings', split='holdout N=89',
                     result=f'median within-w rho = {e1:.3f} (per w: ' + ', '.join(f'{x:.2f}' for x in within) + ')',
                     effect=f'{e1:.3f}', n=len(within), status='confirmed' if e1 >= 0.6 else 'not confirmed')
    fib = d0[d0.role == 'fib'].set_index('w').NRMSE
    med = {}
    for role in ('A3', 'A4', 'A5'):
        s = d0[d0.role == role]
        if len(s):
            med[f"{s.ordering.iloc[0]}"] = float((s.set_index('w').NRMSE / fib).median())
    rmed = float((prim[prim.role == 'rand'].groupby('w').NRMSE.median() / fib).median())
    vals = list(med.values())
    inc = all(b > a for a, b in zip(vals[:-1], vals[1:])) and all(v < rmed for v in vals)
    out['E2'] = dict(id='L23', lens='H2 holdout', idea='NRMSE excess over Fibonacci increases with A*',
                     prediction='median ratio strictly increasing over A* = 3,4,5 and below random median',
                     test='N=89 primary orderings', split='holdout N=89',
                     result='median ratios ' + ', '.join(f'{k}: {v:.3f}' for k, v in med.items()) + f'; random median {rmed:.3f}',
                     effect=json.dumps({k: round(v, 3) for k, v in med.items()}), n=len(fib),
                     status='confirmed' if inc else 'not confirmed')
    p = os.path.join(T, 'holdout_results.json')
    prev = json.load(open(p)) if os.path.exists(p) else {}
    prev.update(out)
    with open(p, 'w') as f:
        json.dump(prev, f, indent=1)
    print(json.dumps(out, indent=1))


def h3_holdout_eval():
    p = os.path.join(T, 'h3_sim_metrics_holdout.tsv')
    df = pd.read_csv(p, sep='\t')
    FIBW = {5, 8, 13, 21, 34, 55, 89}
    res = {}
    e3 = e4 = e5 = True
    for N, d in df.groupby('N'):
        m = d.groupby(['ordering', 'w']).NRMSE.mean().unstack(0)
        z = [c for c in m.columns if c.startswith('Zaremba')][0]
        rel = m[z] / m['golden angle 111.25°'] - 1
        fib = rel[[w for w in rel.index if w in FIBW and w < N]].mean()
        nfb = rel[[w for w in rel.index if w not in FIBW and w < N]].mean()
        res[int(N)] = dict(zaremba=z, mean_rel_fib=float(fib), mean_rel_nonfib=float(nfb), rel_at_wN=float(rel[N]),
                           per_w={int(w): float(v) for w, v in rel.items()})
        e3 &= bool(fib - nfb > 0); e4 &= bool(rel[N] <= -0.03); e5 &= bool(abs(nfb) <= 0.03)
    out = {
        'E3': dict(id='L24', lens='H3 holdout', idea='golden angle wins mainly at Fibonacci windows',
                   prediction='mean rel diff (Z vs GA) at Fibonacci w minus non-Fibonacci w > 0 at N=300 and 500',
                   test='simulation, 20 draws', split='holdout N=300,500',
                   result='; '.join(f"N={N}: Fib {v['mean_rel_fib']:+.3f}, non-Fib {v['mean_rel_nonfib']:+.3f}" for N, v in res.items()),
                   n=2, status='confirmed' if e3 else 'not confirmed'),
        'E4': dict(id='L25', lens='H3 holdout', idea='Zaremba ordering is better than golden angle at w = N',
                   prediction='rel diff at w=N <= -3% at N=300 and 500', test='simulation, 20 draws', split='holdout N=300,500',
                   result='; '.join(f"N={N}: {v['rel_at_wN']:+.3f}" for N, v in res.items()), n=2,
                   status='confirmed' if e4 else 'not confirmed'),
        'E5': dict(id='L26', lens='H3 holdout', idea='Zaremba ~ golden angle at non-Fibonacci windows',
                   prediction='|mean rel diff over non-Fibonacci w<N| <= 3% at N=300 and 500', test='simulation, 20 draws',
                   split='holdout N=300,500', result='; '.join(f"N={N}: {v['mean_rel_nonfib']:+.3f}" for N, v in res.items()),
                   n=2, status='confirmed' if e5 else 'not confirmed'),
        'H3_holdout_detail': res}
    pj = os.path.join(T, 'holdout_results.json')
    prev = json.load(open(pj)) if os.path.exists(pj) else {}
    prev.update(out)
    with open(pj, 'w') as f:
        json.dump(prev, f, indent=1)
    print(json.dumps({k: v for k, v in out.items() if k != 'H3_holdout_detail'}, indent=1))


if __name__ == '__main__':
    if len(sys.argv) > 1 and sys.argv[1] == 'h3':
        h3_holdout_eval()
    else:
        main()
