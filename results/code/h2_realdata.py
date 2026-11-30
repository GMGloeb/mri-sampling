"""H2 (confirmatory): retrospective re-ordering of the RAGA phantom grids. Pre-registered in prereg.md §1-§8."""
import os, sys, math, json
import numpy as np
import pandas as pd
import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt
from scipy import ndimage
from scipy.stats import spearmanr, wilcoxon
sys.path.insert(0, os.path.dirname(__file__))
from mriio import RES
from arith import Astar, mult_order, prefix_gaps
from recon import grid_recon, psf, nrmse, ssim_masked
from prep import GridData

T = os.path.join(RES, 'tables'); F = os.path.join(RES, 'figures')
FIBPREV = {21: 13, 55: 34, 89: 55, 233: 144, 377: 233, 987: 610, 1597: 987}
WIN = [5, 8, 13, 21, 34, 55, 89, 10, 20, 30, 40, 60, 75, 100]
SEED = 20261128
ZT = pd.read_csv(os.path.join(T, 'zaremba_orderings.tsv'), sep='\t').set_index('N')


def make_mask(ref):
    m = ref > 0.3 * np.percentile(ref, 99)
    lab, _ = ndimage.label(m)
    m = lab == (np.argmax(np.bincount(lab.ravel())[1:]) + 1)
    return ndimage.binary_fill_holes(m)


def orderings(N):
    """Returns list of dicts: name, kind ('primary'/'secondary'), p or None, seq (line indices, length N)."""
    out = []
    pf = FIBPREV[N]
    out.append(dict(name=f'Fibonacci p={pf}', kind='primary', p=pf, Astar=Astar(pf, N), seq=mult_order(pf, N), role='fib'))
    for A in (2, 3, 4, 5):
        p = next((q for q in range(1, N // 2 + 1) if math.gcd(q, N) == 1 and Astar(q, N) == A), None)
        if p is not None:
            out.append(dict(name=f'A*={A} p={p}', kind='primary', p=p, Astar=A, seq=mult_order(p, N), role=f'A{A}'))
    out.append(dict(name='sequential p=1', kind='primary', p=1, Astar=Astar(1, N), seq=mult_order(1, N), role='seq'))
    rng = np.random.default_rng([SEED, N])
    for i in range(20):
        out.append(dict(name=f'random {i}', kind='primary', p=None, Astar=None, seq=rng.permutation(N), role='rand'))
    p2 = (2 * pf) % N
    out.append(dict(name=f'acquired doubled-angle lines p={p2}', kind='secondary', p=p2, Astar=Astar(p2, N),
                    seq=mult_order(p2, N), role='acq'))
    if N in ZT.index:
        pz = int(ZT.loc[N, 'p']); pg = int(ZT.loc[N, 'p_golden_nearest'])
        out.append(dict(name=f'Zaremba p_Z={pz}', kind='secondary', p=pz, Astar=Astar(pz, N), seq=mult_order(pz, N), role='Z'))
        out.append(dict(name=f'nearest-golden p_g={pg}', kind='secondary', p=pg, Astar=Astar(min(pg, N - pg), N),
                        seq=mult_order(pg, N), role='G'))
    return out


def norm_maxgap(lines, N):
    g = prefix_gaps(np.asarray(lines, float), N)
    return len(lines) * g.max() / N


def spr_multi(theta):
    P = np.abs(psf(theta))
    c = P.shape[0] // 2
    yy, xx = np.mgrid[:P.shape[0], :P.shape[1]]
    rr = np.hypot(yy - c, xx - c)
    return {r: float(P[rr > r].max() / P[c, c]) for r in (2, 3, 4)}


def run_N(N, starts_sens=True):
    g = GridData(N)
    ref = grid_recon(g.k, g.theta_col, shift=g.shift_col)
    mask = make_mask(ref)
    W = [w for w in WIN if w < N]
    starts = [0] + ([N // 4, N // 2, 3 * N // 4] if starts_sens else [])
    rows = []
    imgs_keep = {}
    for o in orderings(N):
        seq2 = np.concatenate([o['seq'], o['seq']])
        for w in W:
            for s in starts:
                lines = seq2[s:s + w]
                k, th, sh = g.subset_by_lines(lines)
                img = grid_recon(k, th, shift=sh)
                e = nrmse(img, ref, mask)
                a = float((img[mask] @ ref[mask]) / (img[mask] @ img[mask]))
                e_sc = nrmse(a * img, ref, mask)
                row = dict(N=N, ordering=o['name'], kind=o['kind'], role=o['role'], p=o['p'], Astar=o['Astar'],
                           w=w, start=s, normgap=norm_maxgap(lines, N), NRMSE=e, NRMSE_scaled=e_sc)
                if s == 0:
                    row['SSIM'] = ssim_masked(img, ref, mask)
                    sp = spr_multi(th)
                    row.update(SPR2=sp[2], SPR3=sp[3], SPR4=sp[4])
                    if N == 233 and w in (13, 21, 34) and o['role'] in ('fib', 'A3', 'A4', 'A5', 'seq', 'acq', 'Z') or \
                            (N == 233 and w in (13, 21, 34) and o['name'] == 'random 0'):
                        imgs_keep[(o['name'], w)] = img
                rows.append(row)
    return pd.DataFrame(rows), ref, mask, imgs_keep


def boot_spearman(x, y, B=2000, seed=SEED):
    rng = np.random.default_rng(seed)
    n = len(x); vals = []
    for _ in range(B):
        i = rng.integers(0, n, n)
        vals.append(spearmanr(x[i], y[i]).correlation)
    return np.nanpercentile(vals, [2.5, 97.5])


def holm(pvals):
    p = np.asarray(pvals, float); m = len(p)
    order = np.argsort(p); adj = np.empty(m)
    run = 0.0
    for i, j in enumerate(order):
        run = max(run, (m - i) * p[j]); adj[j] = min(1.0, run)
    return adj


def analyse(df, N):
    res = {'N': N}
    d0 = df[(df.start == 0)]
    prim = d0[d0.kind == 'primary']
    rho = spearmanr(prim.normgap, prim.NRMSE).correlation
    ci = boot_spearman(prim.normgap.values, prim.NRMSE.values)
    res['H2a_rho'] = float(rho); res['H2a_ci'] = [float(c) for c in ci]; res['H2a_supported'] = bool(rho >= 0.6)
    res['H2a_rho_SSIM'] = float(spearmanr(prim.normgap, -prim.SSIM).correlation)
    res['H2a_rho_SPR3'] = float(spearmanr(prim.normgap, prim.SPR3).correlation)
    within = [spearmanr(gw.normgap, gw.NRMSE).correlation for _, gw in prim.groupby('w') if gw.normgap.nunique() > 1]
    res['H2a_within_w_median_rho'] = float(np.nanmedian(within))
    fib = d0[d0.role == 'fib'].set_index('w').NRMSE
    # H2b
    rat = {}
    okb = True
    for role in ('A2', 'A3'):
        sub = d0[d0.role == role]
        if len(sub):
            r = (sub.set_index('w').NRMSE / fib)
            rr = r[r.index >= 13]
            rat[sub.ordering.iloc[0]] = {int(k): float(v) for k, v in r.items()}
            okb &= bool((rr <= 1.05).all())
    res['H2b_ratios'] = rat
    res['H2b_applicable'] = bool(len(rat) > 0)
    res['H2b_supported'] = bool(okb) if rat else None
    # H2c
    okc = True; worst = {}
    for w, gw in prim.groupby('w'):
        seqv = gw[gw.role == 'seq'].NRMSE.iloc[0]
        oth = gw[gw.role != 'seq'].NRMSE.max()
        worst[int(w)] = float(seqv - oth)
        okc &= bool(seqv > oth)
    res['H2c_margin_seq_minus_next'] = worst; res['H2c_supported'] = bool(okc)
    # Wilcoxon vs Fibonacci, Holm
    comps = {}
    for role in ('A2', 'A3', 'A4', 'A5', 'seq'):
        sub = d0[d0.role == role]
        if len(sub):
            comps[sub.ordering.iloc[0]] = sub.set_index('w').NRMSE
    rmed = prim[prim.role == 'rand'].groupby('w').NRMSE.median()
    comps['random (median of 20)'] = rmed
    names = list(comps); pv = []; eff = {}
    rng = np.random.default_rng(SEED)
    for nm in names:
        x = comps[nm].reindex(fib.index); r = (x / fib).values
        try:
            pv.append(float(wilcoxon(x.values, fib.values).pvalue))
        except ValueError:
            pv.append(1.0)
        bs = [np.median(r[rng.integers(0, len(r), len(r))]) for _ in range(2000)]
        eff[nm] = dict(median_ratio=float(np.median(r)), ci=[float(c) for c in np.percentile(bs, [2.5, 97.5])])
    adj = holm(pv)
    res['wilcoxon_vs_fib'] = {nm: dict(p=pv[i], p_holm=float(adj[i]), **eff[nm]) for i, nm in enumerate(names)}
    # secondary orderings vs Fibonacci (descriptive)
    sec = {}
    for nm, sub in d0[d0.kind == 'secondary'].groupby('ordering'):
        r = sub.set_index('w').NRMSE / fib
        sec[nm] = dict(median_ratio=float(r.median()), max_ratio=float(r.max()), min_ratio=float(r.min()))
    res['secondary_vs_fib'] = sec
    # sensitivity: multi-start mean, scaled NRMSE
    if df.start.nunique() > 1:
        ms = df[df.kind == 'primary'].groupby(['ordering', 'w']).agg(normgap=('normgap', 'mean'), NRMSE=('NRMSE', 'mean')).reset_index()
        res['sens_multistart_rho'] = float(spearmanr(ms.normgap, ms.NRMSE).correlation)
    res['sens_scaled_rho'] = float(spearmanr(prim.normgap, prim.NRMSE_scaled).correlation)
    res['sens_SPR2_rho'] = float(spearmanr(prim.normgap, prim.SPR2).correlation)
    res['sens_SPR4_rho'] = float(spearmanr(prim.normgap, prim.SPR4).correlation)
    return res


def main():
    allres = {}; frames = []
    for N in (233, 21, 55, 377, 987, 1597):
        df, ref, mask, keep = run_N(N)
        frames.append(df)
        allres[N] = analyse(df, N)
        print(json.dumps(allres[N], indent=1, default=str)[:3000])
        if N == 233:
            np.save(os.path.join(T, 'h2_mask233.npy'), mask)
            # figure: NRMSE vs w
            d0 = df[df.start == 0]
            fig, ax = plt.subplots(1, 2, figsize=(14, 5))
            for nm, sub in d0[d0.role != 'rand'].groupby('ordering'):
                sub = sub.sort_values('w')
                ax[0].plot(sub.w, sub.NRMSE, 'o-', ms=3, label=nm)
                ax[1].plot(sub.w, sub.normgap, 'o-', ms=3, label=nm)
            r = d0[d0.role == 'rand'].groupby('w').NRMSE
            ax[0].fill_between(r.median().index, r.min(), r.max(), color='0.8', label='random (range of 20)')
            ax[0].set_xscale('log'); ax[0].set_yscale('log'); ax[0].set_xlabel('window w (spokes)'); ax[0].set_ylabel('NRMSE vs full-233')
            ax[0].set_title('H2: window reconstructions, N = 233 grid (prefix windows)')
            ax[1].set_xscale('log'); ax[1].set_xlabel('window w'); ax[1].set_ylabel('w · max gap / N')
            ax[1].set_ylim(0.9, 8); ax[1].set_yscale('log'); ax[1].set_title('prefix normalised max gap')
            ax[0].legend(fontsize=7); plt.tight_layout(); plt.savefig(os.path.join(F, 'h2_nrmse_vs_w_N233.png'), dpi=100); plt.close()
            names = sorted({k[0] for k in keep}); ws = (13, 21, 34)
            fig, ax = plt.subplots(len(ws), len(names), figsize=(2.6 * len(names), 2.8 * len(ws)))
            for j, nm in enumerate(names):
                for i, w in enumerate(ws):
                    im = keep[(nm, w)]
                    ax[i, j].imshow(im, cmap='gray', vmax=np.percentile(ref, 99.5)); ax[i, j].axis('off')
                    ax[i, j].set_title(f'{nm}\nw={w} NRMSE={nrmse(im, ref, mask):.3f}', fontsize=7)
            plt.tight_layout(); plt.savefig(os.path.join(F, 'h2_example_windows_N233.png'), dpi=80); plt.close()
    pd.concat(frames).to_csv(os.path.join(T, 'h2_window_metrics.tsv'), sep='\t', index=False, float_format='%.6g')
    with open(os.path.join(T, 'h2_summary.json'), 'w') as f:
        json.dump(allres, f, indent=1, default=str)


if __name__ == '__main__':
    main()
