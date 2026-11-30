"""H3 (confirmatory): simulation of non-Fibonacci spoke counts. Pre-registered in prereg.md (amendment A1 adds the gridding
scale constant used for the reference image; A2 the noise-x2 sensitivity with 20 draws)."""
import os, sys, math, json, time
import numpy as np
import pandas as pd
import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt
from scipy import ndimage, stats
import sigpy as sp
import sigpy.mri as mr
sys.path.insert(0, os.path.dirname(__file__))
from mriio import RES
from arith import PHI
from recon import grid_recon, forward, nrmse, radial_coords, dcf
import finufft
from prep import GridData

T = os.path.join(RES, 'tables'); F = os.path.join(RES, 'figures')
SEED = 20261128
NS_CONF = [64, 100, 128, 200, 256, 360, 400, 512]
NS_HOLD = [300, 500]
WIN = sorted([5, 8, 13, 21, 34, 55, 89, 10, 20, 30, 40, 60, 75, 100])
NDRAW = 20
C_GRID = 332.19      # gridding scale constant (amendment A1; reproduced by calib_scale.py), calibrated on a dense 805-line trajectory
FIB = [21, 34, 55, 89, 144, 233, 377, 610, 987, 1597]
ZT = pd.read_csv(os.path.join(T, 'zaremba_orderings.tsv'), sep='\t').set_index('N')


def setup():
    g = GridData(233)
    _, coils = grid_recon(g.k, g.theta_col, shift=g.shift_col, return_coils=True)
    ksp = sp.fft(coils, axes=(-2, -1))
    S = mr.app.EspiritCalib(ksp, calib_width=24, thresh=0.02, crop=0.95, show_pbar=False).run()
    den = (np.abs(S) ** 2).sum(0)
    supp = den > 1e-6
    x = np.where(supp, (np.conj(S) * coils).sum(0) / np.where(supp, den, 1), 0)
    simc = S * x[None]
    # noise sigma from raw data (outer 16 samples at each end)
    edge = np.concatenate([g.k[:16].ravel(), g.k[-16:].ravel()])
    v = np.concatenate([edge.real, edge.imag])
    sig_real = 1.4826 * np.median(np.abs(v - np.median(v)))
    ksim = forward(simc, g.theta_col, shift=g.shift_col)
    alpha = np.vdot(ksim.ravel(), g.k.ravel()) / np.vdot(ksim.ravel(), ksim.ravel())
    sig_sim = sig_real / abs(alpha)
    ref = C_GRID * np.sqrt((np.abs(simc) ** 2).sum(0))
    m = ref > 0.3 * np.percentile(ref, 99)
    lab, _ = ndimage.label(m)
    mask = ndimage.binary_fill_holes(lab == (np.argmax(np.bincount(lab.ravel())[1:]) + 1))
    info = dict(sigma_real=float(sig_real), alpha_abs=float(abs(alpha)), sigma_sim=float(sig_sim),
                espirit_support_fraction=float(supp.mean()))
    return simc, ref, mask, sig_sim, info


def nearest_fib(N):
    c = sorted([f for f in FIB if f != N], key=lambda f: (abs(f - N), -f))[0]
    return c, FIB[FIB.index(c) - 1]


def orderings(N):
    n = np.arange(N)
    pz = int(ZT.loc[N, 'p']); pg = int(ZT.loc[N, 'p_golden_nearest'])
    Nf, pf = nearest_fib(N)
    return {
        f'Zaremba p={pz}': np.pi * ((n * pz) % N) / N,
        'golden angle 111.25°': np.mod(n * np.pi / PHI, np.pi),
        'tiny golden ψ2 68.75°': np.mod(n * np.pi / (PHI + 1), np.pi),
        'tiny golden ψ7 23.63°': np.mod(n * np.pi / (PHI + 6), np.pi),
        f'RAGA {pf}/{Nf} (nearest Fibonacci grid)': np.pi * ((n * pf) % Nf) / Nf,
        'sequential': np.pi * n / N,
        f'nearest-golden p_g={pg}': np.pi * ((n * pg) % N) / N,
    }


FAST = dict(eps=1e-5, upsampfac=1.25)   # amendment A4: single precision, eps 1e-5, upsampfac 1.25 (runtime only)


def recon_batch(kk, th, fast=True):
    """kk: (512, w, C, D) -> RSS images (D, 256, 256); same operator as grid_recon (verified in A4 check)."""
    nread, w, C, D = kk.shape
    kx, ky, r = radial_coords(th, nread, 0.0)
    wt = dcf(th, r)
    c = (kk * wt[:, :, None, None]).reshape(nread * w, C * D, order='F').T
    if fast:
        im = finufft.nufft2d1(kx.ravel(order='F').astype(np.float32), ky.ravel(order='F').astype(np.float32),
                              np.ascontiguousarray(c, dtype=np.complex64), (256, 256), isign=1, **FAST)
    else:
        im = finufft.nufft2d1(kx.ravel(order='F'), ky.ravel(order='F'), np.ascontiguousarray(c, dtype=np.complex128),
                              (256, 256), eps=1e-7, isign=1)
    im = im.reshape(C, D, 256, 256, order='F').transpose(1, 0, 2, 3)
    im = im / (np.pi * nread / 2)
    return np.sqrt((np.abs(im) ** 2).sum(1))


def run(Ns, simc, ref, mask, sig, noise_mult=1.0, ndraw=NDRAW):
    rows = []
    C = simc.shape[0]
    for N in Ns:
        W = [w for w in WIN if w <= N] + [N]
        ords = orderings(N)
        noise = np.empty((512, N, C, ndraw), np.complex64)
        for d in range(ndraw):
            rng = np.random.default_rng([SEED, N, d])
            noise[..., d] = ((rng.standard_normal((512, N, C)) + 1j * rng.standard_normal((512, N, C)))
                             * sig * noise_mult / np.sqrt(2))
        for nm, th in ords.items():
            kclean = forward(simc, th)
            for w in W:
                kk = kclean[:, :w, :, None] + noise[:, :w]
                imgs = recon_batch(kk, th[:w])
                for d in range(ndraw):
                    rows.append(dict(N=N, ordering=nm, w=w, draw=d, NRMSE=nrmse(imgs[d], ref, mask)))
        print('done N', N, time.strftime('%H:%M:%S'), flush=True)
    return pd.DataFrame(rows)


def tost_paired(z, g, margin):
    d = z - g
    n = len(d); se = d.std(ddof=1) / np.sqrt(n)
    if se == 0:
        return 0.0 if abs(d.mean()) < margin else 1.0
    t1 = (d.mean() + margin) / se; t2 = (d.mean() - margin) / se
    p1 = 1 - stats.t.cdf(t1, n - 1); p2 = stats.t.cdf(t2, n - 1)
    return float(max(p1, p2))


def holm(p):
    p = np.asarray(p, float); m = len(p); o = np.argsort(p); adj = np.empty(m); run_ = 0
    for i, j in enumerate(o):
        run_ = max(run_, (m - i) * p[j]); adj[j] = min(1, run_)
    return adj


def analyse(df, Ns):
    res = {}
    pN = []
    for N in Ns:
        d = df[df.N == N]
        zn = [o for o in d.ordering.unique() if o.startswith('Zaremba')][0]
        per_w = {}
        ps = []
        for w, gw in d.groupby('w'):
            z = gw[gw.ordering == zn].sort_values('draw').NRMSE.values
            g = gw[gw.ordering == 'golden angle 111.25°'].sort_values('draw').NRMSE.values
            margin = 0.05 * g.mean()
            p = tost_paired(z, g, margin)
            ps.append(p)
            per_w[int(w)] = dict(Z_mean=float(z.mean()), Z_sd=float(z.std(ddof=1)), GA_mean=float(g.mean()),
                                 GA_sd=float(g.std(ddof=1)), rel_diff=float(z.mean() / g.mean() - 1), p_tost=p)
        res[N] = dict(per_w=per_w, p_N=float(max(ps)), Zaremba=zn)
        pN.append(max(ps))
    adj = holm(pN)
    for i, N in enumerate(Ns):
        res[N]['p_N_holm'] = float(adj[i]); res[N]['equivalent'] = bool(adj[i] < 0.05)
    res['all_equivalent'] = bool(all(res[N]['equivalent'] for N in Ns))
    # descriptive: mean NRMSE ratio to golden angle per ordering, over N and w
    d = df[df.N.isin(Ns)].groupby(['N', 'ordering', 'w']).NRMSE.mean().reset_index()
    ga = d[d.ordering == 'golden angle 111.25°'].set_index(['N', 'w']).NRMSE
    d['ratio_to_GA'] = d.apply(lambda r: r.NRMSE / ga.loc[(r.N, r.w)], axis=1)
    d['family'] = d.ordering.str.replace(r' p=\d+', '', regex=True).str.replace(r' p_g=\d+', '', regex=True)
    d.loc[d.ordering.str.startswith('RAGA'), 'family'] = 'RAGA nearest Fibonacci grid'
    fam = d.groupby('family').ratio_to_GA.agg(['median', 'min', 'max'])
    res['ratio_to_GA_by_family'] = fam.to_dict('index')
    return res, d


def main(stage='all'):
    t0 = time.time()
    simc, ref, mask, sig, info = setup()
    print('setup', info, time.time() - t0, flush=True)
    if stage in ('all', 'conf'):
        df = run(NS_CONF, simc, ref, mask, sig)
        df.to_csv(os.path.join(T, 'h3_sim_metrics.tsv'), sep='\t', index=False, float_format='%.6g')
    if stage in ('all', 'noise2x'):
        # sensitivity: noise x2 with 5 draws per condition (amendment A3)
        df2 = run(NS_CONF, simc, ref, mask, sig, noise_mult=2.0, ndraw=5)
        df2.to_csv(os.path.join(T, 'h3_sim_metrics_noise2x.tsv'), sep='\t', index=False, float_format='%.6g')
    if stage in ('all', 'holdout'):
        dfh = run(NS_HOLD, simc, ref, mask, sig)
        dfh.to_csv(os.path.join(T, 'h3_sim_metrics_holdout.tsv'), sep='\t', index=False, float_format='%.6g')
    if stage in ('all', 'analyse'):
        analyse_all(info)
    print('elapsed', time.time() - t0)


def analyse_all(info):
    df = pd.read_csv(os.path.join(T, 'h3_sim_metrics.tsv'), sep='\t')
    res, d = analyse(df, NS_CONF)
    res['setup'] = info
    p2 = os.path.join(T, 'h3_sim_metrics_noise2x.tsv')
    if os.path.exists(p2):
        df2 = pd.read_csv(p2, sep='\t')
        res2, _ = analyse(df2, NS_CONF)
        res['sensitivity_noise2x_5draws'] = {N: dict(p_N_holm=res2[N]['p_N_holm'], equivalent=res2[N]['equivalent'],
                                                     max_abs_rel_diff=max(abs(v['rel_diff']) for v in res2[N]['per_w'].values()))
                                             for N in NS_CONF}
        res['sensitivity_noise2x_5draws']['all_equivalent'] = res2['all_equivalent']
    with open(os.path.join(T, 'h3_summary.json'), 'w') as f:
        json.dump(res, f, indent=1, default=str)
    d.to_csv(os.path.join(T, 'h3_mean_by_condition.tsv'), sep='\t', index=False, float_format='%.6g')
    fig, axs = plt.subplots(2, 4, figsize=(18, 8), sharey=False)
    for ax, N in zip(axs.ravel(), NS_CONF):
        sub = d[d.N == N]
        for nm, s in sub.groupby('ordering'):
            s = s.sort_values('w')
            ax.plot(s.w, s.NRMSE, 'o-', ms=2.5, lw=1, label=nm)
        ax.set_xscale('log'); ax.set_yscale('log'); ax.set_title(f'N = {N}'); ax.set_xlabel('window w')
        ax.legend(fontsize=5)
    axs[0, 0].set_ylabel('NRMSE (mean of 20 noise draws)'); axs[1, 0].set_ylabel('NRMSE')
    plt.suptitle('H3: simulated non-Fibonacci spoke counts (prefix windows)')
    plt.tight_layout(); plt.savefig(os.path.join(F, 'h3_nrmse_vs_w.png'), dpi=90); plt.close()
    print(json.dumps({N: (res[N]['p_N_holm'], res[N]['equivalent']) for N in NS_CONF}, indent=1))
    print('all equivalent', res['all_equivalent'])
    print(json.dumps(res['ratio_to_GA_by_family'], indent=1))


if __name__ == '__main__':
    main(sys.argv[1] if len(sys.argv) > 1 else 'all')
