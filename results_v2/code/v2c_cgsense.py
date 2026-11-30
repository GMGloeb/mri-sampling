"""V2-C: CG-SENSE re-tests. Stage 'real' = C1 (N = 233 phantom, all multipliers p <= N/2 plus p = 144);
stage 'sim' = C2/C3 (fresh N, objects O1 and O2). Pre-registered in prereg_v2.md."""
import os, sys, math, json, time
import numpy as np
import pandas as pd
from scipy.stats import spearmanr
sys.path.insert(0, os.path.dirname(__file__))
from v2common import (T2, NTEST, SEED, PHI, GridData, grid_recon, gap_stats_mult, mult_order, make_mask, nrmse,
                      noise_ratio, object_O1, object_O2, orderings_basic, forward, add_noise, SenseOp, cg_sense,
                      coords, to_samples, FIBW)
from arith import Astar

ITERS = 30


def real():
    import sigpy as sp, sigpy.mri as mr
    t0 = time.time()
    N = 233
    g = GridData(N)
    k = g.k.reshape(-1, 18)
    U, s, Vh = np.linalg.svd(k, full_matrices=False)
    V8 = Vh.conj().T[:, :8]
    kc = (k @ V8).reshape(g.k.shape[0], N, 8)
    _, coils = grid_recon(kc, g.theta_col, shift=g.shift_col, return_coils=True)
    S = mr.app.EspiritCalib(sp.fft(coils, axes=(-2, -1)), calib_width=24, thresh=0.02, crop=0.95, show_pbar=False).run()
    def recon(cols):
        kx, ky = coords(g.theta_col[cols], shift=g.shift_col[cols])
        op = SenseOp(S, kx, ky)
        return np.abs(cg_sense(op, to_samples(kc[:, cols, :]), ITERS))
    ref = recon(np.arange(N)); mask = make_mask(ref)
    np.save(os.path.join(T2, 'v2c_ref233_cg.npy'), ref)
    ps = [p for p in range(1, N // 2 + 1)] + [144]
    rows = []
    for p in ps:
        seq = mult_order(p, N)
        for w in (13, 34, 55):
            cols = g.line_to_col(seq[:w])
            rows.append(dict(p=p, w=w, NRMSE=nrmse(recon(cols), ref, mask)))
    df = pd.DataFrame(rows)
    df.to_csv(os.path.join(T2, 'v2c_real233.tsv'), sep='\t', index=False, float_format='%.6g')
    fib = df[df.p == 144].set_index('w').NRMSE
    agg = []
    for p, gp in df[df.p != 144].groupby('p'):
        r = (gp.set_index('w').NRMSE / fib).mean()
        agg.append(dict(p=p, Astar=Astar(p, N), M=gap_stats_mult(p, N, 3)[0], mean_ratio=float(r)))
    a = pd.DataFrame(agg)
    good = a[a.Astar <= 5]
    out = dict(n=len(a), C1_rho_M=float(spearmanr(a.M, a.mean_ratio).correlation),
               C1_rho_Astar=float(spearmanr(a.Astar, a.mean_ratio).correlation),
               C1_rho_M_within_Astar_le5=float(spearmanr(good.M, good.mean_ratio).correlation),
               rank_of_89_mirror=int((a.mean_ratio < float(a[a.p == 89].mean_ratio.iloc[0])).sum() + 1),
               median_ratio_by_Astar={int(k): float(v) for k, v in a.groupby('Astar').mean_ratio.median().items() if k <= 12},
               elapsed_s=time.time() - t0)
    out['C1_supported'] = out['C1_rho_M'] >= 0.8
    json.dump(out, open(os.path.join(T2, 'v2c_real_summary.json'), 'w'), indent=1)
    print(json.dumps(out, indent=1))


def sim():
    t0 = time.time()
    ratio = noise_ratio()
    rows = []
    for oname, (x, S) in (('O2', object_O2()), ('O1', object_O1())):
        coils = S * x[None]
        ref = np.abs(x); mask = make_mask(ref)
        sigma = ratio * float(np.abs(forward(coils, np.array([0.0]))).max())
        for N in NTEST:
            W = [w for w in (10, 20, 30, 40, 60, 100) if w < N] + [N]
            for nm, th in orderings_basic(N).items():
                kfull = add_noise(forward(coils, th), sigma, [SEED, N, 0])
                for w in W:
                    kx, ky = coords(th[:w])
                    op = SenseOp(S, kx, ky)
                    xr = cg_sense(op, to_samples(kfull[:, :w, :]), ITERS)
                    rows.append(dict(object=oname, N=N, ordering=nm.split(' p=')[0].split(' ')[0] if nm.startswith(('Zaremba', 'RAGA')) else nm,
                                     label=nm, w=w, NRMSE=nrmse(np.abs(xr), ref, mask)))
            print('done', oname, N, round(time.time() - t0), flush=True)
    df = pd.DataFrame(rows)
    df.to_csv(os.path.join(T2, 'v2c_sim.tsv'), sep='\t', index=False, float_format='%.6g')
    out = {}
    ok2 = ok3 = True
    for (oname, N), d in df.groupby(['object', 'N']):
        pv = d.pivot_table(index='w', columns='ordering', values='NRMSE')
        r = pv['Zaremba'] / pv['golden angle']
        nonfib = [w for w in r.index if w < N and w not in FIBW]
        mean_nf = float(r[nonfib].mean()); max_nf = float(r[nonfib].max()); at_N = float(r[N])
        out[f'{oname}_N{N}'] = dict(mean_ratio_nonfib=mean_nf, max_ratio_nonfib=max_nf, ratio_at_N=at_N,
                                    raga_vs_ga_median=float((pv['RAGA'] / pv['golden angle']).median()))
        ok2 &= (mean_nf <= 1.03 and max_nf <= 1.08); ok3 &= at_N <= 0.97
    out['C2_supported'] = bool(ok2); out['C3_supported'] = bool(ok3); out['elapsed_s'] = time.time() - t0
    json.dump(out, open(os.path.join(T2, 'v2c_sim_summary.json'), 'w'), indent=1)
    print(json.dumps(out, indent=1))


if __name__ == '__main__':
    {'real': real, 'sim': sim}[sys.argv[1]]()
