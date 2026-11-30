"""V2-A: window-targeted grid orderings vs SILVER-style continuous increment, golden angle and Zaremba ordering.
Gridding reconstruction as in v1 H3 (fast single-precision mode, amendment A4 of v1). Pre-registered in prereg_v2.md."""
import os, sys, math, json, time
import numpy as np
import pandas as pd
sys.path.insert(0, os.path.dirname(__file__))
from v2common import (T2, F2, NTEST, SEED, C_GRID, ZT, PHI, object_O1, object_O2, make_mask, noise_ratio, forward,
                      gap_stats_mult, nrmse, add_noise)
import h3_sim   # v1 module (recon_batch)

TARGETS = {'T24': (24,), 'T40': (40,), 'T16_48': (16, 48)}
OFF = [10, 20, 30, 60, 100]
NDRAW = 3


def grid_target(N, T):
    best = None
    for p in range(1, N // 2 + 1):
        if math.gcd(p, N) != 1:
            continue
        _, mu, _, mx, _ = gap_stats_mult(p, N, 3)
        obj = max(w * mx[w] / N for w in T)
        key = (round(obj, 12), round(mu, 12), p)
        if best is None or key < best[0]:
            best = (key, p, obj)
    return best[1], best[2]


def silver_style(T):
    a = np.arange(1, 50001) * 1e-5               # alpha in (0, 0.5]; mirror-symmetric
    wmax = max(T)
    pts = np.mod(np.outer(a, np.arange(wmax)), 1.0)
    obj = np.zeros(len(a))
    for w in T:
        s = np.sort(pts[:, :w], axis=1)
        g = np.diff(np.concatenate([s, s[:, :1] + 1.0], axis=1), axis=1).max(1)
        obj = np.maximum(obj, w * g)
    cand = np.flatnonzero(obj <= obj.min() + 1e-9)
    def mean_cov(al):
        p = np.mod(np.arange(200) * al, 1.0); vals = []
        for w in range(3, 201):
            s = np.sort(p[:w]); vals.append(w * np.diff(np.append(s, s[0] + 1)).max())
        return np.mean(vals)
    i = min(cand, key=lambda j: (mean_cov(a[j]), j))
    return float(a[i]), float(obj[i])


def main():
    t0 = time.time()
    ratio = noise_ratio()
    objs = {}
    for name, (x, S) in (('O2', object_O2()), ('O1', object_O1())):
        coils = S * x[None]
        ref = C_GRID * np.sqrt((np.abs(coils) ** 2).sum(0))
        # max|k| is the k = 0 sample, identical for every radial trajectory
        sigma = ratio * float(np.abs(forward(coils, np.array([0.0]))).max())
        objs[name] = dict(coils=coils, ref=ref, mask=make_mask(ref), sigma=sigma)
    rows = []; choices = {}
    for N in NTEST:
        for tname, T in TARGETS.items():
            pT, objT = grid_target(N, T)
            aT, objS = silver_style(T)
            pz = int(ZT.loc[N, 'p'])
            W = sorted(set([w for w in T if w < N] + [w for w in OFF if w < N and w not in T]))
            wmax = max(W); n = np.arange(wmax)
            ords = {'grid-targeted': np.pi * ((n * pT) % N) / N,
                    'SILVER-style': np.pi * np.mod(n * aT, 1.0),
                    'golden angle': np.mod(n * np.pi / PHI, np.pi),
                    'Zaremba': np.pi * ((n * pz) % N) / N}
            choices[f'N{N}_{tname}'] = dict(p_grid=pT, obj_grid=objT, alpha_silver=aT, obj_silver=objS, p_Z=pz)
            for oname, o in objs.items():
                C = o['coils'].shape[0]
                for nm, th in ords.items():
                    kc = forward(o['coils'], th)
                    sigma = o['sigma']
                    noise = np.stack([add_noise(np.zeros_like(kc), sigma, [SEED, N, d]) for d in range(NDRAW)], -1)
                    for w in W:
                        kk = (kc[:, :w, :, None] + noise[:, :w]).astype(np.complex64)
                        imgs = h3_sim.recon_batch(kk, th[:w])
                        e = [nrmse(imgs[d], o['ref'], o['mask']) for d in range(NDRAW)]
                        rows.append(dict(object=oname, N=N, target=tname, ordering=nm, w=w, on_target=w in T,
                                         NRMSE=float(np.mean(e)), NRMSE_sd=float(np.std(e))))
            print('done', N, tname, round(time.time() - t0), flush=True)
    df = pd.DataFrame(rows)
    df.to_csv(os.path.join(T2, 'v2a_targeted.tsv'), sep='\t', index=False, float_format='%.6g')
    json.dump(choices, open(os.path.join(T2, 'v2a_choices.json'), 'w'), indent=1)
    out = {}
    for oname in ('O2', 'O1'):
        d = df[df.object == oname].pivot_table(index=['N', 'target', 'w', 'on_target'], columns='ordering', values='NRMSE').reset_index()
        on = d[d.on_target]; off = d[~d.on_target]
        r_ga = on['grid-targeted'] / on['golden angle']; r_s = on['grid-targeted'] / on['SILVER-style']
        r_off = off['grid-targeted'] / off['golden angle']
        out[oname] = dict(n_on=int(len(on)), A1_fraction=float((r_ga <= 0.95).mean()), A1_median_ratio=float(r_ga.median()),
                          A2_fraction=float((r_s <= 1.02).mean()), A2_median_ratio=float(r_s.median()),
                          A3_median_offtarget_ratio=float(r_off.median()), A3_max_offtarget_ratio=float(r_off.max()),
                          silver_offtarget_median_ratio_vs_GA=float((off['SILVER-style'] / off['golden angle']).median()),
                          zaremba_on_target_median_ratio_vs_GA=float((on['Zaremba'] / on['golden angle']).median()))
        out[oname]['A1_supported'] = out[oname]['A1_fraction'] >= 0.8
        out[oname]['A2_supported'] = out[oname]['A2_fraction'] >= 0.8
        out[oname]['A3_supported'] = out[oname]['A3_median_offtarget_ratio'] <= 1.10
    json.dump(out, open(os.path.join(T2, 'v2a_summary.json'), 'w'), indent=1)
    print(json.dumps(out, indent=1))


if __name__ == '__main__':
    main()
