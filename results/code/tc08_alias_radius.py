"""Exploratory TC08: does the largest angular gap predict where aliasing starts in the PSF? Trajectories only, N = 233."""
import os, sys, json, math
import numpy as np
from scipy.stats import spearmanr
sys.path.insert(0, os.path.dirname(__file__))
from mriio import RES
from arith import prefix_gaps, mult_order, Astar
from recon import psf

T = os.path.join(RES, 'tables')
N = 233
WIN = [5, 8, 10, 13, 20, 21, 30, 34, 40, 55, 60, 75, 89, 100]
ords = {144: mult_order(144, N), 64: mult_order(64, N), 40: mult_order(40, N), 34: mult_order(34, N), 1: mult_order(1, N)}
rng = np.random.default_rng([20261128, N])
for i in range(20):
    ords[f'r{i}'] = rng.permutation(N)
n = 256; c = n // 2
yy, xx = np.mgrid[:n, :n]; rr = np.hypot(yy - c, xx - c); ri = np.round(rr).astype(int)
rows = []
for nm, seq in ords.items():
    for w in WIN:
        lines = seq[:w]
        th = np.pi * lines / N
        P = np.abs(psf(th))
        ring = np.zeros(c + 1)
        for r in range(4, c + 1):
            sel = ri == r
            ring[r] = P[sel].max()
        side = ring[4:].max()
        r_on = int(np.argmax(ring[4:] >= 0.5 * side) + 4)
        G = prefix_gaps(lines.astype(float), N).max() * math.pi / N      # radians
        rows.append(dict(ordering=str(nm), w=w, G_rad=G, r_onset=r_on, prod=r_on * G, SPR=float(side)))
prod = np.array([r['prod'] for r in rows]); G = np.array([r['G_rad'] for r in rows]); ron = np.array([r['r_onset'] for r in rows])
spr = np.array([r['SPR'] for r in rows]); ww = np.array([r['w'] for r in rows])
out = dict(n=len(rows), prod_median=float(np.median(prod)), prod_CV=float(prod.std() / prod.mean()),
           spearman_ronset_invG=float(spearmanr(ron, 1 / G).correlation),
           spearman_SPR_G=float(spearmanr(spr, G).correlation), spearman_SPR_w=float(spearmanr(spr, ww).correlation),
           prod_CV_excluding_sequential=float(prod[[r['ordering'] != '1' for r in rows]].std() /
                                              prod[[r['ordering'] != '1' for r in rows]].mean()))
with open(os.path.join(T, 'tc08_alias_radius.json'), 'w') as f:
    json.dump(dict(summary=out, rows=rows), f, indent=1)
print(json.dumps(out, indent=1))
