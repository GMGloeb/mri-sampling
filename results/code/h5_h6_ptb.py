"""Exploratory H5 (PTB continuous golden-angle radial T1 data, zenodo 20347380) and H6 (PTB 3D GRPE phantom, zenodo
4600937: phase-encoding-plane ordering). Everything here is exploratory lane; see idea_ledger.csv."""
import os, sys, math, json
import numpy as np
import h5py
import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt
from scipy import ndimage
from scipy.stats import spearmanr
sys.path.insert(0, os.path.dirname(__file__))
from mriio import DATA, RES
from arith import prefix_gaps, PHI, gap_stats, mult_order
from recon import grid_recon

T = os.path.join(RES, 'tables'); F = os.path.join(RES, 'figures')
FIB = {5, 8, 13, 21, 34, 55, 89}
out = {}


def distinct(vals, tol):
    v = np.sort(vals); c = 1
    for a, b in zip(v[:-1], v[1:]):
        if b - a > tol:
            c += 1
    return c


# ------------------------------------------------------------------ H5
def h5():
    base = os.path.join(DATA, 'zenodo_20347380')
    k = np.load(os.path.join(base, 't1_golden_radial.npy'))          # (360 readout, 400 spokes, 16 coils)
    with h5py.File(os.path.join(base, 't1_golden_radial_header.h5'), 'r') as f:
        tr = f['w']['data']['traj'][:]
    ang = np.array([math.atan2(*(np.asarray(t).reshape(-1, 2)[-1] - np.asarray(t).reshape(-1, 2)[0])[::-1]) for t in tr])
    nread = k.shape[0]
    # echo position
    m = (np.abs(k) ** 2).sum(2); i0 = np.arange(nread // 2 - 5, nread // 2 + 5)
    cen = float(((m[i0] * i0[:, None]).sum(0) / m[i0].sum(0)).mean())
    shift = -(cen - nread / 2)
    full = grid_recon(k, ang, shift=shift, nimg=nread // 2)
    thr = full > 0.25 * np.percentile(full, 99)
    lab, _ = ndimage.label(thr)
    obj = ndimage.binary_fill_holes(lab == (np.argmax(np.bincount(lab.ravel())[1:]) + 1))
    n = nread // 2
    rr = np.hypot(*(np.mgrid[:n, :n] - n / 2))
    bg = (~ndimage.binary_dilation(obj, iterations=4)) & (rr < 0.48 * n)
    rows = []
    for b in [8, 9, 10, 11, 12, 13, 14, 15, 16, 18, 20, 21, 22, 24, 26, 30, 33, 34, 35, 40, 45, 50, 55, 60]:
        nb = 400 // b
        arts = []; ngaps = []; ngs = []
        for j in range(nb):
            sl = slice(j * b, (j + 1) * b)
            th = np.mod(ang[sl], np.pi)
            g = prefix_gaps(th, np.pi)
            ngaps.append(distinct(g, 1e-6)); ngs.append(b * g.max() / np.pi)
            img = grid_recon(k[:, sl, :], ang[sl], shift=shift, nimg=n)
            arts.append(img[bg].std() / img[obj].mean())
        rows.append(dict(b=b, fib=b in FIB, n_bins=nb, distinct_gaps_max=int(max(ngaps)),
                         normgap_mean=float(np.mean(ngs)), artefact_mean=float(np.mean(arts)),
                         artefact_sd=float(np.std(arts))))
    import pandas as pd
    df = pd.DataFrame(rows)
    df.to_csv(os.path.join(T, 'h5_ptb_bins.tsv'), sep='\t', index=False, float_format='%.5g')
    # Fibonacci vs neighbours: residual of artefact after a log-log fit on b (artefact ~ b^-gamma)
    X = np.log(df.b); Y = np.log(df.artefact_mean)
    c1, c0 = np.polyfit(X[~df.fib], Y[~df.fib], 1)
    df['resid'] = Y - (c0 + c1 * X)
    out['H5'] = dict(echo_centroid=cen, rows=len(df), fib_mean_resid=float(df[df.fib].resid.mean()),
                     nonfib_mean_resid=float(df[~df.fib].resid.mean()),
                     fib_two_gap=bool((df[df.fib].distinct_gaps_max <= 2).all()),
                     nonfib_three_gap_fraction=float((df[~df.fib].distinct_gaps_max == 3).mean()),
                     spearman_resid_vs_normgap=float(spearmanr(df.normgap_mean, df.resid).correlation),
                     fit_slope=float(c1))
    fig, ax = plt.subplots(1, 2, figsize=(12, 4.2))
    ax[0].loglog(df.b, df.artefact_mean, 'o-', color='0.5')
    ax[0].loglog(df[df.fib].b, df[df.fib].artefact_mean, 'o', color='C3', label='Fibonacci bin size')
    ax[0].set_xlabel('bin size b (consecutive golden-angle spokes)'); ax[0].set_ylabel('background streak level / object mean')
    ax[0].legend(); ax[0].set_title('H5: PTB continuous golden-angle T1 data (400 spokes)')
    ax[1].plot(df.normgap_mean, df.resid, 'o', color='0.5'); ax[1].plot(df[df.fib].normgap_mean, df[df.fib].resid, 'o', color='C3')
    ax[1].set_xlabel('mean normalised max gap b·G/π'); ax[1].set_ylabel('log artefact residual (vs non-Fibonacci fit)')
    plt.tight_layout(); plt.savefig(os.path.join(F, 'h5_ptb_bins.png'), dpi=100); plt.close()


# ------------------------------------------------------------------ H6
def h6():
    path = os.path.join(DATA, 'zenodo_4600937', 'ResPhantom_CV_nav_GRPE_itl_ismrmrd.h5')
    with h5py.File(path, 'r') as f:
        d = f['dataset']['data']
        head = d['head'][:]
        tr = d['traj'][:]
    flags = head['flags']
    e1 = head['idx']['kspace_encode_step_1']; e2 = head['idx']['kspace_encode_step_2']
    pe = np.array([np.asarray(t).reshape(-1, 3)[0, 1:] for t in tr])       # (ky, kz) per acquisition
    rad = np.hypot(pe[:, 0], pe[:, 1]); ang = np.mod(np.arctan2(pe[:, 1], pe[:, 0]), np.pi)
    img_acq = (flags == 0)
    out['H6_flags'] = {int(k): int(v) for k, v in zip(*np.unique(flags, return_counts=True))}
    # radial lines in the PE plane: group by e2 (hypothesis: e2 = radial line index, e1 = position along line)
    lines = {}
    for i in np.flatnonzero(img_acq):
        lines.setdefault(int(e2[i]), []).append(i)
    line_ang = {}
    for L, idx in lines.items():
        a = ang[idx][rad[idx] > 1e-6]
        if len(a):
            line_ang[L] = float(np.angle(np.exp(2j * a).mean()) / 2 % np.pi)
    # temporal order of lines: first acquisition time of each line
    first = sorted(lines, key=lambda L: min(lines[L]))
    seq = np.array([line_ang[L] for L in first if L in line_ang])
    nl = len(seq)
    incr = np.degrees(np.mod(np.diff(seq), np.pi))
    # prefix gap statistics of the acquired line order, golden angle, and the Zaremba ordering for the same count
    def irr_M(th):
        best = 0
        for w in range(3, len(th) + 1):
            g = prefix_gaps(th[:w], np.pi); best = max(best, w * g.max() / np.pi)
        return best
    import pandas as pd
    ZT = pd.read_csv(os.path.join(T, 'zaremba_orderings.tsv'), sep='\t').set_index('N')
    res = dict(n_lines=nl, increment_deg_median=float(np.median(incr)), increment_deg_unique=sorted(set(np.round(incr, 2)))[:6],
               acquired_M=irr_M(seq), golden_M_same_count=irr_M(np.mod(np.arange(nl) * np.pi / PHI, np.pi)))
    if nl in ZT.index:
        pz = int(ZT.loc[nl, 'p']); res['zaremba_p'] = pz; res['zaremba_M'] = float(ZT.loc[nl, 'M'])
    # number of acquisitions per line and interleaving
    res['acq_per_line_unique'] = sorted({len(v) for v in lines.values()})[:5]
    res['radius_unique_count'] = int(len(np.unique(np.round(rad[img_acq], 4))))
    out['H6'] = res


if __name__ == '__main__':
    h5(); h6()
    with open(os.path.join(T, 'h5_h6_summary.json'), 'w') as f:
        json.dump(out, f, indent=1, default=str)
    print(json.dumps(out, indent=1, default=str))
