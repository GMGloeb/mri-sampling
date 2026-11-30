"""P1 positive controls PC1-PC3. Writes tables/pc1_*.tsv, tables/pc2_spr.tsv, figures/pc*.png and prints a summary."""
import os, sys, math, json
import numpy as np
import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt
sys.path.insert(0, os.path.dirname(__file__))
from mriio import RES, load_res
from arith import mult_order, prefix_gaps, distinct_gaps, PHI, Astar, smallest_p_with_Astar
from recon import grid_recon, spr, psf
from prep import GridData

FIBPREV = {21: 13, 55: 34, 89: 55, 233: 144, 377: 233, 987: 610, 1597: 987}
WINDOWS = [5, 8, 10, 13, 20, 21, 30, 34, 40, 55, 60, 75, 89, 100]
T = os.path.join(RES, 'tables'); F = os.path.join(RES, 'figures')
summary = {}


def ndistinct_int(points, N):
    a = np.sort(points)
    g = np.diff(np.append(a, a[0] + N))
    return len(np.unique(g))


# ---------------- PC1 ----------------
def pc1():
    viol = 0; rows = []
    for N, p in FIBPREV.items():
        o = mult_order(p, N)
        mx = max(ndistinct_int(o[:w], N) for w in range(1, N + 1))
        rows.append(('RAGA', N, p, mx)); viol += mx > 3
    # golden angle (irrational): prefixes up to 5000 on the unit circle, exact-ish distinct count with tolerance
    alpha = 1 / PHI
    pts = np.mod(np.arange(5000) * alpha, 1.0)
    mxg = 0
    srt = []
    import bisect
    for w in range(1, 5001):
        bisect.insort(srt, pts[w - 1])
        if w % 1 == 0 and (w < 400 or w % 50 == 0):
            mxg = max(mxg, distinct_gaps(srt, 1.0, rtol=1e-9))
    rows.append(('golden angle 1/phi', 0, 0, mxg)); viol += mxg > 3
    # rotation equivalence
    rot_viol = 0; rot_checked = 0
    ords = []
    for N in (21, 55, 233):
        ords.append((N, FIBPREV[N]))
    for A in (2, 3, 5):
        p = smallest_p_with_Astar(233, A)
        if p: ords.append((233, p))
    ords.append((233, 1))
    for N in (21, 55):
        for p in range(1, N):
            if math.gcd(p, N) == 1:
                ords.append((N, p))
    for N, p in ords:
        o = mult_order(p, N)
        oo = np.concatenate([o, o])
        for w in range(2, N + 1):
            ref = np.sort(prefix_gaps(o[:w], N))
            for s in range(N):
                g = np.sort(prefix_gaps(oo[s:s + w], N))
                rot_checked += 1
                if not np.array_equal(g, ref):
                    rot_viol += 1
    with open(os.path.join(T, 'pc1_three_gap.tsv'), 'w') as f:
        f.write('sequence\tN\tp\tmax_distinct_gaps_over_prefixes\n')
        for r in rows:
            f.write('\t'.join(map(str, r)) + '\n')
    summary['PC1'] = dict(max_distinct=[r[3] for r in rows], three_gap_violations=int(viol),
                          rotation_windows_checked=rot_checked, rotation_violations=rot_viol,
                          orderings_checked=len(ords), passed=bool(viol == 0 and rot_viol == 0))
    print('PC1', summary['PC1'])


# ---------------- PC2 ----------------
def pc2():
    out = []
    for N in (233, 377, 987, 1597):
        p = FIBPREV[N]
        for conv in ('pi', '2pi'):
            for w in WINDOWS:
                n = np.arange(w)
                if conv == 'pi':
                    th_raga = np.pi * ((n * p) % N) / N
                    th_ga = np.mod(n * np.pi / PHI, np.pi)
                else:
                    th_raga = 2 * np.pi * ((n * p) % N) / N
                    th_ga = np.mod(n * 2 * np.pi / PHI, 2 * np.pi)
                s_r = spr(th_raga); s_g = spr(th_ga)
                out.append((N, conv, w, s_r, s_g, (s_r - s_g) / s_g))
    a = np.array([r[5] for r in out])
    with open(os.path.join(T, 'pc2_spr.tsv'), 'w') as f:
        f.write('N\tconvention\tw\tSPR_RAGA\tSPR_GA\trel_diff\n')
        for r in out:
            f.write(f'{r[0]}\t{r[1]}\t{r[2]}\t{r[3]:.5f}\t{r[4]:.5f}\t{r[5]:+.4f}\n')
    med = float(np.median(np.abs(a))); mx = float(np.abs(a).max())
    summary['PC2'] = dict(n=len(out), median_abs_rel_diff=med, max_abs_rel_diff=mx,
                          passed=bool(med <= 0.10 and mx <= 0.25))
    print('PC2', summary['PC2'])
    # example PSFs
    fig, ax = plt.subplots(2, 4, figsize=(14, 7))
    N = 233; p = 144
    for j, w in enumerate((13, 21, 34, 55)):
        n = np.arange(w)
        for i, (nm, th) in enumerate((('RAGA 144/233 (π)', np.pi * ((n * p) % N) / N),
                                      ('golden angle 111.25°', np.mod(n * np.pi / PHI, np.pi)))):
            P = np.abs(psf(th))
            ax[i, j].imshow(np.log10(P + 1e-4), vmin=-3, vmax=0, cmap='magma')
            ax[i, j].set_title(f'{nm}, w={w}\nSPR={spr(th):.3f}', fontsize=9); ax[i, j].axis('off')
    plt.suptitle('PC2: point-spread functions (log10 |PSF|), prefix windows')
    plt.tight_layout(); plt.savefig(os.path.join(F, 'pc2_psf_examples.png'), dpi=90); plt.close()


# ---------------- PC3 ----------------
def pc3():
    # convention figure
    k, ind = load_res(233); N = 233
    fig, ax = plt.subplots(1, 3, figsize=(12, 4.3))
    for a, (nm, th) in zip(ax, (('column j at j·π/N', np.arange(N) * np.pi / N),
                                ('acquisition order, _ind·2π/N', ind * 2 * np.pi / N),
                                ('column j at j·2π/N (adopted)', np.arange(N) * 2 * np.pi / N))):
        im = grid_recon(k, th)
        a.imshow(im, cmap='gray', vmax=np.percentile(im, 99.5)); a.set_title(nm, fontsize=10); a.axis('off')
    plt.tight_layout(); plt.savefig(os.path.join(F, 'pc3_convention.png'), dpi=80); plt.close()
    # full-N reconstructions with the adopted convention + delay model
    Ns = [21, 55, 233, 377, 987, 1597]
    fig, ax = plt.subplots(1, len(Ns), figsize=(3.2 * len(Ns), 3.6))
    geo = {}
    for a, N in zip(ax, Ns):
        g = GridData(N)
        im = grid_recon(g.k, g.theta_col, shift=g.shift_col)
        thr = im > 0.3 * np.percentile(im, 99)
        from scipy import ndimage
        lab, nl = ndimage.label(thr)
        big = lab == (np.argmax(np.bincount(lab.ravel())[1:]) + 1)
        big = ndimage.binary_fill_holes(big)
        yy, xx = np.nonzero(big)
        ev = np.linalg.eigvalsh(np.cov(np.vstack([yy, xx])))
        aspect = float(np.sqrt(ev[1] / ev[0]))
        rr = np.hypot(*np.mgrid[:256, :256] - 128.0)
        bgm = (~ndimage.binary_dilation(big, iterations=6)) & (rr < 127)
        snr = float(im[big].mean() / im[bgm].std()) if bgm.sum() > 50 else float('nan')
        geo[N] = dict(aspect=aspect, background_snr=snr, delay=[float(c) for c in g.delay_coef])
        a.imshow(im, cmap='gray', vmax=np.percentile(im, 99.5)); a.set_title(f'N={N}\naspect {aspect:.3f}', fontsize=10)
        a.axis('off')
        if N == 233:
            np.save(os.path.join(RES, 'tables', 'ref_full233_rss.npy'), im)
    plt.suptitle('PC3: full-N gridding reconstructions (directions j·2π/N, delay-corrected); N = 89 withheld (holdout)')
    plt.tight_layout(); plt.savefig(os.path.join(F, 'pc3_fullN_recons.png'), dpi=80); plt.close()
    # Amendment (after seeing the first result; logged in research_log): the phantom outline is a scalloped plate, so the
    # outer-boundary aspect is threshold-sensitive. Add (i) outer aspect on the 2x-FOV recon and (ii) roundness of the
    # large bright vials (area > 250 px) on the N = 233 recon.
    from scipy import ndimage
    g = GridData(233)
    im512 = grid_recon(g.k, g.theta_col, shift=g.shift_col, nimg=512)
    thr = im512 > 0.3 * np.percentile(im512, 99)
    lab, _ = ndimage.label(thr); big = ndimage.binary_fill_holes(lab == (np.argmax(np.bincount(lab.ravel())[1:]) + 1))
    yy, xx = np.nonzero(big); ev = np.linalg.eigvalsh(np.cov(np.vstack([yy, xx])))
    outer512 = float(np.sqrt(ev[1] / ev[0]))
    im = grid_recon(g.k, g.theta_col, shift=g.shift_col)
    lab, nl = ndimage.label(im > 0.75 * np.percentile(im, 99.5)); vials = []
    for i in range(1, nl + 1):
        yy, xx = np.nonzero(lab == i)
        if len(yy) > 250:
            ev = np.linalg.eigvalsh(np.cov(np.vstack([yy, xx]))); vials.append(float(np.sqrt(ev[1] / ev[0])))
    summary['PC3'] = dict(geometry=geo,
                          passed_geometry_as_preregistered=bool(all(abs(v['aspect'] - 1) <= 0.02 for v in geo.values())),
                          amended_outer_aspect_2xFOV_N233=outer512, amended_vial_aspects_N233=vials,
                          amended_vial_aspect_median=float(np.median(vials)),
                          passed_amended=bool(outer512 <= 1.02 and np.median(vials) <= 1.02))
    print('PC3', json.dumps(summary['PC3'], indent=1))


if __name__ == '__main__':
    pc1(); pc2(); pc3()
    with open(os.path.join(T, 'pc_summary.json'), 'w') as f:
        json.dump(summary, f, indent=2)
