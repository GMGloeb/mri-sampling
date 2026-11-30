"""Exploratory H4: kooshball (3D radial) orderings. Parameter-square sequences mapped to the hemisphere by the
area-preserving map (z = u, azimuth = 2*pi*v); full spokes => directions d and -d are the same line.
Metrics per prefix: distinct nearest-neighbour distances on the parameter torus (TC03), normalised separation and
covering radius on the line manifold, window-start variability (lattice analogue of rotation equivalence)."""
import os, sys, math, json
import numpy as np
from scipy.spatial import cKDTree
import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt
sys.path.insert(0, os.path.dirname(__file__))
from mriio import RES
from arith import PHI

T = os.path.join(RES, 'tables'); F = os.path.join(RES, 'figures')
rng0 = np.random.default_rng(20261128)

# cubic constants
g2 = np.real([r for r in np.roots([1, 0, 1, -1]) if abs(r.imag) < 1e-12][0])     # x^3 + x - 1 = 0 -> 0.6823
GM = (g2 ** 2, g2)                                                                 # Chan et al. 2D golden means
rho = np.real([r for r in np.roots([1, 0, -1, -1]) if abs(r.imag) < 1e-12][0])     # plastic number 1.3247
PL = (1 / rho, 1 / rho ** 2)


def to_lines(u, v):
    z = u; phi = 2 * np.pi * v
    s = np.sqrt(np.maximum(0, 1 - z ** 2))
    return np.stack([s * np.cos(phi), s * np.sin(phi), z], 1)


def line_tree_dist(P, Q):
    """angular distance between lines (min over +-), for query Q against points P; returns array."""
    A = np.vstack([P, -P])
    t = cKDTree(A)
    d, _ = t.query(Q, k=1)
    return 2 * np.arcsin(np.clip(d / 2, 0, 1))


def nn_line_sep(P):
    A = np.vstack([P, -P]); t = cKDTree(A)
    d, _ = t.query(P, k=3)
    # nearest other than itself (k=1) and its antipode (distance 2)
    dd = np.where(d[:, 1] < 1.999, d[:, 1], d[:, 2])
    return 2 * np.arcsin(np.clip(dd / 2, 0, 1))


TEST = None


def covering(P):
    global TEST
    if TEST is None:
        M = 20000
        i = np.arange(M) + 0.5
        z = i / M; ph = 2 * np.pi * i / PHI
        s = np.sqrt(1 - z ** 2)
        TEST = np.stack([s * np.cos(ph), s * np.sin(ph), z], 1)
    return float(line_tree_dist(P, TEST).max())


def torus_nn_distinct(U, tol=1e-7):
    t = cKDTree(U, boxsize=1.0 + 1e-12)
    d, _ = t.query(U, k=2)
    v = np.sort(d[:, 1]); c = 1
    for a, b in zip(v[:-1], v[1:]):
        if b - a > tol * max(1e-12, b):
            c += 1
    return c


def seqs(N, a_lat):
    n = np.arange(N)
    out = {
        '2D golden means (Chan 2009)': (np.mod(n * GM[0], 1), np.mod(n * GM[1], 1)),
        'plastic Kronecker': (np.mod(n * PL[0], 1), np.mod(n * PL[1], 1)),
        f'rank-1 lattice (1,a,a^2), a={a_lat}': (np.mod(n * a_lat / N, 1), np.mod(n * (a_lat * a_lat % N) / N, 1)),
        'random': (rng0.random(N), rng0.random(N)),
    }
    return out


def search_lattice(N, ws):
    best = None
    for a in range(2, N):
        if math.gcd(a, N) != 1:
            continue
        b = a * a % N
        n = np.arange(N)
        U = np.stack([np.mod(n * a / N, 1), np.mod(n * b / N, 1)], 1)
        worst = np.inf
        for w in ws:
            t = cKDTree(U[:w], boxsize=1.0 + 1e-12)
            d, _ = t.query(U[:w], k=2)
            worst = min(worst, d[:, 1].min() * math.sqrt(w))
        if best is None or worst > best[1]:
            best = (a, worst)
    return best


def main():
    res = {}
    for N in (987, 1000):
        ws = sorted(set(np.unique(np.round(np.logspace(1, math.log10(N), 25)).astype(int)).tolist()))
        a_lat, sep = search_lattice(N, ws)
        S = seqs(N, a_lat)
        rN = {}
        for nm, (u, v) in S.items():
            U = np.stack([u, v], 1); P = to_lines(u, v)
            nd = [torus_nn_distinct(U[:w]) for w in ws]
            sepn = [float(nn_line_sep(P[:w]).min() * math.sqrt(w)) for w in ws]
            cov = [covering(P[:w]) * math.sqrt(w) for w in ws]
            # window-start variability at w = 100 (lattice analogue of rotation equivalence)
            w = 100; starts = [0, N // 3, 2 * N // 3]
            Uu = np.concatenate([U, U]); Pp = np.concatenate([P, P])
            cov_s = [covering(Pp[s:s + w]) * math.sqrt(w) for s in starts]
            nd_s = [torus_nn_distinct(Uu[s:s + w]) for s in starts]
            rN[nm] = dict(max_distinct_torus_NN=int(max(nd)), worst_norm_separation=float(min(sepn)),
                          worst_norm_covering=float(max(cov)), median_norm_covering=float(np.median(cov)),
                          w100_cov_by_start=cov_s, w100_cov_CV=float(np.std(cov_s) / np.mean(cov_s)),
                          w100_distinct_by_start=nd_s)
        rN['lattice_search'] = dict(a=a_lat, worst_torus_sep=sep)
        res[N] = rN
    with open(os.path.join(T, 'h4_3d.json'), 'w') as f:
        json.dump(res, f, indent=1, default=str)
    print(json.dumps(res, indent=1, default=str))
    # figure: covering vs w for N = 1000
    N = 1000
    ws = sorted(set(np.unique(np.round(np.logspace(1, 3, 25)).astype(int)).tolist()))
    S = seqs(N, res[N]['lattice_search']['a'])
    plt.figure(figsize=(6.5, 4.2))
    for nm, (u, v) in S.items():
        P = to_lines(u, v)
        plt.plot(ws, [covering(P[:w]) * math.sqrt(w) for w in ws], 'o-', ms=3, label=nm)
    plt.xscale('log'); plt.xlabel('prefix w (spokes)'); plt.ylabel('covering radius × √w (rad)')
    plt.title('H4 (exploratory): 3D radial line coverage, N = 1000'); plt.legend(fontsize=7)
    plt.tight_layout(); plt.savefig(os.path.join(F, 'h4_3d_covering.png'), dpi=100); plt.close()


if __name__ == '__main__':
    main()
