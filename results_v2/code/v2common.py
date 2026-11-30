"""Shared pieces for the v2 round: objects O1/O2, orderings, noise, gridding and CG-SENSE reconstruction."""
import os, sys, math, json
import numpy as np
import pandas as pd
from scipy import ndimage

HERE = os.path.dirname(os.path.abspath(__file__))
V1CODE = os.path.abspath(os.path.join(HERE, '..', '..', 'results', 'code'))
sys.path.insert(0, V1CODE)
from mriio import load_res                                   # noqa: E402
from arith import PHI, gap_stats_mult, mult_order, prefix_gaps  # noqa: E402
from recon import grid_recon, forward, nrmse, radial_coords    # noqa: E402
from prep import GridData                                      # noqa: E402
import finufft                                                 # noqa: E402

RES2 = os.path.abspath(os.path.join(HERE, '..'))
T2 = os.path.join(RES2, 'tables'); F2 = os.path.join(RES2, 'figures')
V1T = os.path.abspath(os.path.join(HERE, '..', '..', 'results', 'tables'))
SEED = 20261130
C_GRID = 332.19
NTEST = [72, 150, 240, 320, 450]
FIB = [21, 34, 55, 89, 144, 233, 377, 610, 987]
FIBW = {5, 8, 13, 21, 34, 55, 89, 144, 233}
ZT = pd.read_csv(os.path.join(V1T, 'zaremba_orderings.tsv'), sep='\t').set_index('N')


def make_mask(ref):
    m = ref > 0.3 * np.percentile(ref, 99)
    lab, _ = ndimage.label(m)
    m = lab == (np.argmax(np.bincount(lab.ravel())[1:]) + 1)
    return ndimage.binary_fill_holes(m)


def noise_ratio():
    """sigma_real / max|k_real| from S0233 (outer 16 readout samples each end, robust)."""
    k, _ = load_res(233)
    edge = np.concatenate([k[:16].ravel(), k[-16:].ravel()])
    v = np.concatenate([edge.real, edge.imag])
    sig = 1.4826 * np.median(np.abs(v - np.median(v)))
    return float(sig / np.abs(k).max())


def object_O1():
    """v1 ground truth: ESPIRiT maps (18 coils) and complex image from full-233 gridding."""
    import sigpy as sp, sigpy.mri as mr
    g = GridData(233)
    _, coils = grid_recon(g.k, g.theta_col, shift=g.shift_col, return_coils=True)
    S = mr.app.EspiritCalib(sp.fft(coils, axes=(-2, -1)), calib_width=24, thresh=0.02, crop=0.95, show_pbar=False).run()
    den = (np.abs(S) ** 2).sum(0); supp = den > 1e-6
    x = np.where(supp, (np.conj(S) * coils).sum(0) / np.where(supp, den, 1), 0)
    return x, S


def object_O2(n=256):
    """New digital object: modified Shepp-Logan with smooth phase and 8 synthetic coils."""
    from skimage.data import shepp_logan_phantom
    from skimage.transform import resize
    sl = shepp_logan_phantom()                                  # 400 x 400
    img = resize(sl, (n * 4, n * 4), order=1, anti_aliasing=False)
    img = img.reshape(n, 4, n, 4).mean((1, 3))                   # 4x4 anti-aliased down-sampling
    yy, xx = np.mgrid[:n, :n] - n / 2
    x = img * np.exp(1j * (0.6 * (xx / 128) ** 2 + 0.3 * yy / 128))
    S = []
    for c in range(8):
        a = c * np.pi / 4
        cx, cy = 150 * np.cos(a), 150 * np.sin(a)
        mag = np.exp(-((xx - cx) ** 2 + (yy - cy) ** 2) / (2 * 110.0 ** 2))
        ph = np.exp(1j * (0.01 * (xx * np.cos(a) + yy * np.sin(a)) + c))
        S.append(mag * ph)
    S = np.array(S)
    nrm = np.sqrt((np.abs(S) ** 2).sum(0))
    S = S / nrm[None]
    return x, S


def orderings_basic(N):
    n = np.arange(N)
    pz = int(ZT.loc[N, 'p'])
    Nf = sorted([f for f in FIB if f != N], key=lambda f: (abs(f - N), -f))[0]
    pf = FIB[FIB.index(Nf) - 1]
    return {
        f'Zaremba p={pz}': np.pi * ((n * pz) % N) / N,
        'golden angle': np.mod(n * np.pi / PHI, np.pi),
        f'RAGA {pf}/{Nf}': np.pi * ((n * pf) % Nf) / Nf,
    }


def add_noise(k, sigma, seed):
    rng = np.random.default_rng(seed)
    return k + (rng.standard_normal(k.shape) + 1j * rng.standard_normal(k.shape)) * sigma / np.sqrt(2)


# ------------------------------------------------------------------ CG-SENSE
class SenseOp:
    """A: image (n,n) -> k-space samples (C, M) for given coil maps S (C,n,n) and coordinates."""

    def __init__(self, S, kx, ky, eps=1e-6):
        self.S = S.astype(np.complex128)
        self.C, self.n, _ = S.shape
        self.p2 = finufft.Plan(2, (self.n, self.n), n_trans=self.C, eps=eps, isign=-1)
        self.p1 = finufft.Plan(1, (self.n, self.n), n_trans=self.C, eps=eps, isign=1)
        self.p2.setpts(kx, ky); self.p1.setpts(kx, ky)

    def A(self, x):
        return self.p2.execute(np.ascontiguousarray(self.S * x[None], dtype=np.complex128))

    def AH(self, y):
        return (np.conj(self.S) * self.p1.execute(np.ascontiguousarray(y, dtype=np.complex128))).sum(0)

    def normal(self, x):
        return self.AH(self.A(x))


def cg_sense(op, y, iters=30):
    b = op.AH(y)
    x = np.zeros_like(b); r = b.copy(); p = r.copy(); rs = np.vdot(r, r).real
    for _ in range(iters):
        Ap = op.normal(p)
        a = rs / np.vdot(p, Ap).real
        x = x + a * p; r = r - a * Ap
        rs2 = np.vdot(r, r).real
        p = r + (rs2 / rs) * p; rs = rs2
    return x


def coords(theta, nread=512, shift=0.0):
    kx, ky, _ = radial_coords(theta, nread, shift)
    return kx.ravel(order='F'), ky.ravel(order='F')


def to_samples(k):
    """(nread, S, C) -> (C, nread*S) in the same order as coords()."""
    nread, S, C = k.shape
    return k.reshape(nread * S, C, order='F').T.copy()
