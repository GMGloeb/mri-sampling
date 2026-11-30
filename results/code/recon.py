"""Radial reconstruction and trajectory metrics (primary pipeline: NUFFT gridding + Voronoi-angular DCF + RSS).

Conventions (validated in PC3; see results/data_audit.md):
  * readout sample i in 0..nread-1 sits at radial position r = i - nread/2 + shift (units of the oversampled-FOV k step)
  * spoke angle for grid index j on an N-grid: theta = j * pi / N  (full spokes over pi)
  * NUFFT coordinate: x = pi * r / (nread/2)  -> image of size nread/2 = field of view with 2x readout oversampling removed
"""
import numpy as np
import finufft

NREAD = 512
NIMG = NREAD // 2


def radial_coords(theta, nread=NREAD, shift=0.0):
    """theta: (S,) spoke angles in radians. shift: scalar or (S,) per-spoke echo shift in samples."""
    theta = np.asarray(theta, float)
    shift = np.broadcast_to(np.asarray(shift, float), theta.shape)
    r = np.arange(nread)[:, None] - nread / 2 + shift[None, :]           # (nread, S)
    x = np.pi * r / (nread / 2)
    kx = x * np.cos(theta)[None, :]
    ky = x * np.sin(theta)[None, :]
    return kx, ky, r


def angular_voronoi(theta, period=np.pi):
    """Angular Voronoi weights (radians) for full spokes whose lines repeat with `period` (= pi).
    Duplicate angles share their cell equally. Sum of weights = period."""
    t = np.mod(np.asarray(theta, float), period)
    order = np.argsort(t, kind='stable')
    ts = t[order]
    # unique angles with multiplicity
    uniq, inv, cnt = np.unique(np.round(ts, 12), return_inverse=True, return_counts=True)
    if len(uniq) == 1:
        wu = np.array([period])
    else:
        nxt = np.roll(uniq, -1); nxt[-1] += period
        prv = np.roll(uniq, 1); prv[0] -= period
        wu = (nxt - prv) / 2
    w_sorted = wu[inv] / cnt[inv]
    w = np.empty_like(w_sorted)
    w[order] = w_sorted
    return w


def dcf(theta, r, center=0.25):
    """Density compensation: max(|r|, center) times angular Voronoi weight. Shape (nread, S)."""
    ang = angular_voronoi(theta)
    return np.maximum(np.abs(r), center) * ang[None, :]


def grid_recon(kdata, theta, shift=0.0, nimg=NIMG, eps=1e-7, return_coils=False):
    """kdata: (nread, S, C) complex. Returns RSS magnitude image (nimg, nimg) [and complex coil images]."""
    nread, S, C = kdata.shape
    kx, ky, r = radial_coords(theta, nread, shift)
    w = dcf(theta, r)
    c = (kdata * w[:, :, None]).reshape(nread * S, C, order='F').T.copy()   # (C, M)
    xk = kx.ravel(order='F'); yk = ky.ravel(order='F')
    imgs = finufft.nufft2d1(xk, yk, c.astype(np.complex128), (nimg, nimg), eps=eps, isign=1)
    imgs = imgs / (np.pi * nread / 2)        # arbitrary but fixed scale
    rss = np.sqrt((np.abs(imgs) ** 2).sum(0))
    if return_coils:
        return rss, imgs
    return rss


def forward(coil_imgs, theta, nread=NREAD, shift=0.0, eps=1e-7):
    """Inverse of grid_recon's adjoint model: coil images (C, n, n) -> k-space (nread, S, C)."""
    C = coil_imgs.shape[0]
    kx, ky, r = radial_coords(theta, nread, shift)
    xk = kx.ravel(order='F'); yk = ky.ravel(order='F')
    k = finufft.nufft2d2(xk, yk, coil_imgs.astype(np.complex128), eps=eps, isign=-1)   # (C, M)
    return k.T.reshape(nread, len(theta), C, order='F')


def psf(theta, nread=NREAD, nimg=NIMG, eps=1e-7):
    """Point-spread function of a trajectory with the same DCF (complex, peak-normalised, centred)."""
    kx, ky, r = radial_coords(theta, nread, 0.0)
    w = dcf(theta, r)
    p = finufft.nufft2d1(kx.ravel(order='F'), ky.ravel(order='F'), w.ravel(order='F').astype(np.complex128),
                         (nimg, nimg), eps=eps, isign=1)
    c = nimg // 2
    return p / p[c, c]


def spr(theta, exclusion_radius=3.0, nread=NREAD, nimg=NIMG, fov_radius=None):
    """Sidelobe-to-peak ratio: max |PSF| outside a disc of `exclusion_radius` pixels, divided by the peak.
    If fov_radius is given, only pixels within that radius are considered (sidelobes inside the FOV)."""
    p = np.abs(psf(theta, nread, nimg))
    c = nimg // 2
    yy, xx = np.mgrid[:nimg, :nimg]
    rr = np.hypot(yy - c, xx - c)
    m = rr > exclusion_radius
    if fov_radius is not None:
        m &= rr <= fov_radius
    return p[m].max() / p[c, c]


def nrmse(img, ref, mask):
    d = (img - ref)[mask]
    return float(np.linalg.norm(d) / np.linalg.norm(ref[mask]))


def ssim_masked(img, ref, mask):
    from skimage.metrics import structural_similarity
    rng = float(ref[mask].max() - ref[mask].min())
    _, S = structural_similarity(ref, img, data_range=rng, full=True)
    return float(S[mask].mean())
