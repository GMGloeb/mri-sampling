"""V2-B: sliding-window Toeplitz kernels. Grid: per-line kernels (analytic line PSF + FFT) once, then prefix sums in
the kernel domain (one subtraction per frame). Golden angle: one type-1 NUFFT + FFT per frame. Pre-registered in
prereg_v2.md §1/§4."""
import os, sys, time, json
import numpy as np
sys.path.insert(0, os.path.dirname(__file__))
from v2common import T2, PHI, ZT
import finufft

n = 128; m2 = 2 * n; nread = 2 * n
r = np.arange(nread) - nread / 2                     # readout positions (2x oversampled)
MM = np.arange(-n, n)                                # kernel-grid modes (2n grid)
m1, m2g = np.meshgrid(MM, MM, indexing='ij')


def line_psf(theta):
    """PSF_j(m) = sum_r exp(i*pi*r*(m.u)/n), exact (finite sum), evaluated on the 2n grid."""
    t = (m1 * np.cos(theta) + m2g * np.sin(theta)) * np.pi / n
    return np.exp(1j * np.multiply.outer(t, r)).sum(-1)


def psf_to_kernel(P):
    return np.fft.fft2(np.fft.ifftshift(P))


def nufft_kernel(theta):
    x = (np.pi * r / n)[:, None] * np.cos(theta)[None, :]
    y = (np.pi * r / n)[:, None] * np.sin(theta)[None, :]
    P = finufft.nufft2d1(x.ravel(), y.ravel(), np.ones(x.size, np.complex128), (m2, m2), eps=1e-6, isign=1)
    return psf_to_kernel(P)


def line_psf_fast(theta):
    """Closed form of sum_{r=-n}^{n-1} exp(i t r) = exp(-i t/2) sin(n t)/sin(t/2) (limit 2n at t = 0)."""
    t = (m1 * np.cos(theta) + m2g * np.sin(theta)) * np.pi / n
    s2 = np.sin(t / 2)
    small = np.abs(s2) < 1e-12
    D = np.exp(-0.5j * t) * np.sin(n * t) / np.where(small, 1.0, s2)
    return np.where(small, 2.0 * n, D)


def run(N, w):
    res = {}
    # ---------------- grid: Zaremba ordering on the N-grid
    p = int(ZT.loc[N, 'p']); seq = (np.arange(N) * p) % N
    th_lines = np.pi * np.arange(N) / N
    times = []
    for rep in range(3):
        t0 = time.perf_counter()
        Kl = np.empty((N, m2, m2), np.complex64)
        for j in range(N):
            Kl[j] = psf_to_kernel(line_psf_fast(th_lines[j]))
        # prefix sums over acquisition order, two periods for wrap-around
        order = np.concatenate([seq, seq])
        P = np.zeros((2 * N + 1, m2, m2), np.complex64)
        np.cumsum(Kl[order], axis=0, out=P[1:])
        frames = [P[s + w] - P[s] for s in range(N)]
        times.append(time.perf_counter() - t0)
    res['grid_time_s'] = float(np.median(times))
    # accuracy check on 5 frames vs direct NUFFT kernels of the same frames
    errs = []
    for s in (0, N // 5, 2 * N // 5, 3 * N // 5, N - 1):
        th = np.pi * np.concatenate([seq, seq])[s:s + w] / N
        Kd = nufft_kernel(th)
        errs.append(float(np.abs(frames[s] - Kd).max() / np.abs(Kd).max()))
    res['grid_max_rel_err'] = max(errs)
    del P, Kl, frames
    # ---------------- golden angle: per-frame NUFFT kernels
    thg = np.mod(np.arange(N + w) * np.pi / PHI, np.pi)
    times = []
    for rep in range(3):
        t0 = time.perf_counter()
        for s in range(N):
            K = nufft_kernel(thg[s:s + w])
        times.append(time.perf_counter() - t0)
    res['ga_time_s'] = float(np.median(times))
    res['speedup'] = res['ga_time_s'] / res['grid_time_s']
    return res


if __name__ == '__main__':
    out = {}
    for N in (150, 320):
        for w in (21, 55):
            out[f'N{N}_w{w}'] = run(N, w)
            print(N, w, out[f'N{N}_w{w}'], flush=True)
    out['B1_supported'] = bool(all(v['speedup'] >= 3 for v in out.values() if isinstance(v, dict)))
    out['B2_supported'] = bool(all(v['grid_max_rel_err'] <= 1e-4 for v in out.values() if isinstance(v, dict)))
    json.dump(out, open(os.path.join(T2, 'v2b_toeplitz.json'), 'w'), indent=1)
    print(json.dumps(out, indent=1))
