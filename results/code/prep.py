"""Pre-processing of the RAGA resolution sets, using the conventions established in P0/PC3.

Established conventions (see results/data_audit.md §5):
  * k-space columns are stored in GRID order: column j holds the full spoke with direction 2*pi*j/N
    (directions over 2*pi; N is odd for every delivered set). `_ind[n]` = column acquired at time n.
  * As k-space LINES (mod pi) column j is line m = 2j mod N on the pi-grid with spacing pi/N.
    Hence line m is stored in column j = m*(N+1)/2 mod N.
  * Echo position: the k-space centre sits at ~256.48 samples; a per-spoke delay model
    centre(theta) = a + b cos(2 theta) + c sin(2 theta) is fitted to the |k|^2 echo centroid of all spokes of the
    dataset and applied identically to every subset/ordering (calibration only, ordering-independent).
"""
import numpy as np
from mriio import load_res

NREAD = 512


def delay_model(k, theta):
    m = (np.abs(k) ** 2).sum(2)
    i0 = np.arange(252, 262)
    cen = (m[i0] * i0[:, None]).sum(0) / m[i0].sum(0)
    X = np.c_[np.ones(len(theta)), np.cos(2 * theta), np.sin(2 * theta)]
    coef, *_ = np.linalg.lstsq(X, cen, rcond=None)
    return coef, cen


class GridData:
    def __init__(self, N):
        self.N = N
        k, ind = load_res(N)
        self.k = k                                    # (512, N, 18), column = grid index j
        self.acq_ind = ind                            # acquisition order -> column
        self.theta_col = 2 * np.pi * np.arange(N) / N
        coef, cen = delay_model(k, self.theta_col)
        self.delay_coef = coef
        self.shift_col = -(coef[0] - NREAD / 2) - coef[1] * np.cos(2 * self.theta_col) - coef[2] * np.sin(2 * self.theta_col)
        assert N % 2 == 1
        self.inv2 = (N + 1) // 2                      # 2^{-1} mod N

    def line_to_col(self, m):
        return (np.asarray(m) * self.inv2) % self.N

    def subset_by_lines(self, lines):
        """k-space, directions and shifts for a sequence of pi-grid line indices."""
        cols = self.line_to_col(lines)
        return self.k[:, cols, :], self.theta_col[cols], self.shift_col[cols]
