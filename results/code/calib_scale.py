"""Reproduces the H3 gridding scale constant c (prereg amendment A1): grid a smooth test disc (radius 80 px, Gaussian
edge sigma 2 px) sampled on a dense uniform 805-line trajectory and fit recon ≈ c·|u| inside radius 70 px.
The red-team review found c depends on the test object by about ±0.6 % (329.6–333.8); see REPORT.md."""
import os, sys, json
import numpy as np
from scipy.ndimage import gaussian_filter
sys.path.insert(0, os.path.dirname(__file__))
from mriio import RES
from recon import grid_recon, forward
n = 256; yy, xx = np.mgrid[:n, :n] - 128.0
u = gaussian_filter((np.hypot(yy, xx) < 80).astype(float), 2.0) + 0j
th = np.arange(805) * np.pi / 805
r = grid_recon(forward(u[None], th), th)
m = np.hypot(yy, xx) < 70
c = float((r[m] @ np.abs(u[m])) / (np.abs(u[m]) @ np.abs(u[m])))
json.dump(dict(c=c, used_in_h3=332.19), open(os.path.join(RES, 'tables', 'h3_scale_constant.json'), 'w'), indent=1)
print('c =', c)
assert abs(c - 332.19) < 0.01, c
