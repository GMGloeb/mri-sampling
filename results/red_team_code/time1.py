import sys, time, numpy as np
sys.path.insert(0,'/home/claude/mm/mri_sampling/results/code')
from prep import GridData
from recon import grid_recon
g = GridData(233)
t=time.time(); ref = grid_recon(g.k, g.theta_col, shift=g.shift_col); print('full', time.time()-t)
ref0 = np.load('/home/claude/mm/mri_sampling/results/tables/ref_full233_rss.npy')
print('ref matches stored:', np.allclose(ref, ref0, rtol=1e-5, atol=1e-8*ref.max()), np.abs(ref-ref0).max()/ref.max())
for w in (13,55,100):
    lines = (np.arange(w)*144)%233
    k, th, sh = g.subset_by_lines(lines)
    t=time.time(); im = grid_recon(k, th, shift=sh); print(w, time.time()-t)
    t=time.time(); im = grid_recon(k, th, shift=sh, eps=1e-5); print(w, 'eps1e-5', time.time()-t)
