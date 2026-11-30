import sys, numpy as np
sys.path.insert(0,'/home/claude/mm/mri_sampling/results/code')
from recon import grid_recon, forward
n=256; yy,xx=np.mgrid[:n,:n]-n/2; r=np.hypot(yy,xx)
for R,soft in ((60,6),(90,8)):
    img = 1/(1+np.exp((r-R)/soft*4))  # smooth disc
    for L in (403, 805, 1611):
        th=np.pi*np.arange(L)/L
        k=forward(img[None].astype(complex), th)   # (512,L,1)
        rec=grid_recon(k, th)
        m=r<R-10
        c=(rec[m]@img[m])/(img[m]@img[m])
        print('R',R,'lines',L,'scale c=%.2f'%c)
