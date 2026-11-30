import sys, numpy as np
sys.path.insert(0,'/home/claude/mm/mri_sampling/results_v2/code')
import warnings; warnings.filterwarnings('ignore')
from v2common import *
import h3_sim
x,S=object_O2(); coils=S*x[None]
ref=C_GRID*np.sqrt((np.abs(coils)**2).sum(0)); mask=make_mask(ref)
print('mask frac',mask.mean())
for Nd in [805, 450, 100]:
    th=np.arange(Nd)*np.pi/Nd
    k=forward(coils,th)
    im=h3_sim.recon_batch(k[...,None].astype(np.complex64),th)[0]
    c=(im[mask]@ref[mask])/(ref[mask]@ref[mask])
    print('O2 uniform',Nd,'NRMSE',nrmse(im,ref,mask),'best-scale ratio',c, 'NRMSE after rescale', nrmse(im/c,ref,mask))
