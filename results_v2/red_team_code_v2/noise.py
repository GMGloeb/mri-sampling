import sys, numpy as np, json
sys.path.insert(0,'/home/claude/mm/mri_sampling/results_v2/code')
from v2common import *
import h3_sim
simc, ref, mask, sig_v1, info = h3_sim.setup()
r=noise_ratio()
x,S=object_O1(); coils=S*x[None]
sig_v2=r*float(np.abs(forward(coils,np.array([0.0]))).max())
print('v1 sigma_sim',sig_v1,'v2 sigma O1',sig_v2,'ratio',sig_v2/sig_v1, 'same object?', np.abs(simc-coils).max()/np.abs(simc).max())
