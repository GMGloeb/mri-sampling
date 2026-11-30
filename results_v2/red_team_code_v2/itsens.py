import sys, numpy as np, time
sys.path.insert(0,'/home/claude/mm/mri_sampling/results_v2/code')
from v2common import *
ratio=noise_ratio()
x,S=object_O2(); coils=S*x[None]; ref=np.abs(x); mask=make_mask(ref)
sigma=ratio*float(np.abs(forward(coils,np.array([0.0]))).max())
for N in (150,):
    ords=orderings_basic(N); res={}
    for nm,th in ords.items():
        if nm.startswith('RAGA'): continue
        kfull=add_noise(forward(coils,th),sigma,[SEED,N,0])
        for w in (10,20,30,40,60,100,N):
            kx,ky=coords(th[:w]); op=SenseOp(S,kx,ky); y=to_samples(kfull[:,:w,:])
            for it in (30,100):
                res[(nm.split()[0],w,it)]=nrmse(np.abs(cg_sense(op,y,it)),ref,mask)
        print(nm,'done',flush=True)
    for w in (10,20,30,40,60,100,N):
        print(N,w,' '.join(f"it{it}: Z/GA={res[('Zaremba',w,it)]/res[('golden',w,it)]:.3f} (Z {res[('Zaremba',w,it)]:.4f})" for it in (30,100)),flush=True)
