import sys, numpy as np
sys.path.insert(0,'/home/claude/mm/mri_sampling/results_v2/code')
from v2common import *
rng=np.random.default_rng(1)
x,S=object_O2()
th=np.mod(np.arange(30)*np.pi/PHI,np.pi)
kx,ky=coords(th)
op=SenseOp(S,kx,ky)
u=rng.standard_normal((256,256))+1j*rng.standard_normal((256,256))
v=rng.standard_normal((8,kx.size))+1j*rng.standard_normal((8,kx.size))
a=np.vdot(op.A(u),v); b=np.vdot(u,op.AH(v)); print('adjoint rel err',abs(a-b)/abs(a))
# consistency of SenseOp.A with v1 forward() used to simulate data
k1=to_samples(forward(S*x[None],th)); k2=op.A(x); print('forward consistency',np.linalg.norm(k1-k2)/np.linalg.norm(k1))
# CG convergence: residual of normal equations after 30 its, noiseless, w=30 and w=N
for w in (30,150):
    th=np.mod(np.arange(w)*np.pi/PHI,np.pi); kx,ky=coords(th); op=SenseOp(S,kx,ky)
    y=op.A(x); b=op.AH(y)
    for it in (10,30,60):
        xr=cg_sense(op,y,it); r=np.linalg.norm(b-op.normal(xr))/np.linalg.norm(b)
        ref=np.abs(x); m=make_mask(ref)
        print('w',w,'iters',it,'normal-eq rel resid',f'{r:.2e}','NRMSE (noiseless)',round(nrmse(np.abs(xr),ref,m),4))
