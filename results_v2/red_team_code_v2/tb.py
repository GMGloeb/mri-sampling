import sys, time, numpy as np
sys.path.insert(0,'/home/claude/mm/mri_sampling/results_v2/code')
import v2b_toeplitz as B
from v2common import ZT, PHI
import os
print('threads', os.cpu_count())
N=320; w=21
th_lines=np.pi*np.arange(N)/N
def tm(f, rep=3):
    ts=[]
    for _ in range(rep):
        t=time.perf_counter(); f(); ts.append(time.perf_counter()-t)
    return np.median(ts)
# per-line kernel cost
t_line = tm(lambda: [B.psf_to_kernel(B.line_psf_fast(th_lines[j])) for j in range(N)],1)
t_psf = tm(lambda: [B.line_psf_fast(th_lines[j]) for j in range(N)],1)
print('N line kernels', t_line, ' of which analytic PSF', t_psf)
p=int(ZT.loc[N,'p']); seq=(np.arange(N)*p)%N
Kl=np.empty((N,256,256),np.complex64)
for j in range(N): Kl[j]=B.psf_to_kernel(B.line_psf_fast(th_lines[j]))
def pref():
    order=np.concatenate([seq,seq]); P=np.zeros((2*N+1,256,256),np.complex64)
    np.cumsum(Kl[order],axis=0,out=P[1:]); fr=[P[s+w]-P[s] for s in range(N)]
print('prefix+frames', tm(pref))
def running():
    acc=Kl[seq[:w]].sum(0)
    for s in range(N):
        out=acc  # frame s available here (use in place)
        acc+=Kl[seq[(s+w)%N]]; acc-=Kl[seq[s]]
print('running sum (no storage)', tm(running))
thg=np.mod(np.arange(N+w)*np.pi/PHI,np.pi)
print('GA per-frame NUFFT', tm(lambda: [B.nufft_kernel(thg[s:s+w]) for s in range(N)],1))
print('single-line NUFFT kernels x N', tm(lambda: [B.nufft_kernel(th_lines[j:j+1]) for j in range(N)],1))
# symmetry check: line N-j mirror of line j; line j+N/2 rot90 of line j
K5=Kl[5]; Km=Kl[N-5]; Kr=Kl[5+N//2]
mir = np.roll(K5[:, ::-1],1,axis=1)
print('mirror err', np.abs(mir-Km).max()/np.abs(Km).max())
for k in (1,-1):
    r=np.rot90(K5,k); 
    for sh in [(0,0),(1,0),(0,1),(1,1)]:
        rr=np.roll(r,sh,axis=(0,1)); e=np.abs(rr-Kr).max()/np.abs(Kr).max()
        if e<1e-3: print('rot90',k,sh,e)
