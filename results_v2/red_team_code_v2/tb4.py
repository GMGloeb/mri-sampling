import sys, time, numpy as np
sys.path.insert(0,'/home/claude/mm/mri_sampling/results_v2/code')
import v2b_toeplitz as B
from v2common import ZT, PHI
def flipidx(K, ax):  # K[(-i) mod 2n] along ax
    return np.roll(np.flip(K, ax), 1, axis=ax)
def grid_opt(N, w):
    th=np.pi*np.arange(N)/N
    Kl=np.empty((N,256,256),np.complex64); done=np.zeros(N,bool)
    for j in range(N):
        if done[j]: continue
        if j<=N/4 or N%2:   # compute directly
            if N%2==0 and j>N//4: pass
            K=B.psf_to_kernel(B.line_psf_fast(th[j])); Kl[j]=K; done[j]=True
            if N%2==0:
                jt=(N//2-j)%N               # theta -> pi/2 - theta : transpose (exact)
                if not done[jt]: Kl[jt]=K.T; done[jt]=True
            for jj in list(np.flatnonzero(done)):
                jm=(N-jj)%N                 # theta -> pi - theta : flip m1 (exact except lag n)
                if not done[jm]: Kl[jm]=flipidx(Kl[jj],0); done[jm]=True
    p=int(ZT.loc[N,'p']); seq=(np.arange(N)*p)%N
    acc=Kl[seq[:w]].sum(0); nfr=0
    for s in range(N):
        nfr+=1  # frame s = acc (consumed here, as on the GA side)
        acc+=Kl[seq[(s+w)%N]]; acc-=Kl[seq[s]]
    return Kl, int((~done).sum())
for N,w in ((150,21),(150,55),(320,21),(320,55)):
    ts=[]
    for _ in range(3):
        t=time.perf_counter(); Kl,miss=grid_opt(N,w); ts.append(time.perf_counter()-t)
    thg=np.mod(np.arange(N+w)*np.pi/PHI,np.pi)
    t=time.perf_counter(); [B.nufft_kernel(thg[s:s+w]) for s in range(N)]; tg=time.perf_counter()-t
    # accuracy of a derived frame vs direct NUFFT kernel, compared on Toeplitz-relevant lags (exclude lag n row/col)
    p=int(ZT.loc[N,'p']); seq=(np.arange(N)*p)%N; s=N//3
    fr=Kl[seq[np.arange(s,s+w)%N]].sum(0)
    Kd=B.nufft_kernel(np.pi*seq[np.arange(s,s+w)%N]/N)
    Pf=np.fft.fftshift(np.fft.ifft2(fr)); Pd=np.fft.fftshift(np.fft.ifft2(Kd))
    e_in=np.abs(Pf[1:,1:]-Pd[1:,1:]).max()/np.abs(Pd).max(); e_all=np.abs(fr-Kd).max()/np.abs(Kd).max()
    print(f'N{N} w{w}: optimised grid {np.median(ts):.3f}s  GA {tg:.3f}s  speedup {tg/np.median(ts):.2f}  missing {miss}  relerr(PSF lags<n) {e_in:.1e}  relerr(K, all) {e_all:.1e}')
