import sys, numpy as np
sys.path.insert(0,'/home/claude/mm/mri_sampling/results_v2/code')
import v2b_toeplitz as B
N=320; th=np.pi*np.arange(N)/N; j=7
P=B.line_psf_fast(th[j]); Pm=B.line_psf_fast(th[N-j]); Pr=B.line_psf_fast(th[j+N//2])
inner=(slice(1,None),slice(1,None))
for nm,Y,X in (('mirror flip m1',P[::-1,:],Pm),('mirror flip m2',P[:,::-1],Pm),('rot90 a',np.rot90(P,1),Pr),('rot90 b',np.rot90(P,-1),Pr)):
    # after flipping an index range -n..n-1, entry i corresponds to -(m) shifted by one; align by roll
    for sh in [(0,0),(1,0),(0,1),(1,1)]:
        Z=np.roll(Y,sh,axis=(0,1)); e=np.abs(Z[inner]-X[inner]).max()/np.abs(X).max()
        if e<1e-9: print(nm,sh,e)
