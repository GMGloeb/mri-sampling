import sys, numpy as np, itertools
sys.path.insert(0,'/home/claude/mm/mri_sampling/results_v2/code')
import v2b_toeplitz as B
N=320; th=np.pi*np.arange(N)/N
K=lambda j: B.psf_to_kernel(B.line_psf_fast(th[j]))
j=7; K5=K(j); Km=K(N-j); Kr=K(j+N//2)
def flip(A,ax): return np.roll(np.flip(A,ax),1,axis=ax)
cands={'id':lambda A:A,'f0':lambda A:flip(A,0),'f1':lambda A:flip(A,1),'f01':lambda A:flip(flip(A,0),1),
       'T':lambda A:A.T,'Tf0':lambda A:flip(A.T,0),'Tf1':lambda A:flip(A.T,1),'Tf01':lambda A:flip(flip(A.T,0),1)}
for nm,f in cands.items():
    for tgt,X in (('mirror',Km),('rot90',Kr)):
        for c in (False,True):
            Y=f(K5); Y=np.conj(Y) if c else Y
            e=np.abs(Y-X).max()/np.abs(X).max()
            if e<1e-6: print(tgt,nm,'conj' if c else '',e)
