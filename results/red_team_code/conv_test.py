import sys, numpy as np
sys.path.insert(0,'/home/claude/mm/mri_sampling/results/code')
from mriio import load_res
# Data-driven geometry: compare 1D projections (|IFFT of spoke| per coil) between columns, with and without reversal.
for N in (21,55,233,377):
    k, ind = load_res(N)
    # projections per coil, 512 samples; magnitude only (phase depends on echo shift)
    P = np.abs(np.fft.fftshift(np.fft.ifft(np.fft.ifftshift(k,axes=0),axis=0),axes=0))  # (512,N,C)
    P = P[128:384]  # central FOV
    P = P / np.linalg.norm(P.reshape(-1,N,order='F') if False else P, axis=(0,2), keepdims=True)
    Pr = P[::-1]  # reversed projection
    # distance matrices
    def dist(A,B):
        a = A.transpose(1,0,2).reshape(N,-1); b = B.transpose(1,0,2).reshape(N,-1)
        return np.sqrt(((a[:,None,:]-b[None,:,:])**2).sum(-1))
    D = dist(P,P); Dr = dist(P,Pr)
    np.fill_diagonal(D, np.inf)
    # nearest neighbours under each
    nnD = D.argmin(1); nnDr = Dr.argmin(1)
    dD = D.min(1); dDr = Dr.min(1)
    # offsets
    offD = (nnD - np.arange(N)) % N; offDr = (nnDr - np.arange(N)) % N
    from collections import Counter
    print(f'N={N}: nearest non-reversed neighbour offsets (j'"'"'-j mod N):', Counter(offD).most_common(3),
          ' median dist', np.median(dD))
    print(f'      nearest reversed neighbour offsets:', Counter(offDr).most_common(3), ' median dist', np.median(dDr),
          ' expected (N+1)/2 =', (N+1)//2, 'or', (N-1)//2)
