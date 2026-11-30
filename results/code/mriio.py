"""I/O helpers for the RAGA (BART .cfl/.hdr) and PTB (ISMRMRD .h5) data. Read-only access to data/."""
import os
import numpy as np

HERE = os.path.dirname(os.path.abspath(__file__))
PROJ = os.path.abspath(os.path.join(HERE, '..', '..'))          # mri_sampling/
DATA = os.path.join(PROJ, 'data')
RES = os.path.join(PROJ, 'results')
RAGA = os.path.join(DATA, 'zenodo_12728657')


def read_hdr(base):
    with open(base + '.hdr') as f:
        lines = [l for l in f.read().splitlines() if l and not l.startswith('#')]
    return [int(x) for x in lines[0].split()]


def readcfl(base):
    dims = read_hdr(base)
    a = np.fromfile(base + '.cfl', np.complex64)
    assert a.size == int(np.prod(dims)), (base, a.size, dims)
    return a.reshape(dims, order='F')


def load_res(N):
    """Return (kdata[readout, spoke_acq, coil], ind[spoke_acq]) for data_res_S{N:04d}."""
    base = os.path.join(RAGA, f'data_res_S{N:04d}')
    d = read_hdr(base)
    k = readcfl(base).reshape(d[1], d[2], d[3], order='F')     # [readout, spoke, coil]
    indraw = readcfl(base + '_ind').ravel(order='F')
    assert np.allclose(indraw.imag, 0) and np.allclose(indraw.real, np.round(indraw.real))
    ind = np.round(indraw.real).astype(np.int64)
    return k, ind


def res_available():
    out = []
    for N in (21, 55, 89, 233, 377, 987, 1597):
        if os.path.exists(os.path.join(RAGA, f'data_res_S{N:04d}.cfl')):
            out.append(N)
    return out
