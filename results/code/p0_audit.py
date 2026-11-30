"""P0: verify checksums, load every dataset, reproduce the brief's counts, define the holdout. Writes
results/data_audit.md and results/holdout.json."""
import hashlib, json, os, sys, csv
import numpy as np
import h5py
sys.path.insert(0, os.path.dirname(__file__))
from mriio import DATA, RES, PROJ, RAGA, load_res, readcfl, read_hdr

FIBPREV = {21: 13, 55: 34, 89: 55, 233: 144, 377: 233, 987: 610, 1597: 987}
out = []
P = out.append


def md5(path):
    h = hashlib.md5()
    with open(path, 'rb') as f:
        for b in iter(lambda: f.read(1 << 20), b''):
            h.update(b)
    return h.hexdigest()


P('# Data audit (P0)\n')
P('## 1. Checksums against `mri_manifest.tsv` (MD5)\n')
P('| record | file | bytes | delivered in pack | present here | MD5 ok |')
P('|---|---|---|---|---|---|')
n_ok = n_present = 0
with open(os.path.join(PROJ, 'mri_manifest.tsv')) as f:
    rows = list(csv.DictReader(f, delimiter='\t'))
for r in rows:
    path = os.path.join(DATA, f"zenodo_{r['zenodo_record']}", r['file'])
    present = os.path.exists(path)
    ok = present and md5(path) == r['md5']
    n_present += present; n_ok += ok
    P(f"| {r['zenodo_record']} | {r['file']} | {r['bytes']} | {r['delivered_here'][:3]} | {'yes' if present else 'no'} | "
      f"{'yes' if ok else ('—' if not present else '**NO**')} |")
P(f"\nManifest rows: {len(rows)}; present here: {n_present}; MD5 verified: {n_ok}.\n")

P('## 2. RAGA resolution sets (zenodo 12728657)\n')
P('| N | k-space dims (readout × spoke × coil) | `_ind` is a permutation | `_ind[n] = n·F(k−1) mod N` | echo centroid (samples) |')
P('|---|---|---|---|---|')
for N in (21, 55, 89, 233, 377, 987, 1597):
    if not os.path.exists(os.path.join(RAGA, f'data_res_S{N:04d}.cfl')):
        P(f'| {N} | not fetched | | | |'); continue
    k, ind = load_res(N)
    perm = sorted(ind.tolist()) == list(range(N))
    rule = np.array_equal(ind, (np.arange(N) * FIBPREV[N]) % N)
    m = (np.abs(k) ** 2).sum(2); i0 = np.arange(252, 262)
    cen = float(((m[i0] * i0[:, None]).sum(0) / m[i0].sum(0)).mean())
    P(f'| {N} | {k.shape[0]} × {k.shape[1]} × {k.shape[2]} | {perm} | {rule} | {cen:.2f} |')
P('\nOther RAGA-record headers (only `.hdr`/`_ind` delivered; large `.cfl` not fetched by owner choice):\n')
for nm in ('data_bin_ga', 'data_bin_raga', 'data_invivo_ga', 'data_invivo_raga'):
    P(f'- `{nm}`: dims {read_hdr(os.path.join(RAGA, nm))}')

P('\n## 3. PTB ISMRMRD / numpy files\n')
for fn in ('zenodo_13207352/2D_GRad_map_t1.h5', 'zenodo_20347380/t1_golden_radial_header.h5',
           'zenodo_4600937/3DRPE_Lowres.h5', 'zenodo_4600937/ResPhantom_CV_nav_GRPE_itl_ismrmrd.h5'):
    path = os.path.join(DATA, fn)
    if not os.path.exists(path):
        P(f'- `{fn}`: not present'); continue
    with h5py.File(path, 'r') as f:
        grp = list(f.keys())[0]
        d = f[grp]['data']
        h = d['head']
        ns = np.unique(h['number_of_samples']); ch = np.unique(h['active_channels'])
        td = np.unique(h['trajectory_dimensions'])
        P(f'- `{fn}`: {d.shape[0]} acquisitions; samples/acq {ns.tolist()}; channels {ch.tolist()}; '
          f'trajectory dims {td.tolist()}')
a = np.load(os.path.join(DATA, 'zenodo_20347380/t1_golden_radial.npy'))
t = np.load(os.path.join(DATA, 'zenodo_20347380/t1_golden_radial_timestamps.npy'))
P(f'- `zenodo_20347380/t1_golden_radial.npy`: array {a.shape} {a.dtype}; timestamps {t.shape}, '
  f'median spacing {np.median(np.diff(t)):.0f} (native units)')

P('\n## 4. Holdout (fixed by protocol §6, created before any outcome analysis)\n')
hold = {'H2_holdout_N': [89], 'H3_holdout_N': [300, 500],
        'random_permutation_seed': 20261128,
        'note': 'H1 is exact enumeration and needs no holdout. Holdout sets are not analysed until P4 confirmation.'}
with open(os.path.join(RES, 'holdout.json'), 'w') as f:
    json.dump(hold, f, indent=2)
P('- H2 holdout: N = 89 (data_res_S0089 not opened for outcome metrics before P4).')
P('- H3 holdout: N = 300 and 500.')
P('- Random-permutation seed: 20261128.')

P('\n## 5. Geometry convention (established while setting up PC3)\n')
P('- Columns of `data_res_S*` are stored in **grid order**: column j is the full spoke with direction **2πj/N** '
  '(directions over 2π). Reconstructing with angle j·π/N, or with the `_ind` permutation applied, gives a scrambled image; '
  'j·2π/N gives a clean phantom (see `figures/pc3_convention.png`). Every delivered N is odd, so the N directions give N '
  'distinct lines; the even Fibonacci numbers (34, 144, 610) are absent from the record, consistent with this convention.')
P('- `_ind[n]` is the column acquired at time n, i.e. the acquired direction sequence is 2π·(n·F(k−1) mod N)/N.')
P('- As k-space **lines** (mod π), column j is line m = 2j mod N on the π-grid; line m is stored in column m·(N+1)/2 mod N. '
  'The acquired sequence of lines is therefore m_n = n·(2F(k−1) mod N) = n·F(k−3) mod N:')
sys.path.insert(0, os.path.dirname(__file__))
from arith import Astar, cf
P('\n| N | direction multiplier F(k−1) | A\\* (directions) | line multiplier 2F(k−1) mod N | its continued fraction | A\\* (lines) |')
P('|---|---|---|---|---|---|')
for N, p in FIBPREV.items():
    pl = (2 * p) % N
    P(f'| {N} | {p} | {Astar(p, N)} | {pl} | {cf(pl, N)[1:]} | {Astar(pl, N)} |')
P('\n- The protocol frames everything in lines on the π-grid; H2 orderings are realised by selecting column '
  'm·(N+1)/2 mod N for line m. Because the phantom is static this is exact (apart from the transient below).')
P('- Readout: 512 samples, 2× oversampled; echo centroid ≈ 256.48 samples with a small anisotropic component '
  '(≈ −0.17 cos 2θ samples at N = 233). A per-dataset model a + b cos2θ + c sin2θ is fitted to the echo centroid of all '
  'spokes and applied to every subset (calibration; identical for every ordering).')
P('- Signal transient: the first acquired spoke (column 0 = line 0) is ≈ 12 % brighter at k = 0; spokes 2–5 within ±2 %; '
  'steady state afterwards (acquisition-decile means within 0.3 %).')

with open(os.path.join(RES, 'data_audit.md'), 'w') as f:
    f.write('\n'.join(out) + '\n')
print('\n'.join(out))
