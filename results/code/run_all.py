"""Rebuild every table and figure in results/ from the raw data in data/.

Usage (from mri_sampling/results/code):  python run_all.py            # everything (~1.5-2 h on 2 cores)
                                          python run_all.py --quick    # skip H2 multi-start sensitivity and H3 noise x2
Requires the Tier B files data_res_S0377/S0987/S1597.cfl and ResPhantom_CV_nav_GRPE_itl_ismrmrd.h5
(fetch with ../../fetch_large_files.sh). Seeds are fixed in each script (20261128).
"""
import os, sys, subprocess, time, platform

HERE = os.path.dirname(os.path.abspath(__file__))
PY = sys.executable
STEPS = [
    ('P0 data audit', ['p0_audit.py']),
    ('P1 positive controls', ['pc_controls.py']),
    ('H1 enumeration', ['h1_enumerate.py']),
    ('H1 extras / exploratory TC02,TC05,TC07,TC09', ['h1_extras.py']),
    ('H1c patent variants (sensitivity)', ['h1c_patent_variant.py']),
    ('theory checks', ['theory_checks.py']),
    ('H2 real data', ['h2_realdata.py']),
    ('H3 scale constant (A1)', ['calib_scale.py']),
    ('H3 simulation (confirmatory)', ['h3_sim.py', 'conf']),
    ('H3 noise x2 sensitivity', ['h3_sim.py', 'noise2x']),
    ('H3 analysis', ['h3_sim.py', 'analyse']),
    ('TC08 alias radius', ['tc08_alias_radius.py']),
    ('H4 3D', ['h4_3d.py']),
    ('H5/H6 PTB', ['h5_h6_ptb.py']),
    ('H2 holdout confirmation (N=89)', ['holdout.py']),
    ('H3 holdout simulation (N=300,500)', ['h3_sim.py', 'holdout']),
    ('H3 holdout evaluation', ['holdout.py', 'h3']),
    ('post-hoc H2 analyses (after red team)', ['h2_posthoc.py']),
    ('idea ledger', ['write_ledger.py']),
]


def env():
    import importlib
    lines = [f'python {platform.python_version()} ({platform.platform()})']
    for m in ('numpy', 'scipy', 'pandas', 'matplotlib', 'numba', 'finufft', 'h5py', 'sigpy', 'skimage', 'statsmodels', 'sklearn'):
        try:
            lines.append(f'{m} {importlib.import_module(m).__version__}')
        except Exception as e:
            lines.append(f'{m} not installed ({e.__class__.__name__})')
    with open(os.path.join(HERE, '..', 'environment.txt'), 'w') as f:
        f.write('\n'.join(lines) + '\n')


if __name__ == '__main__':
    quick = '--quick' in sys.argv
    env()
    for name, cmd in STEPS:
        if quick and name in ('H3 noise x2 sensitivity',):
            continue
        t = time.time()
        print(f'== {name}', flush=True)
        r = subprocess.run([PY, '-W', 'ignore'] + cmd, cwd=HERE)
        print(f'   exit {r.returncode} in {time.time() - t:.0f}s', flush=True)
        if r.returncode != 0:
            sys.exit(r.returncode)
