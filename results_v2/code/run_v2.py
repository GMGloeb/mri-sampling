"""Rebuild every v2 table and figure. Run from results_v2/code after round v1 (needs ../../results/tables)."""
import os, sys, subprocess, time
HERE = os.path.dirname(os.path.abspath(__file__))
for cmd in (['v2b_toeplitz.py'], ['v2a_targeted.py'], ['v2c_cgsense.py', 'real'], ['v2c_cgsense.py', 'sim'], ['v2_figures.py']):
    t = time.time(); print('==', ' '.join(cmd), flush=True)
    r = subprocess.run([sys.executable, '-W', 'ignore'] + cmd, cwd=HERE)
    print(f'   exit {r.returncode} in {time.time() - t:.0f}s', flush=True)
    if r.returncode:
        sys.exit(r.returncode)
