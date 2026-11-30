"""Builds results/idea_ledger.csv from the result JSON files (so the ledger is reproducible by run_all.py).
Predictions are copied verbatim from the transfer cards / prereg, which were written before each test."""
import os, sys, json, csv
sys.path.insert(0, os.path.dirname(__file__))
from mriio import RES

T = os.path.join(RES, 'tables')
J = lambda f: json.load(open(os.path.join(T, f))) if os.path.exists(os.path.join(T, f)) else {}
h1 = J('h1_summary.json'); hx = J('h1_extras.json'); th = J('theory_checks.json'); h2 = J('h2_summary.json')
h3 = J('h3_summary.json'); h4 = J('h4_3d.json'); h56 = J('h5_h6_summary.json'); t8 = J('tc08_alias_radius.json')
ho = J('holdout_results.json')
D = '2026-11-30'
rows = []


def add(id_, lens, idea, pred, test, lane, split, result, eff, ci, n, status, card, notes=''):
    rows.append(dict(id=id_, date_utc=D, project='#1 MRI sampling', lens=lens, idea=idea, prediction_before_test=pred,
                     test=test, lane=lane, dataset_split=split, result_summary=result, effect_size=eff, ci_95=ci,
                     n_compared=n, status=status, transfer_card=card, notes=notes))


if h1:
    add('L01', 'Diophantine approximation', 'Zaremba: every N has a bounded-A* multiplier',
        'every N in [20,2000] has p with A*<=5', 'exhaustive enumeration', 'confirmatory (H1a)', 'N=20..2000 all p',
        f"holds; max over N of min A* = {h1['H1a_max_over_N_of_min_Astar']}; only N=54,150 need 5",
        '', '', h1['pairs'], 'supported (check, not new)', 'TC01')
    f = h1['H1b_f']
    add('L02', 'Diophantine approximation', 'worst-window coverage controlled by A*',
        'f(A) bounded in N, increasing in A, (f5-f1)/f1<=0.5; f(A)~A/4+1', 'exhaustive enumeration',
        'confirmatory (H1b)', 'N=20..2000 all p',
        'f(1..10)=' + ','.join(f"{f[str(a)]['f']:.3f}" for a in range(1, 11)) +
        f"; halves diff max {max(v['diff'] for v in h1['H1b_halves'].values() if v['diff'] is not None):.3f}",
        f"(f5-f1)/f1={h1['H1b_iii_rel_diff_f5_f1']:.3f}", 'exact', h1['pairs'], 'supported (i,ii,iii)', 'TC01',
        'slope ~0.24/A as predicted; f(10)=4.00 slightly above the card range 3.5-3.9')
    add('L03', 'MRI engineering / patents', 'nearest-golden multiplier round(N/phi) (Stemmer 2014) vs Zaremba choice',
        '>=20% of N have M(p_g)-M(p_Z)>=0.2', 'exhaustive enumeration', 'pre-registered secondary (H1c)',
        'N=20..2000', f"{100*h1['H1c_fraction_N_dM_ge_0.2']:.1f}% of N (prime N: {100*hx['H1c_prime_fraction_dM_ge_0.2']:.1f}%); "
        f"median dM {h1['H1c_median_dM']:.2f}; A*(p_g)>5 for {100*h1['H1c_fraction_golden_Astar_gt5']:.0f}% of N",
        f"median dM={h1['H1c_median_dM']:.3f}", 'exact', 1981, 'supported (M only; image impact seen only where M(p_g) >> 3, H3)', 'TC10')
    add('L04', 'Additive combinatorics', 'many good multipliers per N', 'count of A*<=5 grows as N^0.4-0.8; >=10 for all N>=500',
        'log-log fit of counts', 'exploratory', 'N=100..2000', f"exponent {h1['TC04_count_exponent_N_ge_100']:.2f}; "
        f"min count N>=500 = {h1['TC04_min_count_N_ge_500']}", f"{h1['TC04_count_exponent_N_ge_100']:.2f}", '', 1901,
        'partly supported (exponent yes; min-count >=10 no)', 'TC04')
    add('L05', 'MRI hardware', 'small steps force a large first partial quotient', 'A* >= floor(180/s)-1',
        'min A* over p with step<=s, all N 100..2000', 'exploratory', 'N=100..2000',
        'bound attained exactly for s=15..90 deg (Proposition 6 proves it)', '', 'exact', 1901, 'supported', 'TC05',
        f"best M with step<=30 deg: median {h1['TC05_pareto_by_max_step_deg']['30']['median_best_M']:.2f}")
    add('L06', 'MRI hardware', 'tiny golden angle psi7 worst-window coverage', 'M(psi7) ~ 3.0-3.6',
        'irrational prefixes n<=2000', 'exploratory', 'simulation', f"M = {hx['tiny_golden_psi7_M_n2000']:.3f}",
        '', 'exact', 1, 'killed (prediction too pessimistic)', 'TC05', 'head quotient only bites for w < a1')
    add('L07', 'Phyllotaxis', 'noble angles: tail sets large windows', 'restricted to w>=50 all nobles ~ golden (1.9-2.0)',
        'irrational prefixes n<=2000', 'exploratory', 'simulation', 'all nobles [0;a,1,1,..] a<=7: M(w>=50)=1.893',
        '', 'exact', 7, 'supported', 'TC07', 'second part (M_all ~ f(a)) killed: a<=4 equal golden')
    t2 = hx['TC02']
    add('L08', 'Quasi-Monte Carlo', 'Korobov lattice discrepancy ranks multipliers like M', 'Spearman >= 0.8; M-optimal p in top 10%',
        'exact 2D star discrepancy, all p', 'exploratory', 'N=101,144,233,256',
        'rho = ' + ', '.join(f"{v['spearman_M_D']:.2f}" for v in t2.values()) + '; top-10%: ' +
        ', '.join(str(v['top10pct']) for v in t2.values()), '', '', 4, 'partly supported (rho 0.77-0.88; top-10% in 2/4)', 'TC02')
if t8:
    s = t8['summary']
    add('L09', 'Signal processing', 'largest gap predicts alias onset radius; SPR tracks G_max',
        'CV(r_onset*G)<=0.25; |rho(SPR,G)|>|rho(SPR,w)|', 'PSF of windows, N=233, 25 orderings x 14 w', 'exploratory',
        'trajectory only', f"CV={s['prod_CV']:.2f}; rho(SPR,G)={s['spearman_SPR_G']:.2f} vs rho(SPR,w)={s['spearman_SPR_w']:.2f}",
        '', '', s['n'], 'partly supported (SPR~G yes; onset law no)', 'TC08')
if h4:
    a = h4['1000']
    add('L10', 'Homogeneous dynamics', 'five-distance bound in the parameter square', '<=5 distinct NN distances for Kronecker/lattice',
        'prefix counts on torus', 'exploratory (H4)', 'simulation', ', '.join(f"{k[:18]}:{v['max_distinct_torus_NN']}"
                                                                          for k, v in a.items() if k != 'lattice_search'),
        '', 'exact', 3, 'supported', 'TC03')
    add('L16', '3D lattice analogue', 'a rank-1 lattice (1,a,a^2) gives a 3D RAGA for any N',
        'lattice worst-window covering <= golden means', 'covering radius x sqrt(w), prefixes', 'exploratory (H4)',
        'simulation N=987,1000', '; '.join(f"N={N}: GM {h4[N]['2D golden means (Chan 2009)']['worst_norm_covering']:.2f}, lattice "
                                           f"{[v for k, v in h4[N].items() if k.startswith('rank-1')][0]['worst_norm_covering']:.2f}"
                                           for N in h4), '', '', 2, 'killed', 'TC03',
        'torus translation equivalence exact; sphere covering varies 1-6% across window starts')
if hx:
    t9 = hx['TC09']
    add('L11', 'Combinatorial designs', 'bit-reversal beats prefixes but loses sliding windows',
        'bitrev prefix M<2; sliding M>=3; Zaremba sliding = prefix', 'exact', 'exploratory', 'N=256,512',
        '; '.join(f"N={N}: bitrev {v['bitrev_M_prefix']:.3f}/{v['bitrev_M_slide']:.3f}, Zaremba {v['zaremba_M_prefix']:.3f}/{v['zaremba_M_slide']:.3f}"
                  for N, v in t9.items()), '', 'exact', 2, 'direction supported; threshold >=3 missed (2.977, 2.988)', 'TC09')
if th:
    add('L19', 'Diophantine approximation', 'sharp bound M < floor((A+4)^2/4)/(A+2) (first stated without floor; corrected after red team)', 'no violation; ratio near 1',
        'proof + exhaustive check', 'exploratory (theory)', 'N=20..2000 all p',
        f"0 violations in {th['prop2_pairs']}; max ratio {th['prop2_max_ratio']:.3f}", '', 'exact', th['prop2_pairs'],
        'supported (Proposition 3)', 'TC01')
for N in ('233', '21', '55', '377', '987', '1597'):
    if N in h2:
        r = h2[N]
        w = r['wilcoxon_vs_fib']
        add(f'L12-{N}', 'H2 real data', 'prefix max gap predicts NRMSE (pooled)', 'Spearman >= 0.6', 'pooled over (ordering,w)',
            'confirmatory (H2a)', f'N={N}', f"rho={r['H2a_rho']:.2f}; within-w median rho={r['H2a_within_w_median_rho']:.2f}",
            f"{r['H2a_rho']:.3f}", str([round(x, 3) for x in r['H2a_ci']]), '', 'not supported' if not r['H2a_supported'] else 'supported',
            'TC01', 'pooled statistic confounded by w')
        add(f'L13-{N}', 'H2 real data', 'A*<=3 within 5% of Fibonacci for w>=13', 'all ratios <= 1.05', 'deterministic',
            'confirmatory (H2b)', f'N={N}', json.dumps({k: round(max(float(x) for kk, x in v.items() if int(kk) >= 13), 3)
                                                         for k, v in r['H2b_ratios'].items()}) if r['H2b_ratios'] else 'no A*<=3 ordering',
            '', '', '', {True: 'supported', False: 'not supported', None: 'not applicable'}[r['H2b_supported']], 'TC01')
        add(f'L14-{N}', 'H2 real data', 'sequential worst at every w', 'p=1 highest NRMSE at every w<N', 'deterministic',
            'confirmatory (H2c)', f'N={N}', 'holds' if r['H2c_supported'] else 'fails at some w', '', '', '',
            'supported' if r['H2c_supported'] else 'not supported', '')
if h3 and '64' in h3:
    add('L15', 'H3 simulation', 'Zaremba ordering equivalent to golden angle', 'TOST +-5% at every w, all 8 N (Holm)',
        'paired TOST, 20 noise draws', 'confirmatory (H3)', '8 non-Fibonacci N',
        '; '.join(f"N={N}: p_holm={h3[N]['p_N_holm']:.3g}" for N in ('64', '100', '128', '200', '256', '360', '400', '512') if N in h3),
        '', '', 8, 'supported' if h3.get('all_equivalent') else 'not supported', 'TC01')
if h56:
    a = h56.get('H5', {})
    add('L17', 'H5 real dynamic data', 'Fibonacci bins: two gaps and fewer artefacts', 'Fibonacci bins below non-Fibonacci trend',
        'bin-size sweep on PTB golden-angle T1 data', 'exploratory (H5)', 'zenodo 20347380',
        f"two-gap {a.get('fib_two_gap')}; artefact residual Fib {a.get('fib_mean_resid', 0):+.3f} (log)", '', '', a.get('rows'),
        'inconclusive (artefact metric rises with bin size; T1 recovery within bins dominates)', '')
    b = h56.get('H6', {})
    add('L18', 'H6 GRPE phantom', 'PE-plane line ordering gap structure', 'golden-like (A*=1)', 'trajectory analysis',
        'exploratory (H6)', 'zenodo 4600937', f"{b.get('n_lines')} lines, increment {b.get('increment_deg_median', 0):.2f} deg on "
        f"pi-periodic lines (doubled-golden class); M acquired {b.get('acquired_M', 0):.3f} vs golden {b.get('golden_M_same_count', 0):.3f}, "
        f"Zaremba {b.get('zaremba_M', 0):.3f}", '', '', 1, 'killed (it is the A*=4 class)', 'TC01')
add('L20', 'Data convention', 'RAGA phantom geometry', '(protocol assumed) lines over pi with p=F(k-1)',
    'reconstruct with both conventions', 'P0 audit', 'all RAGA sets', 'directions over 2pi (doubled angle 2psi); as lines '
    'the acquired order is F(k-3)/F(k), A*=4-5', '', '', 7, 'protocol premise corrected', '')
add('L21', 'Quasicrystals', 'approximant complexity', 'none beyond TC01', 'none', 'triage', '', 'not run', '', '', '',
    'killed at triage', 'TC06')
ph = J('posthoc_h2.json')
if ph.get('allp233'):
    a = ph['allp233']
    add('L27', 'post-hoc (red team)', 'all 232 multipliers at N=233: NRMSE vs A*, M, M(w>=10)', 'none (post-hoc)',
        'prefix windows, same pipeline', 'exploratory (post-hoc)', 'N=233',
        f"rho(A*)={a['spearman_Astar']:.2f}, rho(M)={a['spearman_M']:.2f}, rho(M_w10)={a['spearman_M_w10']:.2f}; within A*<=5: "
        f"{a['spearman_Astar_within_Astar_le5']:.2f}/{a['spearman_M_within_Astar_le5']:.2f}/{a['spearman_M_w10_within_Astar_le5']:.2f}; "
        f"mirror floor median {100*a['mirror_floor']['median']:.1f}%, max {100*a['mirror_floor']['max']:.1f}%; p=144 rank {a['rank_of_144']}",
        '', '', a['n'], 'aggregate association supported; weak within A*<=5', 'TC01')
for k, v in (ho or {}).items():
    if isinstance(v, dict) and 'id' in v:
        add(v['id'], v['lens'], v['idea'], v['prediction'], v['test'], 'holdout confirmation', v['split'], v['result'],
            v.get('effect', ''), v.get('ci', ''), v.get('n', ''), v['status'], v.get('card', ''))
with open(os.path.join(RES, 'idea_ledger.csv'), 'w', newline='') as f:
    w = csv.DictWriter(f, fieldnames=list(rows[0].keys()))
    w.writeheader(); w.writerows(rows)
print(len(rows), 'ledger rows')
