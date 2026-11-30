# Project #1 — Continued fractions, Zaremba's conjecture and the ordering of radial MRI spokes

Report v1 · 30 Nov 2026 · Agent: Claude (Opus 5.5) · Folder owner: GMGloeb
Research only — phantom and simulated data. Nothing here is a statement about clinical use.

---

## One-page summary

**Question.** Golden-angle and RAGA radial orderings give good k-space coverage for every window of consecutive
spokes, but RAGA only exists for Fibonacci-type spoke counts. Can a multiplicative ordering x_n = n·p mod N on an evenly
spaced grid of *any* N, with p chosen so that p/N has small continued-fraction partial quotients (Zaremba), give the same
guarantees — and does that show up in real and simulated images?

**Answer.**
1. **Gap metric (theory): yes.** For x_n = n·p mod N every sliding window is a rotation of a prefix (Proposition 1).
   The worst-window coverage M (w·largest gap/N; 1 = perfect) obeys **M < ⌊(A+4)²/4⌋/(A+2)**. Here A is the largest
   partial quotient of p/N, with the last one counted as a_m − 1 (Proposition 3). It is proved conditional on the
   explicit three-distance formula, and verified directly on all 608,234 pairs with 20 ≤ N ≤ 2000: 0 violations, and
   97.5–99.9 % tight in every class. Every N in that range has an ordering with A\* ≤ 5 and M ≤ 2.41 (median 2.08). The
   irrational golden angle gives 1.89. Confirmatory H1a and H1b are supported.
2. **The obvious alternative often fails on M.** The "nearest-golden" multiplier p = round(N/φ) on the same grid (a
   2014 Siemens patent) has A\* > 5 for 54 % of N. It is worse than the M-optimal ("Zaremba") multiplier by ≥ 0.2 in
   M for 80 % of N (76–87 % under the patent's variants). Pre-registered H1c is supported. **But this matters in images
   only when M is very large:** in simulation, round(N/φ) at N = 200 and 512 (M 4.9 and 7.1) has median NRMSE 1.40× and
   1.24× the golden angle's (up to 2.6×); elsewhere it is roughly comparable with the Zaremba choice (pooled median
   ratios 1.016 vs 1.018).
3. **Real phantom data (H2): negative as pre-registered; positive association post hoc.**
   - The pooled correlation between prefix max gap and window NRMSE failed at every N (ρ −0.16 to 0.26), because window
     length confounds it.
   - Bounded-A\* orderings were not within 5 % of Fibonacci: median excess 1–8 %, up to 17 %, partly because half the
     windows are Fibonacci lengths.
   - Over all 232 multipliers at N = 233 (post-hoc, after the red team), mean NRMSE tracks M (Spearman 0.95) and A\*
     (0.93). Among A\* ≤ 5 the association is weaker: 0.80 with M, 0.69 with A\*.
   - Mirror-image orderings, which have identical gaps, differ by median 0.5 % and up to 3.5 %. That floor limits what
     any gap statistic can explain.
4. **Simulation at non-Fibonacci N (H3): not equivalent at every window.** The pre-registered TOST (±5 % at every w)
   failed at all 8 N. The Zaremba ordering is:
   - within about ±3 % of the golden angle on average at non-Fibonacci windows;
   - 4.5–19.6 % *better* at w = N, where its grid fills uniformly;
   - up to 12.6 % worse at Fibonacci-length windows, where the golden angle is at its two-gap optimum.

   All three patterns were confirmed on held-out N = 300 and 500. RAGA on the nearest Fibonacci grid behaves like the
   golden angle.
5. **Data finding that corrects the protocol's premise.** The RAGA phantom sets are stored as *directions over 2π*
   (doubled golden angle 2ψ, as the paper and the Zenodo record state). Read as k-space lines, the acquired order is
   F(k−3)/F(k) = [0;4,4,4,…] (A\* = 4–5), not the Fibonacci A\* = 1 order. The PTB 3D GRPE phantom likewise steps
   137.5° between π-periodic lines: the same A\* = 4 class (M = 2.30 vs 1.87 golden). In images this costs little:
   the acquired line order ranks 6th of 232 at N = 233, +2.9 %.

**Bottom line.** The "RAGA-like guarantee for any N" holds for the **gap metric**, with an explicit, near-sharp bound
and Zaremba as the existence result. At the image level, a Zaremba ordering behaves like the golden angle, slightly
worse at Fibonacci windows and better at the full grid. It does not reproduce RAGA's Fibonacci-window optimum at other
N. Its practical advantages are the equidistant grid (one PSF, exact reordering) for any N, and avoiding the occasional
catastrophic round(N/φ).

**Confidence.** High for the theory and H1 (exact; proof plus exhaustive check; reviewed by an independent agent).
Moderate for the image-level conclusions: one phantom, one slice, one session, gridding reconstruction, a static object
and effects of a few per cent. The holdouts are the same phantom and session, so they are not independent replications.

**New vs known.** Known: three-distance theorem; Zaremba's conjecture and its partial proofs; multiplicative orderings on
equidistant grids (RAGA for Fibonacci N; patents by Stemmer and by Koktzoglou et al. for other N); SILVER for window-set
optimisation. Multiplicative orders chosen by simulation search are also anticipated by Koktzoglou et al. Not found in
the literature we or the red team searched (§9):
- the explicit, near-sharp finite-N bound with Zaremba as the guarantee for every N;
- the quantified failure rate of round(N/φ);
- the observation that the doubled golden angle on full spokes is an A\* = 4 ordering.

Treat these as *candidate* contributions pending a specialist literature check.

---

## 1. Data and conventions

- 52/52 delivered files match `MANIFEST.sha256`. The owner approved fetching 4 Tier B files (`data_res_S0377/S0987/S1597`,
  PTB GRPE phantom); all 4 match `mri_manifest.tsv` MD5. Bin and in vivo `.cfl` files were not fetched (not needed).
- Counts in the brief reproduce: 512 × N × 18 for N ∈ {21, 55, 89, 233, 377, 987, 1597}; `_ind[n] = n·F(k−1) mod N`.
- **Geometry (PC3; `data_audit.md` §5, `figures/pc3_convention.png`).** Columns are in grid order, column j = full spoke
  with direction 2πj/N (only this gives a clean phantom). Every N is odd, so the directions give N distinct lines; line m
  is column m·(N+1)/2 mod N. This is the RAGA paper's "doubled golden ratio angle" 2ψ (Zenodo record: spoke angle
  2ψ¹ for the resolution sets). H2 re-orders lines on the π-grid as the protocol intends; for a static phantom this is
  exact apart from a +12 % signal transient on the first acquired spoke (column 0 = line 0, common to every
  multiplicative ordering).
- Gradient delay: echo centroid ≈ 256.48 samples with a −0.17 cos2θ term; a per-dataset model is applied identically
  to every subset.

## 2. Methods (short)

- **Metrics.** A\* (protocol convention) and A_eff (last quotient as a_m − 1); M(p,N) = max_{3≤w≤N} w·G(w)/N; mean over w;
  worst max/min gap ratio. Exact O(N) computation per (p,N) (reverse linked list for the max gap, running minimum of
  ‖kp‖ for the min gap); validated against brute force and the pilot.
- **Reconstruction (primary).** finufft gridding, DCF = max(|r|, 0.25) × angular Voronoi weight, RSS over 18 coils,
  256² (2× readout oversampling removed). NRMSE and SSIM inside a phantom mask; SPR from the trajectory alone
  (exclusion radius 3 px).
- **H3 simulation.** ESPIRiT maps (sigpy) from the full-233 data; complex ground truth; NUFFT forward model along each
  ordering; complex Gaussian noise at the data's level (σ from the outer readout samples, scaled to simulation units);
  20 draws with common random numbers; reference = calibrated-scale RSS of the noise-free coil images (amendment A1).
- **Pre-registration** frozen at 2026-11-30T18:45:59Z (`prereg.md`, SHA-256 7adecc12…; reproducible as
  `head -n 131 prereg.md | sha256sum`). Amendments A1–A4 (all made before the corresponding outcome data) are appended.
- Everything rebuilds with `python code/run_all.py` (seeds fixed; versions in `environment.txt`,
  `requirements_freeze.txt`; ≈ 2 h on 2 cores; needs the 4 Tier B files in `data/`). Each step was run and checked
  individually in this session; the full chain was not re-run end to end in one pass.

## 3. Results — confirmatory lane

### H1 (exact enumeration, 20 ≤ N ≤ 2000, every p ≤ N/2 coprime to N: 608,234 pairs)

| | prediction | result | verdict |
|---|---|---|---|
| H1a | every N has p with A\* ≤ 5 | holds; only N = 54, 150 need 5 (30 need 4, 1085 need 3, 854 need 2, 10 reach 1) | supported (known) |
| H1b(i) | f(A) does not grow with N | max M in N ∈ [1001,2000] exceeds [20,1000] by ≤ 0.024 for A = 1…10 (limit 0.05); f creeps up towards the Proposition 3 bound, so "bounded" is the accurate word | supported |
| H1b(ii) | f increases with A | f(1…10) = 1.999, 2.140, 2.297, 2.574, 2.771, 3.043, 3.254, 3.520, 3.737, 4.002 (9/9 increasing) | supported |
| H1b(iii) | (f(5) − f(1))/f(1) ≤ 0.5 | 0.386 (passes a lenient threshold; a 39 % rise is not "small") | supported as pre-registered |
| H1c | p = round(N/φ) worse than p_Z by ≥ 0.2 for ≥ 20 % of N | 80.0 % (79.9–80.1 % with/without piloted N); prime N only 75.9 %; patent's "prime closest to N/γ" variant 86.9 % | supported |

Same values with and without the four piloted N (200, 233, 256, 360). The M-optimal p over *all* p always has A\* ≤ 5.
`tables/zaremba_orderings.tsv` gives the best multiplier for every N (p, A\*, continued fraction, M, mean, gap ratio,
successive step). Examples: N = 64 → p = 19 (M 2.031), 100 → 27 (2.000), 128 → 47 (1.984), 200 → 53 (2.050), 256 → 75
(2.031), 400 → 117 (2.100), 409 → 121 (2.054; round(409/φ) = 253 gives 2.384), 512 → 149 (2.078; round gives 7.11),
1000 → 179 (2.090; round gives 12.9). Figure: `figures/h1_M_vs_Astar.png`.

### H2 (real phantom data; prefix windows; holdout N = 89 excluded)

| N | H2a pooled ρ [95 % CI] | within-w median ρ | H2b max ratio (A\* ≤ 3, w ≥ 13) | H2c | median NRMSE ratio vs Fibonacci: A\*=2 / 3 / 4 / 5 / random / sequential |
|---|---|---|---|---|---|
| 233 | −0.16 [−0.27, −0.04] | 0.87 | 1.079 (p=64) | ✓ | — / 1.033 / 1.091 / 1.135 / 1.345 / 7.02 |
| 21 | 0.26 [0.08, 0.42] | 0.83 | n/a | ✗ (w = 20) | — / — / 1.019 / 1.009 / 1.171 / 2.28 |
| 55 | 0.10 [−0.04, 0.24] | 0.85 | 1.058 (p=12) | ✓ | — / 1.014 / 1.013 / — / 1.192 / 3.47 |
| 377 | −0.13 [−0.25, −0.01] | 0.87 | 1.123 (p=112), 1.094 (p=79) | ✓ | 1.032 / 1.035 / 1.066 / 1.044 / 1.356 / 7.35 |
| 987 | −0.09 [−0.21, 0.02] | 0.88 | 1.113 (p=265), 1.174 (p=206) | ✓ | 1.041 / 1.083 / 1.091 / 1.100 / 1.389 / 7.90 |
| 1597 | −0.11 [−0.22, 0.02] | 0.88 | 1.098 (p=467), 1.144 (p=338) | ✓ | 1.044 / 1.026 / 1.060 / 1.136 / 1.362 / 8.18 |

- **H2a not supported** at any N (threshold 0.6). The pooled statistic is confounded: the normalised gap is roughly
  w-invariant for good orderings while NRMSE falls steeply with w. The pre-specified secondary (within-w ρ) is strong
  everywhere; SSIM and SPR gave the same picture; multi-start and rescaled-NRMSE sensitivity analyses did not change it.
- **H2b not supported**: every A\* ≤ 3 ordering exceeded 1.05 × Fibonacci at some w ≥ 13.
- **H2c supported** for N ≥ 55; at N = 21 the sequential ordering ties the others at w = 20 ≈ N.
- Paired Wilcoxon tests across w (Holm within N) put every ordering above Fibonacci at N ≥ 233 (p_Holm ≤ 0.014); at
  N = 21 and 55 the comparisons with 5 and 9 windows were underpowered (A\*-ordering p_Holm 0.08–0.31).
- Secondary orderings: the mirror ordering N − F(k−1) (identical gaps) differs from Fibonacci by median 1.2–2.8 %, max
  5.4 %; the acquired doubled-angle line order (A\* = 4–5) by median 0.9–3.7 %, max 12.7 %.
- Figures: `figures/h2_nrmse_vs_w_N233.png`, `figures/h2_example_windows_N233.png`.

**Interpretation after the red-team review.**
- The Wilcoxon tests pair nested windows of one ordering, so they are not independent replicates. The mirror of the
  Fibonacci ordering, which has identical gaps, is also "significantly" worse than Fibonacci by the same test. So they
  do not isolate an A\* effect.
- Split by window type, much of the A\* = 2–3 excess sits at Fibonacci windows (`tables/posthoc_h2.json`). Examples:
  N = 377, A\*=3: 1.058 at Fibonacci windows vs 1.005 at non-Fibonacci windows; N = 1597, A\*=2: 1.059 vs 1.019.
- **Post-hoc fair test (exploratory): all 232 multipliers at N = 233**, same pipeline and prefix windows
  (`tables/posthoc_allp233_summary.tsv`).
  - Fibonacci p = 144 ranks 1st and its mirror p = 89 ranks 2nd.
  - Median mean-NRMSE excess by A\* class:

    | A\* | 1 | 3 | 4 | 5 | 6 | 8 | 10 | 12 |
    |---|---|---|---|---|---|---|---|---|
    | median excess | 0.9 % | 3.5 % | 6.2 % | 10.0 % | 10.7 % | 21.9 % | 24.7 % | 28.3 % |

  - Spearman with mean NRMSE ratio: A\* 0.93, M 0.95, M over w ≥ 10 0.96. Within A\* ≤ 5: A\* 0.69, M 0.80.
  - Mirror-pair floor: median 0.5 %, 90th percentile 1.8 %, max 3.5 %.
  - The acquired doubled-angle line order p = 55 ranks 6th (+2.9 %).
- Within-w ρ depends on the subset:
  - 0.74–0.95 among the multiplicative primary orderings (which include the extreme sequential one);
  - 0.73–0.84 among random permutations alone;
  - 0.50–0.70 in the red team's deterministic-only subset.

  The holdout E1 value (0.905) inherits this mix.

### H3 (simulation, N ∈ {64, 100, 128, 200, 256, 360, 400, 512})

TOST (±5 % of the golden-angle mean NRMSE, paired over 20 draws, every w, Holm across N): **not supported** — Holm
p = 1.0 at every N. The two-sided margin was bound to fail at w = N, where the Zaremba ordering is the uniform grid
(a design flaw). With w = N excluded, or as one-sided 5 % non-inferiority, it still fails at 7 of 8 N (red team). Noise
is irrelevant to the decision: the NRMSE coefficient of variation across draws is ≈ 0.2 %, so this is effectively one
deterministic comparison on one object. Relative NRMSE difference, Zaremba vs golden angle, by window (%,
`tables/h3_summary.json`):

| N (p) | Fibonacci w < N: mean | non-Fibonacci w < N: mean (max) | w = N |
|---|---|---|---|
| 64 (19) | +1.4 | −2.7 (−0.4) | −9.6 |
| 100 (27) | +1.8 | −0.9 (+2.1) | −13.5 |
| 128 (47) | +3.6 | −0.2 (+1.8) | −17.4 |
| 200 (53) | +3.0 | 0.0 (+4.8) | −19.6 |
| 256 (75) | +3.5 | −1.7 (+2.4) | −14.0 |
| 360 (157) | +3.8 | +0.4 (+4.8) | −7.8 |
| 400 (117) | +5.5 | +1.3 (+5.8) | −4.5 |
| 512 (149) | +4.1 | +1.9 (+9.8) | −6.0 |

Other orderings (median ratio to golden angle over all N and w): RAGA on the nearest Fibonacci grid 1.000 (0.91–1.04),
tiny golden ψ2 1.007, ψ7 1.003 (up to 1.22 at small w), nearest-golden p_g 1.012 but up to 2.57, sequential 4.5.
Sensitivity with noise σ × 2 (5 draws, amendment A3): still not equivalent at any N (Holm p 0.89–1.0; largest
|difference| per N 4.8–8.4 %). Figure: `figures/h3_nrmse_vs_w.png`.

## 4. Results — exploratory lane (ledger: 13 exploratory tests, 1 post-hoc analysis and 5 holdout confirmations; see `idea_ledger.csv`)

- **Holdout confirmations** (each run once, specified in `research_log.md` before running):
  E1 within-w ρ at N = 89: 0.905 (≥ 0.6) — confirmed. E2 dose-response at N = 89: A\*=3 1.029 < A\*=4 1.039 < A\*=5 1.089
  < random 1.253 — confirmed. E3–E5, H3 holdout N = 300 and 500 (specified before running):
  - E3: Fibonacci-window excess > non-Fibonacci: +1.6 vs −0.7 % at N = 300; +3.5 vs −1.9 % at N = 500. Confirmed.
  - E4: Zaremba better at w = N by ≥ 3 %: −15.7 % and −6.2 %. Confirmed.
  - E5: |mean difference at non-Fibonacci w| ≤ 3 %: −0.7 % and −1.9 %. Confirmed.

  The H2 holdout (N = 89) and the H3 holdout share the phantom, session and forward model with the data that suggested
  the patterns, so they test reproducibility across N, not across objects.
- **Proposition 3** (sharp bound) — see §1 of the summary and `theory.md`.
- **Sliding windows (TC09).** The bit-reversal ordering wins on prefixes (M 1.992 at N = 256), but its worst sliding
  window is 2.977 (prediction "≥ 3": direction right, threshold missed). Zaremba orderings have sliding = prefix (2.031).
- **Eddy-current trade-off (TC05, Proposition 6).** A successive step s forces A\* ≥ ⌊180°/s⌋ − 1 (attained for every
  threshold tested). The cost is confined to windows shorter than ~180°/s. With s ≤ 15°, the median best M is 3.57 over
  w ≥ 3 but 2.21 with that window floor (red team).
- **Phyllotaxis/tiny golden angles (TC07).** Irrational M: golden 1.893; ψ2–ψ4 1.893; ψ5 1.932; ψ6 2.187; ψ7 2.425
  (prediction 3.0–3.6 was too pessimistic); all nobles 1.893 when w ≥ 50. Doubled golden angle on lines: 2.339.
- **QMC bridge (TC02).** Korobov-lattice star discrepancy ranks multipliers like M (ρ 0.77–0.88); partly supported.
- **Aliasing (TC08).** SPR tracks the largest angular gap (ρ = 0.97) more than w (|ρ| = 0.89); a simple
  "onset radius × gap = constant" law was not supported (CV 0.98).
- **Counting good multipliers (TC04).** #{p: A\* ≤ 5} grows like N^0.68; but some N ≥ 500 have only 8 (prediction ≥ 10
  failed).
- **H4 (3D, simulation).** Distinct nearest-neighbour distances in the parameter square ≤ 3–4 for golden means, plastic
  Kronecker and a searched rank-1 lattice (five-distance bound respected). The lattice did **not** beat the 2D golden
  means on worst-window hemisphere covering (3.6–3.8 vs 2.85–2.87, ×√w); torus translation-equivalence is exact but the
  area-preserving map breaks it on the sphere (covering varies 1–6 % with window start). No "3D RAGA for any N" found.
- **H5 (PTB golden-angle T1 data).** Fibonacci bin sizes are exactly two-gap and non-Fibonacci sizes three-gap. The
  background artefact metric *rises* with bin size (0.23 → 0.28), so it is dominated by T1 recovery within each bin, not
  by undersampling. **Inconclusive.**
- **H6 (PTB 3D GRPE).** 128 radial PE lines, 137.51° steps on π-periodic lines → A\* = 4 class; M 2.30 vs golden 1.87 and
  Zaremba (p = 47) 1.98 for 128 lines (trajectory analysis only).

## 5. Negative results

H2a (all N), H2b (all applicable N), H2c at N = 21, H3 TOST (all N), the ψ7 prediction (TC05/TC07), TC04 minimum
count, TC08 onset law, H4 lattice "3D RAGA", TC09 threshold, TC06 (killed at triage). H5 is inconclusive, not negative.

## 6. Limitations

- One phantom, one slice, one sequence; retrospective reordering of a static object (exact except the first-spoke
  transient). The in vivo RAGA data (Tier B) and fastMRI were not used.
- Gridding (non-iterative) reconstruction only; the pre-registered optional CG-SENSE sensitivity was not run. Iterative
  or compressed-sensing reconstructions may weigh gap structure differently.
- H3 depends on the forward model (ESPIRiT maps from the same data, Gaussian noise at an estimated level).
- NRMSE differences of a few per cent are comparable with the mirror-ordering floor (≤ 5.4 %).
- The 2026 Zaremba results are preprints; Zaremba's constant 5 is a conjecture. Our A\* ≤ 5 statement is computational
  for N ≤ 2000.
- Pilot N (200, 233, 256, 360) were seen before pre-registration; H1 is unchanged without them.
- Novelty audit by web search only (no Scopus/Web of Science; no patent-database search beyond Google Patents). Some
  prior art in §9 was found by the red team and not read by the author.
- The holdouts reuse the same phantom and session.
- M over w ≥ 3 over-penalises orderings whose large quotient is the first one (e.g. tiny-golden-type multipliers); a
  window floor matched to the shortest window of interest is the better figure of merit.

## 7. Red team

An independent agent (no access to the author's reasoning) re-derived and re-ran the analyses; full report in
`red_team_report.md`, its scripts copied to `red_team_code/` (paths inside them point to the cloud workspace). **No FATAL issues.** What survived: the data convention (confirmed
from k-space alone — each column's nearest unreversed neighbour is j ± 1 and nearest reversed neighbour j ± (N±1)/2, which
only the 2πj/N geometry explains), Propositions 2–3 as inequalities, all H1/H2/H3 numbers (reproduced exactly), H6, the
transient-spoke check (excluding line 0 changes ratios by ≈ 1 %), and the narrow novelty claim. What changed as a result
(MAJOR items, all acted on):

1. **Proposition 3 was not sharp for odd A.** r is an integer, so the tight form is ⌊(A+4)²/4⌋/(A+2) (2.000 for A = 1,
   2.857 for A = 5). Re-verified here on all 608,234 pairs: 0 violations, max ratio 0.9994. Conjecture 1 and Corollary 1
   restated (`theory.md`).
2. **Small steps cost less than Proposition 6 suggests.** The cost is confined to windows shorter than ~180°/s; with a
   window floor the median best M under a 15° limit drops from 3.57 to 2.21.
3. **H1c's ΔM is not image-material in general.** In H3 the nearest-golden ordering's pooled median NRMSE ratio to the
   golden angle (1.016) is no worse than Zaremba's (1.018); it is clearly worse only where its M is very large
   (N = 200, M 4.86, median ratio 1.40; N = 512, M 7.11, 1.24, max 2.57). Searching the ~8 integers nearest N/φ
   (as Koktzoglou et al.'s simulation search would) still leaves ΔM ≥ 0.2 for 52.7 % of N (median 0.23), against
   80 % for plain rounding.
4. **H2's per-class Wilcoxon tests do not isolate an A\* effect.** The mirror of the Fibonacci ordering (identical gaps)
   is "significantly" worse than Fibonacci at every window by the same test (p = 1.2·10⁻⁴); nested windows are not
   independent replicates; half the windows are Fibonacci lengths, which favour p = F(k−1); "smallest p" orderings put
   their large quotient first; and the within-w ρ is inflated by the 20 random permutations (0.50–0.70 among
   multiplicative orderings alone). The fair test — all 232 multipliers — is reported in §4 (post-hoc).
5. **H5's artefact metric rises with bin size**, so it cannot detect undersampling streaks: inconclusive, not negative.
6. **Process.** Amendment and log timestamps had been typed as estimates and were later than the actual write times
   (substance unaffected: every amendment and holdout specification precedes the outcome it concerns). Corrected
   append-only (prereg A5; research log 2026-11-30T19:45Z entry). The H3 scale constant is now rebuilt by
   `code/calib_scale.py`; the red team found it depends on the test object by about ±0.6 %, which shifts all orderings
   equally.

MINOR items fixed: figure bound, TC09 scoring ("threshold missed"), Observation 2 wording, H1b(i) worded "bounded".

## 8. Deviations from protocol and pre-registration

- Protocol premise corrected (data convention, §1). H2 run in the protocol's line framework by column remapping.
- H1 enumerated exhaustively (superset of the protocol's sampling).
- H2 at N = 233: no multiplier has A\* = 2; A\* = 3, 4, 5 used (pre-registered).
- PC3 numeric criterion amended after a first failure (scalloped phantom outline; logged).
- Amendments A1 (H3 reference scale constant), A3 (noise ×2 sensitivity with 5 draws), A4 (single-precision NUFFT for
  H3, |ΔNRMSE| ≤ 4e-6) — all before H3 outcomes.
- Optional CG-SENSE sensitivity not run (time).
- Post-hoc analyses added after the red-team review (`code/h2_posthoc.py`), labelled post-hoc throughout.
- Timestamps of amendments A1–A4 and three log entries corrected append-only (A5); order of events unaffected.

## 9. Novelty audit (closest prior work)

| Work | What it does | Difference from this study |
|---|---|---|
| Winkelmann et al., IEEE TMI 26(1):68–76 (2007), doi:10.1109/TMI.2006.885337 | golden-angle (111.25°) radial ordering | irrational, any window; no equidistant grid |
| Wundrak et al., IEEE TMI 34(6):1262–1269 (2015); MRM 75(6):2372–2378 (2016) | tiny golden angles ψ_N = π/(τ+N−1) | irrational; small steps |
| Scholand et al. (RAGA), MRM 2024, doi:10.1002/mrm.30247 | Fibonacci / generalised-Fibonacci rational approximations on an equidistant grid; SPR minima at Fibonacci window sizes | only (generalised) Fibonacci N; no criterion for other N; uses doubled angles for full spokes |
| Stemmer (Siemens), US 10,067,212 B2 (priority 2014) | prime N, increment ≈ round(N/γ)·π/N; window uniformity asserted, "not proven with mathematical rigor" | we show round(N/φ) is poor for 76–87 % of N and give the continued-fraction criterion and bound |
| Koktzoglou, Giri, Edelman, US 10,120,048 B2 (priority 2014) | coprime multipliers on a 180°/N grid for small steps | no window analysis |
| Schauman, Okell, Chiew (SILVER), bioRxiv 10.1101/2020.06.25.171017; MRM | optimises a continuous increment for a set of window sizes | not equidistant; numerical optimisation, no arithmetic guarantee |
| Köhler, IEEE NSS 2004 | golden-section projection access order for iterative CT | convergence ordering, not window coverage |
| Chan et al., MRM 61:354–363 (2009) | 3D golden means | used as H4 baseline |
| Bourgain & Kontorovich, Ann. Math. 180(1):137–196 (2014); Shkredov arXiv:2603.14116; Zhang arXiv:2605.02518 | Zaremba's conjecture (density one; primes; all N with large constant — preprints) | number theory; no MRI link |
| Haynes & Marklof, ASENS 53:537–557 (2020); arXiv:2009.08444 | higher-dimensional gaps; five-distance theorem | used for H4 |

Further prior art found by the red team (read by the red team, not by the author unless stated): Mueller, Yagel &
Cornhill, IEEE TMI 16(2):223–230 (1997), weighted-distance projection ordering for arbitrary N in CT; Philips
US 7,206,441 (Köhler; golden-section projection order); GE stationary-CT "Golden Ratio Firing" patents (US 7,835,486;
7,706,499; 7,616,731 — Fibonacci number of equally spaced sources advanced by the previous Fibonacci number, a RAGA-like
order predating RAGA; **UNVERIFIED**); Oxford SILVER patent US 11,802,926 B2; Fyrdahl et al., MAGMA 34:109–118 (2021),
continued-fraction view of tiny golden ratios; Goda, arXiv:2404.16352 (quasi-uniform Kronecker sequences ⇔ badly
approximable α); de Bruijn & Erdős 1949; van Ravenstein, Fibonacci Quarterly 27(1) (1989).

**Assessment after review.** Classical: "bounded partial quotients ⇔ bounded normalised gaps". Anticipated in practice:
multiplicative orders on equidistant grids for arbitrary N, and choosing the multiplier by simulation/search
(Koktzoglou et al.). Candidate new: the explicit, near-sharp finite-N bound M < ⌊(A+4)²/4⌋/(A+2) for rational rotations
with Zaremba as the existence guarantee for every N; the quantified failure rate of round(N/φ); and the observation that
the doubled golden angle on full spokes is the A\* = 4 class (true of both the RAGA phantom data and the PTB GRPE
phantom). The image-level benefit over simpler choices was **not** demonstrated (H3).

## 10. Bridge glossary

| MRI term | Number theory / QMC term | Meaning here |
|---|---|---|
| full radial spoke (line through k = 0) | point on the circle ℝ/πℤ | spokes at θ and θ+π are the same line |
| equidistant grid of N spokes | ℤ/N | RAGA-style grid; one PSF / Toeplitz kernel |
| spoke ordering x_n = n·p mod N | rational rotation by p/N | multiplicative ordering |
| temporal window / sliding window | orbit segment; prefix after rotation | Proposition 1: windows = rotated prefixes |
| angular gap between neighbouring spokes | gap of the three-distance theorem | ≤ 3 lengths |
| worst-window coverage M | sup of normalised dispersion n·max gap | 1 = uniform; golden ≈ 1.89 |
| golden angle 111.25° | rotation by 1/φ = [0;1,1,1,…] | A = 1 |
| doubled golden angle (2ψ, 137.5° on directions) | rotation by 1/φ³ = [0;4,4,4,…] on lines | A = 4 |
| tiny golden angle ψ_N | noble number [0;N,1,1,…] | large head quotient, golden tail |
| RAGA ordering | convergent F(k−1)/F(k); periodic approximant | A\* = 1 |
| "Zaremba ordering" | p/N with bounded partial quotients | A\* ≤ 5 for all N ≤ 2000 |
| time–angle sampling pattern | 2D Korobov lattice (n/N, np/N) | Zaremba's good lattice points |
| streak artefacts | aliasing from angular gaps | SPR tracks the largest gap |
| eddy-current-friendly small step | small first partial quotient forbidden | A\* ≥ ⌊180°/s⌋ − 1 |

## 11. Practical note — implementing a Zaremba ordering (no scanner validation claimed)

`data/zenodo_20347380/t1_golden_radial.seq` (PyPulseq, Pulseq 1.4.2; 400 spokes, TR 6.12 ms) encodes each spoke's angle
in separate GX/GY trapezoid amplitudes per block, with an MD5 `[SIGNATURE]` at the end. Hand-editing the text would
invalidate the signature, so regenerate it with PyPulseq: keep every timing and RF event, and replace the angle list by
θ_n = π·(n·p mod N)/N with N, p from `tables/zaremba_orderings.tsv` (e.g. N = 400 → p = 117, or N = 409 → p = 121), using
full spokes over π (not doubled angles). Store N and p in the data header so the angles can be reconstructed exactly.

## 12. Next steps (what would change the conclusions)

- In vivo or moving-object data with a *prospective* Zaremba acquisition (the RAGA in vivo Tier B set, or a new scan) —
  the only way to see whether the w = N uniformity advantage and the Fibonacci-window penalty matter in practice.
- Iterative (CG-SENSE / CS) reconstructions, which may change the relative weight of the largest gap.
- A tie-breaking rule that penalises Fibonacci-window deficits (e.g. minimise the mean over w, or a weighted M) and its
  test on held-out N.
- A specialist literature check (MRM/ISMRM proceedings, CT view-ordering literature, patent databases) before claiming
  novelty.
- fastMRI is Cartesian and would not change these conclusions; mridata.org 3D FSE could support an H4 follow-up.

## Sources

Read during this study (by the author unless marked):
- Scholand N et al. Rational approximation of golden angles: accelerated reconstructions for radial MRI. MRM 2024,
  doi:10.1002/mrm.30247 — https://www.ncbi.nlm.nih.gov/pmc/articles/PMC12034029/ ; arXiv:2401.02892.
- Data: Zenodo 12728657 (RAGA data; record states spoke angle 2ψ¹ for the resolution sets) — https://zenodo.org/record/12728657 ;
  PTB datasets zenodo 13207352, 20347380, 4600937 (GRPE README asks to cite doi:10.5281/zenodo.3647967).
- Winkelmann S et al. IEEE TMI 26(1):68–76 (2007), doi:10.1109/TMI.2006.885337.
- Wundrak S et al. Tiny golden angles, ISMRM 2015 #3638 (https://archive.ismrm.org/2015/3638.html); MRM 75(6):2372–2378
  (2016); IEEE TMI 34(6):1262–1269 (2015) (reference list of the RAGA paper).
- Chan RW et al. MRM 61:354–363 (2009) — https://www.pubmed.gov/19165897/
- Bourgain J, Kontorovich A. Ann. Math. 180(1):137–196 (2014), doi:10.4007/annals.2014.180.1.3; arXiv:1107.3776.
- Shkredov ID. arXiv:2603.14116 (2026, preprint). Zhang X. arXiv:2605.02518 v2 (2026, preprint).
- Moshchevitin NG, Shkredov ID. Pacific J. Math. 309(1):195–211 (2020), doi:10.2140/pjm.2020.309.195.
- Haynes A, Marklof J. Ann. Sci. ÉNS 53:537–557 (2020); arXiv:1707.04094; A five distance theorem for Kronecker
  sequences, arXiv:2009.08444.
- Three-distance statements: arXiv:1904.10815; arXiv:2104.09089; arXiv:2308.11999 (snippets only).
- Borda B. Optimal and typical L² discrepancy of 2-dimensional lattices, doi:10.1007/s10231-024-01440-4.
- Stemmer A (Siemens). US 10,067,212 B2 — https://patents.google.com/patent/US10067212B2/en
- Koktzoglou I, Giri S, Edelman RR. US 10,120,048 B2 — https://patents.google.com/patent/US10120048B2/en
- Schauman SS, Okell TW, Chiew M. SILVER — bioRxiv 10.1101/2020.06.25.171017; ISMRM 2021 #0882; US 11,802,926 B2.
- Köhler T. A projection access scheme for iterative reconstruction based on the golden section, IEEE NSS 2004.
- Feng L. Golden-angle radial MRI review, JMRI 56(1):45–62 (2022), doi:10.1002/jmri.28187.
- Piccini D et al. Spiral phyllotaxis, MRM 66:1049–1056 (2011).
- Buerger C et al., ISMRM 2010 #5021 (G-RPE with 111.25°); Prieto C et al., ISMRM 2009 #4721.
- Found by the red team, not read by the author: Mueller K, Yagel R, Cornhill JF, IEEE TMI 16(2):223–230 (1997);
  US 7,206,441 (Köhler); GE US 7,835,486 / 7,706,499 / 7,616,731 (UNVERIFIED); Fyrdahl A et al., MAGMA 34:109–118
  (2021), doi:10.1007/s10334-020-00859-z; Goda T, arXiv:2404.16352; de Bruijn & Erdős, Proc. KNAW 51:46–49 (1949);
  van Ravenstein T, Fibonacci Quarterly 27(1) (1989); Alessandri & Berthé, L'Enseignement Math. 44 (1998);
  Marklof & Strömbergsson, Amer. Math. Monthly (2017).
