# Red-team report: project #1 (Zaremba orderings for radial MRI)

Independent reviewer (Claude, separate session; no access to the authoring agent's reasoning). Review done 2026-11-30,
19:18–19:45 UTC. All scratch code and outputs are in `/home/claude/redteam/` (`conv_test.py`, `arith_check.py`,
`allp233.py` → `allp233.tsv`, `allp_an.py`, `m10.py`, `h2_check.py`, `h1c_check.py`, `h3_an.py`, `cgrid.py`,
`h6_check.py`, `tc05_w10.py`). Nothing under `/home/claude/mm/` was modified except for writing this file.
Severity tags: **FATAL** = claim wrong; **MAJOR** = claim needs restating; **MINOR** = wording or presentation;
**OK** = survived.

## Verdict

The study is careful and mostly honest, and its arithmetic is sound. The data convention (claim 1) survives a test that
uses the k-space data alone. Propositions 2 and 3 check out, and I found no counterexample to the bound. However, the
claim that the bound is "essentially sharp", and Conjecture 1, are **false for odd A**. The correct tight form is
⌊(A+4)²/4⌋/(A+2), which gives 2.0 rather than 2.083 for A = 1.

The weak point is the step from arithmetic to images:

- **H3 is negative at all 8 N.** The official `h3_summary.json` and my recomputation both give Holm p = 1.0 at every N.
  The failure is not only Zaremba being better at w = N. Even with w = N excluded, or with a one-sided 5 %
  non-inferiority test, the Zaremba ordering fails at 7 of 8 N. It is up to 12.6 % worse than the golden angle at some
  windows, and its median is 1.8 % worse.
- **"RAGA-like guarantees for any N" therefore does not transfer to image quality** at the pre-registered margin. The
  practical gains in M that H1c reports (ΔM ≥ 0.2 over the nearest-golden multiplier) do not show up in the simulated
  NRMSE: pooled medians are 1.018 for Zaremba versus 1.016 for nearest-golden.
- **H2's "larger A\* costs more NRMSE" survives only as an aggregate trend.** I re-ran all 232 multipliers at N = 233
  (Spearman ≈ 0.91 with A\*, 0.94 with M). The pre-registered evidence for it is weak: one ordering per A\* class,
  Wilcoxon tests over nested windows, and a window set in which half the lengths are Fibonacci numbers. The mirror of the
  Fibonacci ordering, whose gap structure is identical, is "significantly" worse than Fibonacci by the same Wilcoxon test
  (p = 1.2·10⁻⁴).
- **A\* is a poor quality label for orderings whose large partial quotient is the first one.** M's floor w ≥ 3 makes it
  penalise behaviour at windows shorter than ~180°/step. An A\* = 8 multiplier ranks 2nd of 232 in real-data NRMSE.
- **The H5 null rests on an invalid artefact metric:** the metric rises with bin size.
- **The narrow novelty claim survives my searches,** with closer prior art to cite (CT projection-access orderings,
  stationary-CT "Golden Ratio Firing", Koktzoglou's simulation search over integer multipliers, and the classical
  "quasi-uniform iff badly approximable" result).

| # | Claim | Verdict |
|---|---|---|
| 1 | 2π-direction grid order; acquired lines = F(k−3)/F(k), A\* = 4–5 | **OK** |
| 2 | Prop 2 (gap formula) | **OK** (MINOR: needs a citation to be a proof for all N) |
| 2 | Prop 3 bound | **OK** as an inequality; **MAJOR**: not sharp for odd A; Conjecture 1 false for odd A |
| 2 | Prop 6 and "small steps cost coverage" (§5, TC05) | **MAJOR**: cost confined to windows shorter than ~180°/s |
| 3 | H1a, H1b | **OK** (MINOR: H1b(iii) threshold lenient; "does not grow with N" should read "bounded") |
| 3 | H1c | **OK** literally, and robust to the patent variants; **MAJOR**: ΔM ≥ 0.2 is not shown to matter in images (H3 contradicts it) |
| 4 | H2 a/b/c outcomes as reported | **OK** (reproduced) |
| 4 | H2 interpretation (dose-response, Wilcoxon, within-w ρ) | **MAJOR** (pseudo-replication, window-set bias, inflation by random permutations); the aggregate trend survives in the all-p check |
| 5 | H3 implementation | **OK**; result is negative, and that is robust |
| 5 | Amendment timing | **MAJOR (process)**: amendments do precede outcomes, but their timestamps are future-dated |
| 6 | H6 (GRPE 137.5° on full lines) | **OK** (verified) |
| 6 | H5 ("no artefact advantage") | **MAJOR**: metric invalid, so the result is inconclusive, not killed |
| 6 | TC09 scoring | **MINOR**: the prediction "≥ 3" failed (2.977/2.988) but is scored "supported" |
| 7 | Novelty | **OK** (narrow claim), with additional prior art to cite |

---

## 1. Data convention (data_audit.md §5, prep.py, figures/pc3_convention.png)

**Checked.** Whether the column geometry can be established without judging images, the line→column map, alternative
conventions, and consistency with the RAGA paper.

**Ran.** `conv_test.py` builds 1D projections per column (|IFFT| per coil, centre FOV) for N = 21, 55, 233 and 377. For
each column it finds the nearest other column without reversal and with the projection reversed.

**Found.**

- For every N, the nearest unreversed neighbour of column j is j ± 1 (all columns). The nearest *reversed* neighbour is
  j ± (N ± 1)/2. At N = 233 the offsets were 117 (117 columns) and 116 (116 columns).
- Only the geometry "column j = direction 2πj/N" fits this. Columns at j and j + (N+1)/2 are the same line, π/N apart and
  traversed in opposite directions. Under the π-convention (column j at πj/N), offset ~N/2 would be a near-perpendicular
  line.
- Columns are therefore stored in grid order with directions over 2π, as claimed.
- The remaining freedoms are orientation (±2πj/N) and a global rotation offset. Both give a clean but mirrored or rotated
  image, and both leave A\* unchanged, since A\* is mirror-symmetric and multiplicative orderings are rotation-equivalent.
  If `_ind` were read as its inverse, the multiplier would become ±F(k−1)⁻¹ ≡ ±F(k−1) mod F(k) (Cassini identity), which
  is again the same class.
- The line→column map m·(N+1)/2 mod N is correct, since 2·(N+1)/2 ≡ 1. `prep.subset_by_lines` returns the 2π direction,
  so readout reversal is handled, and the DCF takes the angle mod π.
- The RAGA paper confirms the doubled golden ratio angle 2ψ¹ over the full circle with odd S
  ([PMC12034029](https://pmc.ncbi.nlm.nih.gov/articles/PMC12034029/), §2.2.4, Eq. 12; doi:10.1002/mrm.30247). As lines,
  2F(k−1) mod F(k) = F(k−3), and F(k−3)/F(k) = [0; 4, 4, …], so A\* = 4–5. Verified by algebra and by the table.

**Severity: OK.**

Note (MINOR). Because H2 realises line orderings by column selection, the readout direction of each line is fixed by the
acquisition, not by the ordering. For example, the Fibonacci ordering p = 144 uses directions +n·111.25°, and its mirror
p = 89 uses −n·111.25°. Effects that depend on readout direction (echo at 256.48, delay residuals, off-resonance)
therefore differ between mirror orderings. This is one candidate cause of the mirror differences in §4. A prospective
acquisition over [0, π) would not reproduce it.

## 2. Theory (theory.md; code/theory_checks.py, code/arith.py)

**Checked.**

- Proposition 2 tiling and gap multiplicities: the counts sum to n.
- The lengths sum to N via the identity q_kη_{k−1} + q_{k−1}η_k = N. I re-derived it from
  p_kq_{k−1} − p_{k−1}q_k = (−1)^{k−1} with η_k = (−1)^k(q_kp − p_kN). Correct.
- Proposition 3:
  - first strict step n ≤ (r+1)q_k + q_{k−1} − 1;
  - monotonicity of h(u): dh/du has the sign of 1 − ρ(r+1). Correct.
  - case 1 gives < 2; for r = 1 it is = 2, with strictness coming from the first step;
  - case 2: h(1) decreases in ρ, with derivative −r/(1+ρ)²;
  - ρ > 1/(a+1);
  - last level: ρ = 1/a_m exactly and r ≤ a_m − 1, so a = a_m − 1, and case 1 is impossible there;
  - first level: u = 0 only;
  - mirror argument and monotonicity of g(a) = (a+4)²/(4(a+2)). All correct.
- Range of w: the bound holds for every n ≥ 1, so the M range 3 ≤ w ≤ N is covered.

**Ran.**

- `arith_check.py`:
  - `Astar` against `Astar_nb` for all 109,498 coprime pairs with N ≤ 600: 0 mismatches;
  - an independent brute-force M (sorted-prefix max gap) against `gap_stats_mult` for 150 random pairs with
    N ∈ [400, 2000]: 0 mismatches;
  - Prop 3 on those pairs with an independent A_eff: 0 violations.
- A tighter bound on `h1_all_pairs.npz` + `h1_Aeff.npy` (all 608,234 pairs).

**Found.**

1. **MAJOR. The bound is not sharp for odd A, and Conjecture 1 is false for odd A.**
   - In case 2, r is an integer in [1, a]. The maximum of (r+2)(a+2−r) over integers is ⌊(a+4)²/4⌋, not (a+4)²/4. So
     M < ⌊(A+4)²/4⌋/(A+2). For odd A this equals (A+3)(A+5)/(4(A+2)), strictly below the stated bound.
   - Check on all 608,234 pairs: 0 violations of the tighter bound, max M/bound 0.9994.
   - Tighter bounds for odd A: A = 1: 2.000 (stated 2.083; observed 1.9987); A = 3: 2.400 (2.450; obs 2.372);
     A = 5: 2.857 (2.893; obs 2.831); A = 7: 3.333 (3.361; obs 3.310); A = 15: 5.294 (5.309; obs 5.277).
   - Consequently Conjecture 1 (sup = (A+4)²/(4(A+2))) is false for every odd A. The sentence "f(A)/bound ranges 0.959
     (A = 1) …: the bound is essentially sharp" should be restated: against the tighter bound, A = 1 reaches 0.9994.
   - Corollary 1 with K = 5 should read M < 80/28 ≈ 2.857 (not 81/28).
2. **MINOR. Labelling.**
   - Prop 3 is called "proof" for all N, but its proof uses Prop 2, which theory.md labels as written from memory and
     verified only for N ≤ 400.
   - Either prove Prop 2 (the standard three-distance argument) or cite a source that states the explicit lengths. Two
     candidates, which I did not open, so verify before citing: Alessandri & Berthé 1998, L'Enseignement Math. 44; and
     Marklof & Strömbergsson 2017, Amer. Math. Monthly.
   - The direct check of M on all pairs up to 2000 is independent of Prop 2, so nothing numerical is at risk.
3. **MINOR. Inconsistent bound in a figure.** `figures/h1_M_vs_Astar.png` and `h1_extras.json` (`bound_violations`) use
   (A\*+4)²/(4(A\*+1)) against A\*. This is a weaker, older bound, not the one in theory.md.
4. **MAJOR (interpretation). Prop 6 and theory §5 / TC05: "small steps cost coverage".**
   - Prop 6 is correct: A\* ≥ ⌊180°/s⌋ − 1. But a large *first* quotient only degrades windows w ≲ a₁ ≈ 180°/s.
     theory.md's own Observation 2 says as much, and Wundrak et al. 2015 (IEEE TMI 34(6):1262–1269) showed it for tiny
     golden angles.
   - `tc05_w10.py` recomputes the best achievable M under a step limit with a window floor of ⌈180/s⌉+1, for
     N = 100…2000 in steps of 3:

     | Step limit | Median best M, w ≥ 3 | Median best M, with floor | Median best M, w ≥ 20 |
     |---|---|---|---|
     | ≤ 15° | 3.57 | 2.21 (w ≥ 13) | 2.12 |
     | ≤ 20° | 2.84 | 2.17 (w ≥ 10) | 2.10 |
     | ≤ 30° | 2.21 | 2.12 (w ≥ 7) | 2.08 |

   - The "Pareto cost" of small steps is mostly a small-window artefact. The sentence "an eddy-current limit of
     s ≤ 30° forces A\* ≥ 5 and allows M up to 2.89" is true but misleading. Worst cases do persist for some N (max 4.26
     at ≤ 15° even with the floor).
5. **MINOR.** Observation 2 says tiny golden "large first quotient only affects w < 3". For ψ4 = [0; 4, 1, …] it affects
   w ≤ 4, and the values simply stay below 1.893. Reword.

## 3. H1 (h1_summary.json, h1_extras.json, zaremba_orderings.tsv, h1_enumerate.py)

**Checked.** Enumeration correctness (above); the H1b criteria; H1c fairness against Stemmer US 10,067,212 B2; whether M
is the right figure of merit.

**Ran.**

- `h1c_check.py`: patent variant 2 (Δk = prime nearest N/γ, coprime to N), variant 1 restricted to prime N, the best of
  the two, and a local search over the ~8 integers nearest N/φ.
- The Google Patents text of US 10,067,212 B2: claim 2 takes Δk "closest to the quotient of" N and γ. Embodiment 1 uses
  N = 409 and Δk = 253. Embodiment 2 uses N = 402 and the prime nearest N/γ (251). The patent concedes window uniformity
  is "not proven with mathematical rigor".

**Found.**

- **H1a: OK.** This is a check, not a new result (Zaremba's conjecture is verified far beyond 2000).
- **H1b: OK with MINOR wording issues.**
  - (i) passes, but f(A) does rise slightly with N in every class (upper − lower half = +0.001…+0.024), consistent with
    approach to the bound. Say "bounded (Prop 3)", not "does not grow".
  - (iii) passes only because the pre-registered threshold was 0.5. f(5) is 39 % above f(1), which is not "small". The
    practically relevant number is the per-N optimum (median M 2.076, max 2.407), and it should be reported as the
    headline.
- **H1c: OK literally, and robust to the patent prescription.** Fraction of N with ΔM ≥ 0.2:

  | Comparator | Fraction | Median ΔM |
  |---|---|---|
  | Prime N, round(N/φ) (study's own number) | 75.9 % | 0.57 |
  | Δk = prime nearest N/φ | 86.9 % | 0.98 |
  | Best of the two patent variants | 74.4 % | — |
  | Best of ~8 integers nearest N/φ | 52.7 % | 0.23 |

  The last row shows that half the advantage comes from searching rather than rounding, not from continued fractions.
- **MAJOR.** ΔM ≥ 0.2 is not image-material in this study's own data.
  - In H3 (§5), the nearest-golden ordering has pooled median NRMSE/GA of 1.016, against 1.018 for Zaremba (cells with
    w < N), and Zaremba is worse than p_g in 44 % of cells.
  - p_g is clearly worse only where its M is very large (N = 200: M 4.86; N = 512: M 7.11). There its median ratio is
    1.40 and 1.24, with maxima of 2.20 and 2.57.
  - Restate H1c as "rounding N/φ occasionally produces a badly approximable-failing tail (M ≫ 3) that does hurt images;
    moderate ΔM (0.2–0.5) has no detectable image cost".
- **"Is M the right figure of merit?" (MAJOR, partly).**
  1. Across all 232 multipliers at N = 233 on real data (§4), M ranks mean NRMSE well: Spearman 0.94, and 0.84 within
     A\* ≤ 5. So M is a reasonable coarse metric.
  2. Its floor w ≥ 3 over-penalises orderings whose large quotient is the first one. p = 209 (cf [0; 1, 8, 1, 2, 2, 3],
     A\* = 8, M = 2.94) has M over w ≥ 10 of 2.11, and ranks 2nd of 232 in NRMSE (+1.8 % vs Fibonacci, identical to
     Fibonacci's own mirror). p = 22 (A\* = 9, M = 3.17) ranks 7th. M with w ≥ 10 ranks slightly better overall
     (Spearman 0.968).
  3. A worst-over-w figure does not guarantee per-window parity with the golden angle (H3).
  4. `zaremba_orderings.tsv` shows `best_any_eq_Zaremba_fraction = 1.0`: p_Z is simply argmin M over all p. The A\* ≤ 5
     constraint never binds, and the continued fraction is used only for the guarantee, not for the choice.

## 4. H2 real data (h2_summary.json, h2_window_metrics.tsv, h2_realdata.py, recon.py, prep.py)

**Checked.**

- That the reported numbers reproduce from the TSV.
- Reconstruction: the full-N reference recomputed with `grid_recon` equals `tables/ref_full233_rss.npy` bit-for-bit.
- Confounds: transient, window set, mirror pairs, random baseline, statistics, leakage, DCF/mask/delay model.

**Ran.**

- `h2_check.py`: normgap and NRMSE ratios per ordering and w; mirror Wilcoxon; within-w ρ for random-only and
  multiplicative-only subsets.
- `allp233.py`: a new experiment at N = 233 with the identical pipeline and mask. It covers **all 232 multipliers**, prefix
  windows w ∈ {10, 13, 20, 21, 34, 40, 55, 75}, and windows starting at s = 1 (excluding the transient line 0) for the
  pre-registered deterministic orderings.
- `allp_an.py` and `m10.py`.

**Found.**

1. **MAJOR. The Wilcoxon tests do not measure an A\* effect.**
   - They pair 14 *nested* prefixes of one ordering, which are not independent replicates.
   - The mirror ordering p_Z = N − F(k−1) has exactly the Fibonacci gap structure, yet it is worse than Fibonacci at
     **every** w for N = 233, 377, 987 and 1597:

     | N | Min ratio | Median ratio | Max ratio |
     |---|---|---|---|
     | 233 | 1.005 | 1.016 | 1.046 |
     | 377 | 1.015 | 1.026 | 1.042 |
     | 987 | 1.016 | 1.027 | 1.045 |
     | 1597 | 1.004 | 1.028 | 1.054 |

   - The exact Wilcoxon p = 1.2·10⁻⁴, as "significant" as the A\* = 5 comparison.
   - The "replication" across N is pseudo-replication: same phantom, same session, and Fibonacci prefixes that are nearly
     the same angle sets at every N.
2. **MAJOR. One ordering per A\* class, "smallest p", confounds A\* with step size and position in the continued
   fraction.** Smallest-p orderings put their big quotient first (e.g. 34/233 = [0; 6, 1, 5, 1, 4]).

   The all-p experiment is the fair test and **supports the aggregate trend**. Mean NRMSE ratio vs p = 144 by A\* class
   (median [min, max]):

   | A\* | n | Median | Min | Max |
   |---|---|---|---|---|
   | 3 | 8 | +3.5 % | +2.1 % | +4.0 % |
   | 4 | 20 | +6.0 % | +1.9 % | +8.5 % |
   | 5 | 28 | +7.4 % | +2.4 % | +11.1 % |
   | 7 | 18 | +12.3 % | — | — |
   | 10 | 12 | +20.4 % | — | — |

   - Spearman with A\* is 0.91 over all p, but only 0.60 within A\* ≤ 5.
   - Within-class spread is large: the A\* = 8 orderings range from +1.8 % to +22 %.
   - The claim should be restated as "aggregate association across all multipliers; weak among good (A\* ≤ 5)
     orderings".
3. **MAJOR. "Within-w ρ ≈ 0.83–0.88" is inflated by the 20 random permutations** (20 of 25 primary orderings).
   - Among random permutations only: median within-w ρ 0.75–0.77.
   - Among the 6–7 deterministic multiplicative orderings only: median 0.50–0.70, negative at some w.
   - Over all 232 multipliers: 0.82. Among A\* ≤ 5: 0.52 [0.35, 0.73]. Among M ≤ 2.5: 0.46.
   - The holdout E1 (0.905) inherits the same inflation.
4. **MAJOR. The window set favours the Fibonacci ordering.** Seven of the 14 windows are Fibonacci numbers, where
   p = F(k−1) is exactly two-gap (normgap 1.17).

   Median ratio vs Fibonacci, Fibonacci windows / non-Fibonacci windows:

   | N | A\*2 | A\*3 | A\*4 |
   |---|---|---|---|
   | 377 | 1.050 / 0.995 | 1.058 / 1.005 | — |
   | 1597 | 1.059 / 1.019 | 1.030 / 1.012 | 1.078 / 1.028 |

   The multi-start average (pre-registered sensitivity) shrinks most excesses too, to 1.011–1.056 for A\* ≤ 4.
5. **MAJOR (H2b design). The mirror noise floor is about the size of the margin.**
   - Over all 116 mirror pairs at N = 233, |NRMSE(p)/NRMSE(N−p) − 1| has median 0.9 %, 90th percentile 2.7 %, max 6.9 %.
   - A 5 % margin therefore cannot separate orderings at the level H2b asks.
   - p = 144 happens to be the **best of all 232 multipliers** (its mirror ranks 3rd), so ratios vs "Fibonacci" are
     relative to a favourably drawn reference. That inflates every excess by about 1 %.
6. **OK. Transient spoke.** Excluding line 0 (s = 1 windows) changes NRMSE by about 1 % and leaves the ordering
   comparisons intact.

   | Ordering | Ratio vs Fibonacci, s = 1 | Ratio vs Fibonacci, s = 0 |
   |---|---|---|
   | p = 64 | 1.040 | 1.033 |
   | p = 40 | 1.076 | 1.091 |
   | p = 34 | 1.119 | 1.135 |
   | p = 55 | 1.032 | — |
   | p = 89 | 1.018 | — |

7. **OK.** Reference leakage: every window of size w shares exactly w spokes with the full-N reference, so it is the same
   for all orderings at a given w. The delay model (fitted on all spokes) and the DCF and mask are applied identically
   to all orderings. These are not biases between orderings.
8. **Random permutations** are a fair but trivially beaten baseline. The informative baseline is "a random coprime
   multiplier", which the all-p experiment provides. Fibonacci is 1st of 232. The acquired doubled-angle p = 55
   (A\* = 4) is 6th (+2.1 %), within the mirror floor's 90th percentile. So "RAGA's acquired order is worse" is not
   supported in image terms (MINOR).
9. **MINOR. Holdout N = 89 (E1/E2 "confirmed").** It is the same phantom and session, so it is not independent. E2 tests
   one ordering per class, and a strictly increasing order of 3 values has chance 1/6 under exchangeability.

H2a fails, H2b fails, and H2c holds for N ≥ 55: **reproduced exactly**.

## 5. H3 simulation (h3_summary.json, written 19:37:24Z; h3_sim.py; amendments A1–A4)

**Checked.**

- Forward model: ESPIRiT on Cartesian FFT of the gridded coil images, x = ΣS\*X/Σ|S|², simulated coils S·x,
  `nufft2d2` along each trajectory.
- Noise scaling σ_sim = σ_real/|α|, common random numbers, the TOST formula (p1 and p2 correct), intersection–union over
  w, Holm, the reference scale c, amendment timing.

**Ran.**

- `h3_an.py`: recomputed the pre-registered analysis from `h3_sim_metrics.tsv` before the official summary appeared. The
  results are identical to `h3_summary.json`.
- Sensitivity analyses: w = N excluded, one-sided non-inferiority, noise variance, normgap versus NRMSE.
- `cgrid.py`: an independent check of c on smooth discs.

**Found.**

1. **The H3 result is negative and robust.**
   - TOST Holm p = 1.0 at all 8 N.
   - At w = N, Zaremba is better than GA (ratio 0.80–0.955), because the full Zaremba set is the uniform grid. A
     two-sided equivalence test was therefore bound to fail at w = N (design flaw, MINOR). It should have been
     non-inferiority, or excluded w = N.
   - With w = N excluded, equivalence holds only at N = 64. One-sided non-inferiority (Zaremba ≤ GA + 5 %) also holds
     only at N = 64, with max p = 0.94 at N = 100 and 1.0 elsewhere.
   - Over 108 (N, w < N) cells:
     - 14 have Zaremba/GA > 1.05; the maximum, 1.126, is at N = 512, w = 89. Only 1 cell is < 0.95.
     - Per-N median Zaremba/GA is 0.996–1.031.
     - Per-N medians at w < N: RAGA on the nearest Fibonacci grid 0.996–1.000; tiny golden ψ2 1.007–1.011 and ψ7
       1.008–1.015.
   - The worst Zaremba cells sit mostly at Fibonacci windows (13, 55, 89), where GA is two-gap (normgap 1.171 against
     1.39–1.78 for Zaremba).
   - The per-window normgap difference predicts log(NRMSE ratio) only moderately: ρ = 0.52 for all non-sequential
     orderings, 0.37 for Zaremba alone.
2. **MINOR (interpretation). Noise is irrelevant to the decision.**
   - The NRMSE coefficient of variation across 20 draws has median 0.2 % (max 0.6 %), and the paired-difference SD is
     about 5 % of the margin.
   - GA NRMSE at w = 100 is 0.0849 for every N. So the TOST is effectively a deterministic comparison on one object, with
     one set of coil maps.
   - The p-values express noise-only uncertainty, not object or coil variability. Common random numbers are implemented
     correctly but do not matter here.
3. **MINOR (reproducibility). The scale constant c = 332.19 (A1)** has no calibration code in `code/` and is not rebuilt
   by `run_all.py`.
   - My check, with the same pipeline and smooth discs on 403, 805 and 1611 uniform lines, gives c = 329.6 for R = 60 px
     and 333.8 for R = 90 px. So c depends on the object by about ±0.6 % (the 332.19 is plausible).
   - A common scale error adds an ordering-independent floor that matters most at large w, where GA NRMSE is 0.019 at
     N = 512, w = N. It slightly favours a finding of equivalence, and it cannot explain the failure.
   - The `h3_sim.py` comment cites "amendment A2" for c; it is A1.
4. **MAJOR (process). Amendment and log timestamps are future-dated.**
   - `prereg.md` was last modified at **19:11:18Z**, yet amendment A4 is labelled **19:30Z**.
   - `research_log.md` was last modified at **19:09:03Z**, yet its last entry is labelled **19:15Z**.
   - The system clock is consistent: `date -u` read 19:18:44Z at the start of this review.
   - The *substance* is fine. All four amendments were written before any H3 output existed: `h3_sim_metrics.tsv` at
     19:36:39Z, `h3_summary.json` at 19:37:24Z. The frozen prereg hash reproduces
     (`head -n 131 prereg.md | sha256sum` = 7adecc12…6af2).
   - But the audit trail states times that had not yet occurred. Correct the labels to the real write times, with an
     append-only note.
5. **Other.**
   - A4 (single precision, eps 1e-5) triggers finufft warnings ("ns reducing from 9 to 8"). The authors' ΔNRMSE check
     (≤ 4.2·10⁻⁶) shows this is harmless.
   - The noise ×2 sensitivity (A3) and the H3 holdout (N = 300, 500) were still running or not yet run at 19:40Z.
     `holdout_results.json` contains only E1/E2 (H2).

## 6. Exploratory (h4_3d.json, h5_h6_summary.json, tc08_alias_radius.json, h1_extras.json)

- **H6: OK, verified independently** (`h6_check.py`) on `ResPhantom_CV_nav_GRPE_itl_ismrmrd.h5`.
  - 128 PE-plane lines, each a **full diameter**: positions along the line run from −0.49 to +0.49, perpendicular
    deviation ≤ 4·10⁻⁸.
  - The lines are acquired one after another (e2 constant over consecutive acquisitions).
  - Successive line angles differ by **137.508° mod 180°** (all increments).
  - 137.508/180 = 0.7639 = 1 − 1/φ³, the mirror of the doubled-golden class, A\* = 4. The claim is correct.
- **H5: MAJOR (interpretation). The test cannot detect what it targets.**
  - In `h5_ptb_bins.tsv` the artefact metric (background SD / object mean) **increases** with bin size, from 0.231 at
    b = 8 to 0.284 at b = 60. An undersampling-streak metric should fall with more spokes.
  - The metric is dominated by something else, most likely T1-recovery inconsistency within bins in this IR acquisition.
  - The Fibonacci residual (+0.0066 log) is therefore uninformative. Record H5 as "inconclusive (metric invalid)", not
    "killed / no artefact advantage".
- **H4: OK as exploratory.** The rank-1 lattice is worse than golden means in worst covering (3.61 vs 2.87 at N = 1000),
  as the ledger says. Translation equivalence on the torus does not transfer to the sphere (covering CV 1–6 %).
- **TC09: MINOR.** The prediction was "M_slide ≥ 3". Observed 2.977 (N = 256) and 2.988 (N = 512), so the stated
  prediction failed; the ledger nevertheless scores it "supported". Score it as "direction supported, threshold missed".
- **TC08 (L09): OK.** The onset law is correctly marked failed. ρ(SPR, G) = 0.97 against ρ(SPR, w) = −0.89 is partly
  because G ∝ 1/w across windows; a partial correlation would be needed to claim G beyond w.

## 7. Novelty

**Searches run:**

- "radial MRI spoke ordering continued fraction angle increment arbitrary number of spokes" (extended)
- "Zaremba conjecture MRI k-space sampling"
- "three gap theorem" / "three distance theorem" radial MRI golden angle
- "good lattice points" / "rank-1 lattice" radial k-space ordering
- "continued fraction" golden angle radial MRI "partial quotients"
- RAGA generalisation to non-Fibonacci N (extended)
- equidistant / coprime increment searches for any temporal window (extended)
- CT projection-access orders (Köhler; golden section)
- dispersion of Kronecker sequences and bounded partial quotients
- de Bruijn–Erdős "sequences of points on a circle"
- the patents below.

**Nothing found** selects the multiplier p for arbitrary N by the continued fraction of p/N (bounded partial quotients or
Zaremba) with a worst-window coverage guarantee for radial MRI. The narrow claim survives. Closest work, including items
not in research_log.md:

- **RAGA** (Scholand et al., MRM 2024/25, doi:10.1002/mrm.30247;
  [PMC12034029](https://pmc.ncbi.nlm.nih.gov/articles/PMC12034029/)). Generalised-Fibonacci N only, with a gcd condition.
  The visible text has no continued fractions and no non-Fibonacci N.
- **Stemmer, US 10,067,212 B2** ([Google Patents](https://patents.google.com/patent/US10067212B2/en)). Δk nearest N/γ, or
  the prime nearest N/γ, with N or Δk prime. Window uniformity is explicitly "not proven with mathematical rigor".
- **Koktzoglou et al., US 10,120,048 B2** ([Google Patents](https://patents.google.com/patent/US10120048)). Multipliers m
  are found "by performing numerical simulations over a range of integer and fractional values of m" on a 180°/N base
  increment. This is closest to the study's *practical* procedure (p_Z = argmin M by search) and should be cited as such.
- **SILVER**: Schauman, Okell, Chiew ([bioRxiv 2020.06.25.171017](https://www.biorxiv.org/content/10.1101/2020.06.25.171017.full.pdf)),
  and the Oxford patent **US 11,802,926 B2** ([Google Patents](https://patents.google.com/patent/US11802926B2/en), priority
  2020-11-12). It optimises the increment for a set of window sizes, with no grid and no continued fractions.
- **Köhler 2004** (IEEE NSS, "A projection access scheme for iterative reconstruction based on the golden section") and
  Philips **US 7,206,441** (golden-section projection order; notes the error to an equidistant set is smallest when N is a
  Fibonacci number). **Mueller, Yagel & Cornhill 1997** (IEEE TMI 16(2):223–230, Weighted-Distance Scheme): projection
  ordering for arbitrary N equidistant views that optimises angular spread over recent windows. This is CT prior art for
  "good orderings of a fixed equidistant set".
- **GE stationary-CT patents** (US 7,835,486; US 7,706,499; US 7,616,731; dates UNVERIFIED). Their "Golden Ratio Firing"
  uses equally spaced sources, a Fibonacci number of positions, and advances by the previous Fibonacci number. This is a
  RAGA-like multiplicative ordering on an equidistant grid in CT, predating RAGA. Seen in USPTO search snippets only;
  verify before citing.
- **Wundrak et al. 2015**, IEEE TMI 34(6):1262–1269 (tiny golden angles): same efficiency "if at least a minimum number
  of radial profiles is used". This is the known form of the head-quotient effect in §2.4 and §3. Also **Fyrdahl et al.
  2021**, MAGMA 34:109–118, doi:10.1007/s10334-020-00859-z: continued-fraction view of tiny golden ratios.
- **Mathematics.**
  - **Goda 2024**, "One-dimensional quasi-uniform Kronecker sequences" ([arXiv:2404.16352](https://arxiv.org/abs/2404.16352)):
    {nα} is quasi-uniform iff α is badly approximable. This is the qualitative irrational analogue of Prop 3 and
    Corollary 1; it builds on Halton 1965.
  - **de Bruijn & Erdős 1949**, Proc. KNAW 51:46–49 ([PDF](https://users.renyi.hu/~p_erdos/1949-13.pdf)): any sequence
    has limsup n·(max gap) ≥ 1/ln 2. This is the natural lower benchmark for prefix M; cite it next to M.
  - **van Ravenstein 1989**, Fibonacci Quarterly 27(1) ([PDF](https://www.mathstat.dal.ca/FQ/Scanned/27-1/vanravenstein.pdf)):
    optimal spacing of points on a circle, golden-section gap structure.

**Assessment.** What is new is (a) the explicit, near-sharp finite-N bound M < ⌊(A+4)²/4⌋/(A+2) for rational rotations,
and (b) the A\*/M lens on RAGA-type grids, including the observation that the RAGA phantom data are the doubled-golden
class as lines. The qualitative "bounded partial quotients ⇔ bounded normalised gaps" is classical. Choosing p by search
over integer multipliers on an N-grid is anticipated by Koktzoglou's simulation search. And the image-level benefit over
simpler choices (nearest Fibonacci grid, nearest-golden rounding) was **not** demonstrated (H3).

## Recommended restatements (summary)

1. **theory.md.**
   - Replace the bound with ⌊(A+4)²/4⌋/(A+2).
   - Withdraw Conjecture 1 for odd A, or restate it with the tighter bound.
   - Fix Corollary 1 to 80/28.
   - Cite or prove Prop 2.
   - Qualify Prop 6 and §5: the cost applies to windows shorter than ~180°/s.
2. **H1c.** "ΔM ≥ 0.2 for 74–87 % of N under any patent variant; image impact detectable only when M(p_g) ≫ 3."
3. **H2.**
   - Drop the Wilcoxon p-values as evidence for A\*, and report the mirror floor (median 0.9 %, max 6.9 %).
   - Report the all-multiplier association (ρ 0.91–0.94 overall, 0.60–0.84 within A\* ≤ 5) in place of one ordering per
     class.
   - Separate Fibonacci and non-Fibonacci windows.
4. **H3.** "Not equivalent; Zaremba better at w = N, up to 12.6 % worse at some w < N (median +1.8 %); RAGA on the nearest
   Fibonacci grid is equivalent to GA." The headline "RAGA-like guarantees for any N" should be limited to the gap metric.
5. **H5.** "Inconclusive (metric increases with bin size)".
6. **Process.**
   - Correct the future-dated timestamps (A4 19:30Z → ≤ 19:11Z; log entry 19:15Z → ≤ 19:09Z).
   - Add the c-calibration script to `run_all.py`.
   - Fix the figure bound and the TC09 scoring.
