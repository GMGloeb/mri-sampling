# Pre-registration — project #1 (Zaremba orderings for radial MRI) — frozen 2026-11-30 (timestamp and SHA-256 in research_log.md)

Record this file's SHA-256 in `results/research_log.md` when it is frozen. Do not edit sections 1–10 afterwards; append
amendments instead.

**Exposure before freezing (disclosed).** Pilot (owner, 28 Nov): M at N = 200, 233, 256, 360. This agent before freezing:
re-ran the pilot values (identical), one spot value M(13, 97) = 2.722 (A\* = 6) while testing code, PC2 SPR of the
Fibonacci ordering p = F(k−1) on prefix windows (no other ordering's SPR, no NRMSE/SSIM of any window), full-N
reconstructions for N ≠ 89. No H2/H3 outcome metric has been computed for any ordering other than via PC2 SPR.

## 1. Hypotheses

Framework (protocol §2): N evenly spaced lines (full spokes) on [0, π), line index x_n = n·p mod N, gcd(p, N) = 1.
A\*(p, N) = min(A(p/N), A((N−p)/N)), A = largest partial quotient after the leading 0, final quotient 2 written 1,1.
M(p, N) = max_{3 ≤ w ≤ N} w·G(w)/N, G(w) = largest cyclic gap (grid units) among x_0…x_{w−1}.

- **H1a (check):** for every N ∈ [20, 2000] some p has A\* ≤ 5.
- **H1b:** f(A) = max{M(p, N) : 20 ≤ N ≤ 2000, A\*(p,N) = A}. Predictions: (i) f(A) does not grow with N, for A = 1…10;
  (ii) f increases with A; (iii) f(5) − f(1) is small relative to f(1). Directional expectation from TC01:
  f(A) ≈ A/4 + 1 for large A, f(1) ≈ 2, f(5) ≈ 2.6–2.8.
- **H1c (pre-registered secondary, TC10):** the nearest-golden multiplier p_g(N) (integer nearest N/φ that is coprime to N;
  ties → smaller) is worse than the Zaremba ordering p_Z(N) by ΔM ≥ 0.2 for at least 20 % of N in [20, 2000].
- **H2 (real phantom data):** (a) Spearman ρ between the prefix normalised max gap w·G(w)/N and window NRMSE, across all
  (ordering, w) pairs of the primary set at N = 233, is ≥ 0.6; (b) every primary ordering with A\* ≤ 3 other than the
  Fibonacci one stays within 5 % NRMSE of the Fibonacci ordering (ratio ≤ 1.05) at every w ≥ 13; (c) the sequential
  ordering has the highest NRMSE of all orderings at every w < N. Repeated for each available N except the holdout.
- **H3 (simulation):** for N ∈ {64, 100, 128, 200, 256, 360, 400, 512}, the Zaremba ordering p_Z(N) is equivalent to the
  irrational golden angle (111.25° = π/φ steps) in NRMSE within ±5 % at every window length tested (TOST).

## 2. Data and inclusion/exclusion

- RAGA resolution sets (zenodo 12728657): N = 21, 55, 233, 377, 987, 1597 (512 × N × 18). N = 89 is the H2 holdout.
  Counts verified in P0 (`data_audit.md`). Columns are stored in grid order with direction 2πj/N; line m ↔ column
  m·(N+1)/2 mod N (data_audit §5). All columns used; no exclusions.
- H1/H1c: all N from 20 to 2000 and **every** p ≤ N/2 coprime to N (exhaustive; a superset of the protocol's minimum
  sampling; p and N−p give mirror-identical gaps, so p ≤ N/2 covers all classes). Expected pair count: Σ φ(N)/2.
- H3 ground truth: `data_res_S0233` only.

## 3. Labels and outcome metrics

- Per (p, N): A\*, M, mean over w ∈ [3, N] of w·G(w)/N, worst (max over w ≥ 3) of G(w)/g(w) (largest/smallest gap),
  successive step min(p, N−p)·180°/N.
- p_Z(N) (Zaremba ordering) = argmin M over p with A\* ≤ 5; ties → smaller mean-over-w, then smaller p.
- Images: magnitude, 256 × 256 (2× readout oversampling removed). Mask: reference > 0.3 × 99th percentile of the
  reference, largest connected component, holes filled.
- NRMSE = ‖x − x_ref‖₂ / ‖x_ref‖₂ inside the mask, no intensity rescaling (primary).
- SSIM: `skimage.metrics.structural_similarity` defaults (7 × 7 uniform window), data_range = reference range inside the
  mask; mean of the SSIM map inside the mask.
- SPR: max |PSF| outside a disc of radius 3 px around the centre, over the whole 256² FOV, divided by the peak; PSF =
  adjoint NUFFT of the DCF weights along the window's trajectory alone.

## 4. Fixed parameters

- Readout r = i − 256 + δ(θ); δ(θ) from the per-dataset echo-centroid model a + b cos2θ + c sin2θ (data_audit §5);
  simulation (H3) uses δ = 0.
- DCF: max(|r|, 0.25) × angular Voronoi weight of the line (period π); NUFFT finufft, eps 1e-7; RSS coil combination.
- Windows W = {5, 8, 13, 21, 34, 55, 89} ∪ {10, 20, 30, 40, 60, 75, 100}, restricted to w < N (H2); for H3 W ∩ [1, N]
  plus w = N. Primary windows are prefixes (s = 0).
- H2 primary ordering set per N: p = F(k−1) (Fibonacci, A\* = 1); the smallest p ≤ N/2 with A\* = A for each A ∈ {2, 3, 4, 5}
  that exists (at N = 233: A\* = 2 is empty; p = 64 (3), 40 (4), 34 (5)); p = 1 (sequential); 20 random permutations
  (rng = numpy default_rng([20261128, N])). Secondary orderings (reported, not in the primary statistics): acquired
  doubled-angle lines p = 2F(k−1) mod N; p_Z(N); p_g(N).
- H3 orderings per N: Zaremba p_Z(N) on the N-grid; golden angle n·π/φ mod π; tiny golden angles ψ2 = π/(φ+1) and
  ψ7 = π/(φ+6) (Wundrak et al.; definition ψ_N = π/(τ+N−1) read from Scholand et al. 2024 Eq. 3); RAGA on the nearest
  Fibonacci grid N' ≠ N (nearest Fibonacci number; ties → larger) with p' = F(k−1), sequence taken for N spokes (wrapping
  if N > N'); sequential n·π/N; secondary: p_g(N).
- H3 forward model: coil maps by ESPIRiT (sigpy `EspiritCalib`, calib width 24, thresh 0.02, crop 0.95) from the Cartesian
  FFT of the full-233 gridded coil images; ground truth x = Σ S_c\* X_c / Σ |S_c|² restricted to the ESPIRiT support;
  simulated coil images S_c·x; NUFFT forward along each trajectory (512 samples per spoke).
- H3 noise: σ from the raw S0233 k-space samples at |r| ≥ 240 (outer 16 samples each end), robust (1.4826 × MAD of real
  and imaginary parts pooled); converted to simulation units by the least-squares scale between real and simulated
  k-space on the full-233 trajectory. 20 draws per (N, w, ordering) with common random numbers across orderings:
  rng = default_rng([20261128, N, draw]); noise generated per acquisition index n so every ordering's n-th spoke gets the
  same noise array.
- H3 reference image: RSS of the noise-free ground-truth coil images; mask as in §3 from that reference.

## 5. Models and comparisons

- H2: one gridding reconstruction per (N, ordering, w); reference = full-N reconstruction of the same pipeline.
- Pre-specified paired comparisons vs the Fibonacci ordering per N: each other deterministic primary ordering and the
  median over the 20 random permutations (per w).
- H3: Zaremba vs golden angle (primary); other orderings descriptive.

## 6. Splits, seeds and holdout

- H1 exact; no holdout. H2 holdout N = 89; H3 holdout N = 300, 500 (`holdout.json`). Seeds as in §4.
- Holdout use: only in P4, once, to confirm an exploratory refinement; outcome recorded either way.

## 7. Statistical tests, multiplicity correction and success criteria

- H1a: success if all 1981 N have p with A\* ≤ 5.
- H1b: (i) supported if, for every A = 1…10 with members in both halves, max M over N ∈ [1001, 2000] ≤ max M over
  N ∈ [20, 1000] + 0.05; (ii) supported if f(A+1) > f(A) for at least 8 of the 9 pairs A = 1…9 and f(10) > f(1);
  (iii) supported if (f(5) − f(1))/f(1) ≤ 0.5. Reported with and without N ∈ {200, 233, 256, 360}; the attaining (N, p)
  reported for each f(A).
- H1c: supported if ≥ 20 % of N have M(p_g) − M(p_Z) ≥ 0.2.
- H2a: Spearman ρ with 95 % bootstrap CI (2000 resamples of pairs, seed 20261128); supported if point estimate ≥ 0.6.
  Secondary: ρ within each w (median over w).
- H2b: deterministic check of ratios; supported if all ratios ≤ 1.05.
- H2c: deterministic; supported if p = 1 has the strictly highest NRMSE at every w.
- Paired Wilcoxon signed-rank tests across w (vs Fibonacci), Holm-corrected within each N across the pre-specified
  comparisons; effect = median NRMSE ratio with bootstrap CI.
- H3: per (N, w) paired TOST on d_i = NRMSE_Z,i − NRMSE_GA,i over the 20 draws, margin ±0.05 × mean NRMSE_GA, α = 0.05;
  per-N p-value = max over w (intersection–union); Holm across the 8 N. Supported if equivalence holds at all 8 N.
  Mean ± SD reported for every ordering.

## 8. Sensitivity analyses

- H2: window starts s ∈ {0, ⌊N/4⌋, ⌊N/2⌋, ⌊3N/4⌋} averaged; NRMSE after least-squares intensity scaling; SPR exclusion
  radii 2 and 4 px; SSIM as an alternative outcome for H2a.
- H3: noise σ × 2.
- H1: results with and without the four piloted N.
- Secondary reconstruction (CG-SENSE, no regularisation, 30 iterations) for N = 233 if time permits; reported as
  sensitivity only.

## 9. What counts as a null or negative result

- H1b negative if any of (i)–(iii) fails. H1c negative if < 20 % (and reported as "not material" if < 5 %).
- H2a negative if ρ < 0.6; H2b negative if any ratio > 1.05; H2c negative if any w has another ordering at or above p = 1.
- H3 negative if TOST fails at any of the 8 N after Holm; the size and sign of the difference are reported either way.

## 10. Deviation policy

Any change after freezing goes in the amendments table with the reason and whether outcome data had been seen. Failed
runs are reported, not rerun silently. If a pre-specified ordering does not exist for some N (e.g. no p with A\* = 2), it
is omitted and the omission is reported.

## Amendments (append-only)

| Date (UTC) | Change | Reason | Made before or after seeing outcome data? |
|---|---|---|---|
| 2026-11-30T19:00Z | A1. H3 tiny-golden and other descriptive orderings unchanged. Clarification of §4 "H3 reference image": the gridding pipeline has a fixed overall scale (recon ≈ c·image). The reference is c·RSS(noise-free coil images) with c = 332.19, calibrated once by gridding a smooth test disc sampled on a dense uniform 805-line trajectory (theory: 4·256²/(π·256) ≈ 325.9). Ordering-independent. | Without c the unscaled NRMSE would be dominated by a constant scale mismatch. | Before any H3 outcome data. H2 outcomes for N = 233 and 21 had been seen (H3 uses a different reference). |
| 2026-11-30T19:00Z | A2. Noise ×2 sensitivity uses the same 20 draws (not fewer). | Cost turned out acceptable. | Before any H3 outcome data. |
| 2026-11-30T19:10Z | A3. Noise ×2 sensitivity (§8) uses 5 noise draws per condition instead of 20 (supersedes A2). | Runtime: the 20-draw primary run takes ~1 h on 2 cores. | Before any H3 outcome data. |
| 2026-11-30T19:30Z | A4. H3 reconstructions use finufft single precision with eps 1e-5 and upsampfac 1.25 (prereg §4 said eps 1e-7). Check at N = 200 (Zaremba ordering, w = 13/100/200, one draw): |ΔNRMSE| ≤ 4.2e-6. | Runtime (~2–3 h otherwise on 2 shared cores). | Before any H3 outcome data (first H3 run killed before writing results). |
| 2026-11-30T19:45:14Z | A5. Timestamp correction (append-only; rows above unchanged). The times in A1–A4 were typed as estimates, not read from a clock, and are later than the actual write times. Actual (from the shell history / file mtimes): A1 and A2 ≈ 18:53Z; A3 ≈ 19:07Z; A4 19:11Z (file mtime 19:11:18Z). The order relative to outcomes is unaffected: the first H3 output (`h3_sim_metrics.tsv`) was written at 19:36:39Z. | Error found by the red-team review. | n/a |
