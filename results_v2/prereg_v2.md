# Pre-registration v2 — project #1 (follow-up round) — frozen (timestamp and SHA-256 in results_v2/research_log_v2.md)

Context: v1 (`../results/`) found the gap-metric theory positive and the image-level comparisons negative. This round
tests three new families of hypotheses suggested by v1, on spoke counts and an object that v1 never used. v1 results
are not re-labelled; v1 and v2 are reported together.

**What was already seen.** v1 used the RAGA phantom (all 7 grids, incl. holdout N = 89) and simulations at
N ∈ {64, 100, 128, 200, 256, 300, 360, 400, 500, 512} with the RAGA-phantom ground truth (object O1). The v1 post-hoc
analysis computed gridding NRMSE for all 232 multipliers at N = 233. Nothing in v2 below has been computed.

## 1. Hypotheses

**V2-A (window-targeted grid orderings).** When the reconstruction window sizes are known in advance and are not
Fibonacci numbers, a multiplicative ordering on the N-grid chosen for those windows beats the golden angle there.
- A1: at the target windows, grid-targeted NRMSE ≤ 0.95 × golden-angle NRMSE in ≥ 80 % of (N, target set, target w)
  cells (object O2, gridding reconstruction).
- A2: grid-targeted NRMSE ≤ 1.02 × the continuous "SILVER-style" increment optimised for the same targets in ≥ 80 % of
  those cells (the grid restriction costs little).
- A3 (cost elsewhere): the median over off-target cells of grid-targeted / golden-angle NRMSE ≤ 1.10.

**V2-B (computation).** On an equidistant grid, per-frame Toeplitz kernels for sliding-window reconstruction can be
assembled from N precomputed per-line kernels, instead of one NUFFT per frame as an irrational ordering requires.
- B1: building all T = N sliding-frame kernels (stride 1) is ≥ 3× faster with grid assembly than with per-frame NUFFT
  of the golden-angle frames, for every (N, w) tested.
- B2: grid-assembled kernels equal directly computed kernels for the same frames to a relative error ≤ 1e-4.

**V2-C (iterative reconstruction, CG-SENSE).**
- C1 (real data, N = 233): across all 116 multipliers p ≤ N/2, Spearman ρ(M, mean CG-SENSE NRMSE ratio vs p = 144)
  ≥ 0.8.
- C2 (simulation, fresh N, both objects): Zaremba vs golden angle at non-Fibonacci windows w < N: mean NRMSE ratio ≤ 1.03
  for every (N, object) and every single-window ratio ≤ 1.08.
- C3 (simulation): at w = N, Zaremba NRMSE ≤ 0.97 × golden angle for every (N, object).

## 2. Data, objects, inclusion

- Fresh simulation spoke counts: N_test = {72, 150, 240, 320, 450} (none used in v1 image analyses).
- O1 = v1 ground truth (RAGA phantom, ESPIRiT maps, 18 coils; seen in v1). O2 = **new** digital object: modified
  Shepp–Logan (`skimage.data.shepp_logan_phantom`, resized to 256², 4 × 4 anti-aliased), smooth phase
  exp(i·0.6·(x/128)²+i·0.3·y/128), 8 synthetic coils (Gaussian magnitude σ = 110 px centred on a circle of radius
  150 px at 45° steps, linear phase), normalised so Σ_c|S_c|² = 1 where the object is non-zero.
- Real data (C1 only): `data_res_S0233`, coil-compressed to 8 virtual coils (SVD of all k-space samples).

## 3. Outcomes

- NRMSE inside an object mask (reference > 0.3 × P99, largest component, holes filled), magnitude images, no rescaling.
- Gridding reconstruction exactly as v1 (V2-A). CG-SENSE (V2-C): unweighted normal equations, known coil maps
  (simulation: true maps; real data: ESPIRiT from the full-233 compressed data, sigpy, calib 24, thresh 0.02,
  crop 0.95), x₀ = 0, 30 iterations, magnitude of the combined image. Real-data reference: full-233 CG-SENSE (30 it).
  Simulation reference: |ground truth|.
- V2-B: wall time (median of 3 repeats, single process, same machine) and max relative error (max |ΔK| / max |K|).

## 4. Fixed parameters

- Target sets T ∈ {{24}, {40}, {16, 48}}; off-target windows {10, 20, 30, 60, 100} ∩ [1, N), excluding target sizes.
- Grid-targeted p_T(N) = argmin over p coprime to N of max_{w∈T} w·G_p(w)/N; ties → smaller mean of w·G/N over
  3 ≤ w ≤ N, then smaller p.
- SILVER-style α_T = argmin over α on a 1e-5 grid of (0, 1) of max_{w∈T} w·G_α(w) (points nα mod 1, n < w); ties →
  smaller mean over 3 ≤ w ≤ 200. **Not the published SILVER objective** (its uniformity definition could not be re-read
  in this session; web access was exhausted), so it is labelled "SILVER-style (gap objective)".
- Golden angle π/φ; Zaremba p_Z(N) from `../results/tables/zaremba_orderings.tsv`.
- Noise: complex Gaussian, σ relative to max|k| equal to v1's ratio (σ_real / max|k_real| from S0233); 3 draws per
  condition (v1 showed noise CV ≈ 0.2 %); decisions use the draw mean. Seeds: default_rng([20261130, N, draw]).
- V2-B: image 128², kernel grid 256², readout 256 samples per spoke (2× oversampled), N ∈ {150, 320}, w ∈ {21, 55},
  T = N frames; finufft eps 1e-6, double precision.
- C1 windows {13, 34, 55}; C2/C3 windows {10, 20, 30, 40, 60, 100} ∩ [1, N) plus w = N; orderings Zaremba, golden
  angle, RAGA on the nearest Fibonacci grid (descriptive), 1 noise draw (noise level as above) for CG.

## 5. Statistics and success criteria

Deterministic comparisons on means (noise variance negligible per v1); criteria as in §1. No p-values. Each hypothesis
is reported supported / not supported; the fraction or ratio is reported either way.

## 6. Sensitivity

- V2-A on object O1 (secondary replication). V2-C C2/C3 by object separately.
- C1 within A\* ≤ 5.

## 7. What counts as negative

Any criterion in §1 not met. Partial results are reported as such.

## 8. Deviation policy

Amendments appended below with `date -u` time, reason, and whether outcomes had been seen.

## Amendments (append-only)

| Date (UTC) | Change | Reason | Before or after outcome data? |
|---|---|---|---|
| 2026-11-30T21:28:23Z | Post-hoc disclosure (no change to analyses): (i) SILVER-style α searched over (0, 0.5] (α and 1−α are mirror images with identical gaps); (ii) grid-targeted p searched over p ≤ N/2 (equivalent under the tie-break); (iii) V2-B stored kernels and prefix sums in complex64, not double; (iv) B2 checked on 5 frames per (N, w). | Found by the v2 red team. | After outcome data (disclosure only). |
