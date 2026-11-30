# Research log v2 — project #1 follow-up round

All times from `date -u`.

## 2026-11-30T20:40:53Z — v2 pre-registration frozen

- Owner chose (in chat, 2026-11-30 ≈ 20:38Z): run a pre-registered v2 round first (window-targeted orderings,
  Toeplitz/PSF computation, iterative reconstruction), then write the paper and push to the public repo
  GMGloeb/mri-sampling.
- `prereg_v2.md` frozen: SHA-256 **c83ee3a840d9af7d816ef3a5a5d890e4666c10c83e67ff3371dfbe0155742b18**; reproduce with `head -n 89 prereg_v2.md | sha256sum`.

## 2026-11-30T20:50:00Z — V2-A and V2-B results; C1 bug fix

- **V2-B** (`tables/v2b_toeplitz.json`): B2 supported (grid-assembled kernels match direct NUFFT kernels to ≤ 1.7e-6).
  B1 **not supported**: for T = N frames, grid assembly was 2.0–2.8× *slower* (speed-up 0.35–0.49) because computing N
  per-line kernels plus prefix sums costs more than N small per-frame NUFFTs.
- **V2-A** (`tables/v2a_summary.json`): on the new object O2, A1 **not supported** (grid-targeted ≤ 0.95 × golden angle
  in 40 % of 20 target cells; median ratio 0.967); A2 **not supported** (grid-targeted ≤ 1.02 × SILVER-style in 5 %;
  median 1.082); A3 supported (median off-target ratio 1.077 ≤ 1.10; max 2.25). On O1: A1 0 % (median 0.990), A2 15 %,
  A3 1.049. The SILVER-style continuous increment is ≈ 11 % better than the golden angle at the targets (both objects)
  but ≈ 19 % worse off-target. Grid restriction: target gaps must be whole grid steps and p coprime to N (e.g. N = 72,
  w = 24 cannot be uniform), so the best grid objective was 1.01–1.40 against ≈ 1.00 for the continuous increment.
- C1 (real data) crashed on its first run with a dtype error (complex64 data passed to a complex128 finufft plan)
  before any outcome was computed; fixed (`v2common.SenseOp` casts to complex128) and re-launched. Not a deviation.
- Exploratory (not pre-registered), from the V2-B timings: frame kernels of a multiplicative ordering repeat with
  period N, whereas golden-angle frames never repeat. Grid assembly is therefore a one-off cost, and the measured times
  imply that it wins once the data contain more than t_grid/t_GA ≈ 2.0–2.8 passes of N spokes.

## 2026-11-30T21:08:26Z — V2-C simulation (C2, C3)

- `tables/v2c_sim_summary.json`. **C2 not supported**: under CG-SENSE the Zaremba/golden-angle NRMSE ratio over
  non-Fibonacci windows had mean 0.99–1.12 and single-window maxima up to 1.26 (O2, N = 150); the criterion (mean ≤ 1.03
  and max ≤ 1.08 for every N and object) held only at O1 N = 240. **C3 not supported**: at w = N the Zaremba ordering was
  better in all 10 cases (ratios 0.88–0.998) but by ≥ 3 % in only 5 of 10 (O2 N = 240/320/450: 0.985/0.987/0.998).
- So the v1 holdout pattern "Zaremba within ±3 % of the golden angle at non-Fibonacci windows" (gridding, object O1)
  did not carry over to CG-SENSE on fresh N and a new object. RAGA on the nearest Fibonacci grid again matched the
  golden angle (median ratios 0.9999–1.0018).

## 2026-11-30T21:13:15Z — V2-C real data (C1)

- `tables/v2c_real_summary.json`. **C1 supported**: across the 116 multipliers p ≤ 116 at N = 233 (CG-SENSE, 8 virtual
  coils, windows 13/34/55), Spearman ρ(M, mean NRMSE ratio vs p = 144) = 0.847 (criterion ≥ 0.8); ρ(A\*) = 0.815;
  within A\* ≤ 5, ρ(M) = 0.635. Median excess by A\*: 1.3 % (A\* = 1, the mirror p = 89, ranked 1st), 3.7 % (3),
  4.4 % (4), 6.0 % (5), 9.2 % (6), 17.5 % (10).
- v2 tally: A1 ✗, A2 ✗, A3 ✓, B1 ✗, B2 ✓, C1 ✓, C2 ✗, C3 ✗.

## 2026-11-30T21:28:23Z — v2 red team (`red_team_report_v2.md`) and corrections (append-only)

- Integrity: freeze precedes all outputs; V2-A and part of the simulation reproduce exactly with the current code. Minor
  undisclosed implementation deviations now listed in prereg_v2 amendments.
- **B1 (MAJOR).** The pre-registered verdict "not supported" stands for the code that was frozen and run, but its cause
  was our implementation: ≈ 60 % of the grid time was copying 2N kernels and storing all N frame kernels. A post-hoc
  running-sum implementation using the grid's exact mirror/transpose symmetries (red team, `red_team_code_v2/tb4.py`)
  was 3.8–4.9× faster than per-frame NUFFT with relative error ≤ 1.7e-7 on the lags the operator uses. **Withdrawn:** the
  20:50Z entry's explanation and its exploratory "break-even at 2–3 passes" (it inherited the artefact). Memory caveat:
  storing N kernels needs N·(2n)²·8 B (≈ 670 MB at n = 256, N = 320).
- **V2-A (MAJOR, interpretation).** The SILVER-style optimum lands on rational increments (1/24, 7/40, ≈ 3/47), i.e. on a
  grid the size of the target window that repeats right after it (1.7–2.1× worse than the golden angle at w = 100).
  A2 therefore compares a fixed-N grid with a window-sized grid, not "grid vs continuous". Correction: SILVER-style
  was ≈ 11 % better than the golden angle at targets on O2 (median 0.889) but ≈ 5 % on O1 (0.951), not "both objects".
- **C1 (MINOR).** ρ = 0.847 passes, but bootstrap 95 % CI 0.77–0.90; ρ = 0.67 without A\* > 10; Kendall τ = 0.68.
- **CG caveats (MINOR).** Simulations generate and reconstruct with the same model (inverse crime); 30 un-preconditioned
  CG iterations are not converged; going to 100 iterations moved Zaremba/golden-angle ratios by up to 0.09 without
  changing any verdict.
- **Correction to the 21:08:26Z entry:** the C2 criterion held at O1 N = 240, O1 N = 450 and O2 N = 450 (not only
  O1 N = 240). Two C3 misses (0.9728, 0.9726) were within 0.3 points of the threshold.
- The 20:50:00Z heading was produced by `date -u` in the same command as the entry (its seconds happen to be :00).
