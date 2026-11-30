# Red-team report, round v2 (independent reviewer)

Scratch scripts and outputs: `/home/claude/redteam_v2/` (`floor.py`, `tb.py`–`tb4.py`, `c1.py`, `sense.py`,
`itsens.py`, `noise.py`, `rerun_v2a.py` with `v2a_rerun/`). No file under `/home/claude/mm/` was changed except this one.

## Verdict

The v2 round is sound. The pre-registration was frozen before any output existed, and the code follows it with only
trivial undisclosed deviations. V2-A reproduces bit for bit from the current code, the grid-targeted choice of p is
correct (checked by independent brute force), the CG-SENSE operator passes an adjoint test, and the simulation
reproduces. The tally of verdicts stands except for one item. **B1 ("not supported") is an artefact of how the code was
written, not a property of grid assembly.** About 60 % of the grid side's time goes into copying 2N kernels and storing
all N frame kernels, which the golden-angle side never stores. A running-sum version that also uses the exact
mirror and transpose symmetries of the equispaced grid is 3.8–4.9× faster than per-frame NUFFT in all four (N, w)
cells, which meets the ≥ 3× criterion. So the log's explanation and its "break-even at 2–3 passes" are wrong (MAJOR).
Two interpretation points also need fixing:
- The "SILVER-style continuous increment" in V2-A ends up at rational increments (1/24, 7/40, ≈ 3/47). Each is in
  effect a multiplicative ordering on a grid the size of the target window, and it repeats after that window. A2
  therefore compares a fixed N grid against the window's own grid, not "grid against continuous" (MAJOR,
  interpretation).
- C1 passes its pre-registered point criterion, but the support is fragile. The bootstrap 95 % CI is [0.77, 0.90],
  and ρ drops to 0.67 once the degenerate multipliers with A\* > 10 are removed (MINOR).

The log also contains several small factual slips (listed below).

## 1. Pre-registration integrity

**Checked.**
- `head -n 89 prereg_v2.md | sha256sum` gives c83ee3a8…742b18, the same as the hash in the log. The whole file has the
  same hash, so no amendments were appended.
- `stat` (local time is UTC−5):

| File | Time (UTC) |
|---|---|
| prereg_v2.md (frozen) | 20:40:51Z |
| Log "frozen" entry | 20:40:53Z |
| v2b_toeplitz.py | 20:42:25Z |
| v2a_targeted.py | 20:43:15Z |
| v2c_cgsense.py | 20:44:33Z |
| First table, v2b_toeplitz.json | 20:43:03Z |
| v2a_* tables | 20:45:52Z |
| v2common.py (the C1 dtype fix) | 20:49:40Z |
| v2c_ref233_cg.npy | 20:49:56Z |
| v2c_sim.* | 21:06:55Z |
| v2c_real* | 21:11:04Z |

  Every output is later than the freeze. **OK.**
- The sim stage started at about 20:44:58Z (end time minus `elapsed_s` = 1317 s), so it ran on the copy of
  `v2common.py` from before the fix. I re-ran 14 of its cells (O2, N = 150) with the current code and got the same
  values, for example Zaremba w = 40 0.1362 and w = 10 0.3594. V2-A re-run with the current code gives identical
  tables, summary and choices (maximum difference 0). The fix therefore changed no result. **OK.**

**Deviations found in the code (none disclosed, none material):**
- SILVER-style α is searched over (0, 0.5], not (0, 1). α and 1−α give mirror-image point sets with the same gaps,
  and the pre-registered tie-break cannot choose between them, so this only fixes the mirror. **MINOR.**
- Grid-targeted p is searched over p ≤ N/2. This is equivalent, because the tie-break "then smaller p" would pick
  p ≤ N/2 anyway. **OK.**
- V2-B stores the grid kernels and prefix sums in complex64, while the pre-registration says "double precision". This
  helps the grid side. **MINOR.**
- B2 compares only 5 of the N frames per (N, w) with direct kernels. **MINOR.**
- V2-A gridding uses v1's fast single-precision `recon_batch` (v1 amendment A4). That is consistent with "exactly as
  v1". **OK.**
- The noise rule follows the pre-registration (σ/max|k|). For O1 it gives σ 5.5 % lower than v1's least-squares-scaled
  σ_sim. This is irrelevant because the noise CV is ≤ 0.5 %. **OK.**

**Log hygiene.** The log says all times come from `date -u`, but the second entry is stamped `20:50:00Z`, a round
time. **MINOR.**

## 2. V2-A (window-targeted grid orderings)

**Checked.**
- **Selection of p_T.** I re-derived the objective max_{w∈T} w·G_p(w)/N by brute force over all p coprime to N
  (1 ≤ p < N), using my own gap code. All 15 objective values agree with v2a_choices.json; tied p differ only through
  the tie-break. `gap_stats_mult` is correct. The selection follows the pre-registration and has no bug that weakens
  it. **OK.**
- **Feasibility.** The golden-angle objective at the targets is 1.3375 (w = 24), 1.378 (w = 40) and 1.653 ({16, 48}).
  The grid-targeted objective ranges from 1.013 to 1.40, so at N = 72, T24 (1.333 against 1.3375) no gain was
  possible. NRMSE gains follow the max-gap gain. For example, at N = 450, T24 the grid objective is 1.013 and the
  ratio to the golden angle is 0.913, close to SILVER-style's 0.903. A1 failed because a fixed N often allows no good
  ordering, not because of a bug. **OK.**
- **What the SILVER-style comparator actually chose.**
  - T24: α = 0.04167 ≈ 1/24. Because of the 1e-5 grid, the minimum is a sequential sweep in steps of π/24, and the
    tie-break is never used.
  - T40: α = 0.175 = 7/40 exactly, a 40-periodic ordering.
  - {16, 48}: α = 0.06383 ≈ 3/47, a p = 3 ordering on a 47-line grid.

  Each "continuous" optimum is therefore a multiplicative ordering on a grid of about the window's size, and it
  repeats, exactly or almost, after that window. At w = 60 and w = 100 the T40 ordering has only 40 distinct angles;
  the T24 ordering has pairs of spokes 0.014° apart. That is why its off-target ratio against the golden angle is
  1.25 / 1.71 (O2) and 1.30 / 2.08 (O1) at w = 60 / 100. The log summarises this as a median "≈ 19 % worse".
  - The pre-registration called the comparator "SILVER-style (gap objective)", and the code implements that
    faithfully.
  - But the conclusion "grid restriction forfeits most of the gain" mislabels the contrast. The real contrast is
    "fixed N with p coprime to N" against "a grid sized to the window that no longer visits N distinct lines".
  - The non-multiplicative grid alternative is not tested either. For example, at N = 72 the 24 multiples of 3 are
    exactly uniform.
  - Suggested wording: "fixing N (and requiring p coprime to N) loses about two thirds of the max-gap gain that a
    window-sized grid achieves; the window-sized increment is in turn unusable beyond its window".

  **MAJOR (interpretation; verdicts unchanged).**
- **Wrong figure in the log.** The log says the SILVER-style increment is "≈ 11 % better than the golden angle at the
  targets (both objects)". That holds for O2 (median 0.889). For O1 the median is ≈ 0.95, about 5 %. **MINOR.**
- **Scale and floor (C_GRID).** For O2, the least-squares scale between a dense 805-line gridding reconstruction and
  C_GRID·|x| is 0.988, a 1.2 % mismatch; v1 reported ±0.6 % on other objects. The NRMSE floor with dense sampling is
  0.030 (0.028 after rescaling). Target-window NRMSE values are 0.09–0.28, so the floor dilutes the ratios by at most
  about 1 point and cannot turn A1 into a pass. **MINOR.**
- **Noise.** Each cell has 3 draws, and the maximum SD/mean is 0.44 % (O2) and 0.52 % (O1), negligible against the 5 %
  criterion. **OK.**
- **A3 (median off-target 1.077, supported).** The median hides a large small-window penalty: the median ratio at
  w = 10 is 1.27 (O2) and 1.22 (O1), with a maximum of 2.25. The log reports the maximum. Calling the cost "moderate"
  is fair only for w ≥ 20. **MINOR.**

## 3. V2-B (Toeplitz kernels)

**Checked.** I timed the parts of the grid pipeline at N = 320, w = 21 on this machine (2 CPUs; golden-angle times
are close to the logged ones).

| Step | Time |
|---|---|
| N line kernels (analytic PSF + FFT) | 1.21 s, of which the dense trig evaluation of the PSF is 1.10 s |
| `np.cumsum(Kl[order])` over 2N kernels plus storing N frame kernels | 1.76 s |
| Running-sum assembly of the same N frames (one add + one subtract each, nothing stored) | 0.025 s |
| Golden-angle per-frame NUFFT | 1.29–1.37 s |

**Findings.**
- **The comparison is not like for like.** The grid side pays for a fancy-index copy of 2N kernels and for keeping all
  N frame kernels in memory. The golden-angle side throws each kernel away. The prefix-sum and storage step accounts
  for about 60 % of the logged grid time. **MAJOR.**
- **The grid has exact symmetries that were not used.**
  - The transpose maps θ to π/2 − θ (exact for even N).
  - An index flip maps θ to π − θ. This is exact on every lag that an n×n Toeplitz operator uses; it differs only in
    the unused lag-n row.
  - With both, only about N/4 line kernels need computing.

  My `tb4.py` uses both, plus a running sum. On the operator-relevant lags its relative error against a direct NUFFT
  kernel is ≤ 1.7e-7. Speed-ups against per-frame NUFFT:

  | Cell | Speed-up |
  |---|---|
  | N150, w21 | 3.75× |
  | N150, w55 | 4.85× |
  | N320, w21 | 4.10× |
  | N320, w55 | 4.02× |

  - All four cells meet the ≥ 3× criterion.
  - With the running sum alone, without the symmetries, the grid side is about 1.1× faster rather than 2–3× slower.
  - The full-kernel max error of the symmetric version is 1.6e-3, but only because of the unused boundary row, which
    can be zeroed on both sides.

  The pre-registered verdict "B1 not supported" stands formally for the code that was frozen and run. Its stated
  reason ("computing N per-line kernels plus prefix sums costs more than N small per-frame NUFFTs") is incorrect,
  though, and the result should not be cited as evidence that grid assembly is slower. **MAJOR.**
- **Exploratory break-even claim.** The logic is right: with stride 1, frames of a multiplicative ordering repeat with
  period N, while golden-angle frames never repeat. The ratio t_grid/t_GA is also computed correctly (2.05–2.82). But
  it inherits the implementation artefact above: with the running sum, grid assembly already wins in the first pass.
  The claim also ignores memory. Storing N frames, or N line kernels, takes N·(2n)²·8 B. That is 168 MB at n = 128 and
  N = 320, and about 670 MB at n = 256. **MAJOR (the claim is exploratory, so it should be withdrawn or redone).**
- **B2.** The ≤ 1.7e-6 errors are consistent with eps 1e-6 and complex64 accumulation. Only 5 frames were checked.
  **OK / MINOR.**

## 4. V2-C (CG-SENSE)

**Checked.**
- **SenseOp.** The adjoint test ⟨Ax, y⟩ = ⟨x, Aᴴy⟩ passes to a relative error of 2.9e-14. `SenseOp.A` agrees with the
  v1 `forward()` simulator to 1.8e-7. CG is the standard un-preconditioned Hestenes–Stiefel recursion on AᴴA, with
  30 iterations and x₀ = 0, as pre-registered. **OK.**
- **Real-data pipeline.** Coil compression is an SVD of all samples, then projection onto the top 8 right singular
  vectors, which is correct. ESPIRiT maps come from gridded full-233 compressed coil images (calib 24, thresh 0.02,
  crop 0.95). The forward model uses the same directions and echo shifts as v1. The reference is the full-233 CG
  reconstruction, with a mask from it. All of this matches the pre-registration. **OK.**
- **Inverse crime.** The simulation uses the same NUFFT model and the true maps for both generating and reconstructing
  the data. This was pre-registered, but at w = N the comparison then mostly measures how fast CG converges. **MINOR.**
- **Iteration count.** At w = 30 (noiseless golden angle) the normal-equation residual is 3.6e-4 after 30 iterations
  and NRMSE is still falling: 0.145 at 30 iterations, 0.127 at 60. With noise, plain CG is semi-convergent. For O2,
  N = 150, going from 30 to 100 iterations:
  - NRMSE rises at w ≥ 60 (for example 0.0329 → 0.0366 at w = N).
  - The Zaremba/golden-angle ratios move by up to 0.09: w = 40 goes 1.261 → 1.168, w = 60 goes 1.120 → 1.046, and
    w = N goes 0.942 → 0.895.

  The verdicts are unchanged (C2 still fails at w = 30 and 40; Zaremba is still better at w = N). The size of each
  ratio depends on the iteration count, and that should be stated. **MINOR.**
- **C1 robustness** (recomputed from `v2c_real233.tsv`; my numbers reproduce the summary exactly):

  | Subset | n | Spearman ρ(M) | Kendall τ(M) |
  |---|---|---|---|
  | All p ≤ 116 | 116 | 0.847 | 0.679 |
  | A\* ≤ 10 | 65 | 0.668 | 0.512 |
  | A\* ≤ 5 | 29 | 0.635 | 0.484 |
  | M ≤ median | 58 | 0.562 | 0.428 |
  | p ≥ 5 | 112 | 0.830 | 0.658 |

  - The bootstrap 95 % CI for the headline ρ is [0.773, 0.903], which straddles the 0.8 criterion.
  - Single-window ρ is only 0.60–0.63 (w = 13, 34, 55); averaging over the windows produces the 0.85.
  - The correlation is driven largely by separating clearly degenerate multipliers (M up to 59, ratios up to 2.7) from
    good ones.
  - It is weaker than v1's gridding result on the same data (ρ 0.95 overall, 0.80 within A\* ≤ 5). C1 is a
    re-analysis of data already analysed post hoc in v1 with a different reconstruction, not a fresh test; the
    pre-registration does disclose this.
  - The mirror p = 89 differs from p = 144 by 1.3 %, which gives a sense of the line-choice noise floor.

  "C1 supported" is correct by the letter of the pre-registration, but it should be reported as "ρ = 0.85, 95 % CI
  0.77–0.90; 0.67 without A\* > 10", not as evidence that M ranks good orderings under CG-SENSE. **MINOR.**
- **Wrong statement about C2 in the log.** The log says the C2 criterion "held only at O1 N = 240". By
  `v2c_sim_summary.json` it holds at three cells:

  | Cell | Mean ratio | Max ratio |
  |---|---|---|
  | O1 N = 240 | 1.005 | 1.036 |
  | O1 N = 450 | 0.990 | 1.053 |
  | O2 N = 450 | 1.011 | 1.057 |

  The verdict is unchanged. **MINOR.**
- **C3 in the log.** The count "5 of 10 by ≥ 3 %" is correct. The parenthetical lists only the three O2 misses. The
  two O1 misses (N = 240: 0.9728; N = 450: 0.9726) are within 0.3 points of the 0.97 threshold, so the C3 failure is
  near the threshold for those two cells. **MINOR.**

## 5. Overall fairness of research_log_v2.md

- The v2 tally (A1 ✗, A2 ✗, A3 ✓, B1 ✗, B2 ✓, C1 ✓, C2 ✗, C3 ✗) is computed correctly from the code as
  pre-registered.
- **B1:** the explanation and the exploratory break-even should be withdrawn or reworded as "as implemented". A fair
  implementation meets the criterion. **MAJOR.**
- **V2-A:** "grid restriction forfeits most of the gain" should name the actual constraint (fixed N, p coprime to N)
  and note that the continuous optimum is a window-sized grid that repeats after the window. Correct the O1 figure
  ("≈ 11 % … both objects" should be about 5 % for O1). **MAJOR / MINOR.**
- **C1:** report the CI and the A\* ≤ 10 value next to "supported". **MINOR.**
- **C2:** "held only at O1 N = 240" should read "held at O1 N = 240, O1 N = 450 and O2 N = 450". **MINOR.**
- **C2/C3:** add a sentence on 30-iteration semi-convergence and the inverse crime. **MINOR.**
- No FATAL issues were found.
