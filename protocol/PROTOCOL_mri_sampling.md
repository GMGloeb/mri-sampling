# Protocol #1 — Continued fractions, Zaremba's conjecture and the ordering of radial MRI spokes

Version 1.0 · 28 Nov 2026. Read `../PROTOCOL.md` first; the data dictionary is in `AGENT_BRIEF.md`.
Research only: phantom, volunteer and simulated data. Make no claims about clinical use.

## 1. Background the protocol relies on (checked 28 Nov 2026; cite in the report)

**Three-gap theorem.** For any α and any N, the points {nα mod 1}, n < N, cut the circle into gaps of at most three distinct
lengths. This is why golden-angle radial MRI covers k-space evenly for every number of spokes (Winkelmann et al. 2007,
IEEE TMI; verify).

**RAGA** (rational approximation of golden angles; Scholand et al. 2024, MRM, doi:10.1002/mrm.30247; data doi:10.5281/zenodo.12728657)
- RAGA replaces the irrational golden angle with a Fibonacci ratio on an evenly spaced grid of spokes.
- Verified in this folder for all 7 resolution sets: acquired spoke n sits at grid index n·F(k−1) mod F(k), with N = F(k)
  spokes on the grid.

**Zaremba's conjecture** (Zaremba 1971/72)
- Statement: every integer q has some p coprime to q such that every partial quotient in the continued fraction of p/q is at
  most an absolute constant. Zaremba conjectured the constant could be 5.
- Bourgain & Kontorovich (Annals of Math. 2014, 180(1)) proved it for a density-one set of q.
- Two 2026 preprints go further:
  - Shkredov (arXiv:2603.14116) claims it for every prime q, and counts how many good p exist;
  - arXiv:2605.02518 claims the full conjecture, with a large absolute constant rather than 5, using expansion in SL₂(ℤ/qℤ).
- Treat both as preprints unless you confirm they have been peer-reviewed.
- Zaremba's original motivation was "good lattice points" for quasi-Monte Carlo integration, the same objects as rank-1
  (Korobov) lattice rules.

**Higher dimensions** (Haynes & Marklof)
- In the higher-dimensional Steinhaus problem, the number of distinct gaps is unbounded for almost all parameters
  (Ann. Sci. ENS 2020, 53:537–557, doi:10.24033/asens.2427).
- Their "five distance theorem" (arXiv:2009.08444) shows a 2D Kronecker sequence has at most five distinct nearest-neighbour
  distances. The bounds in 3D are less precise; take the exact constants from the final published version.

## 2. Core idea (what is being tested)

Take N evenly spaced spokes over [0, π) and a multiplier p coprime to N. Order the spokes as x_n = n·p mod N.

1. **Rotation equivalence (verify and prove).** Any window of w consecutive spokes starting at s is a rotation of the first w
   spokes, because x_{s+n} = x_s + x_n mod N. So every temporal window has exactly the gap structure of a prefix. The same is
   true for the irrational golden angle.
2. **Gap structure.** The gaps of a prefix of {n·p/N} are governed by the continued fraction of p/N (the three-gap theorem
   for rationals).
   - **Convention for A\*(p, N):** A\*(p, N) = min(A(p/N), A((N−p)/N)), where A is the largest partial quotient after the
     leading 0, writing a final quotient of 2 as 1,1. The orderings for p and N−p are mirror images with identical gaps.
     Under this convention, Fibonacci ratios have A\* = 1.
3. **Hypothesis.** Coverage quality in the worst window is controlled by A\*. Zaremba's conjecture guarantees a bounded A\* for
   every N, so a "Zaremba ordering" should give RAGA-like guarantees for **any** spoke count, not only Fibonacci numbers,
   while keeping RAGA's evenly spaced grid. The grid lets you precompute one point-spread function and one Toeplitz kernel, and
   reorder spokes exactly in retrospect.

**Pilot (already seen; do not count it as confirmation).** On 28 Nov 2026, `pilot/zaremba_pilot.py` computed the worst-case
normalized max gap M(p, N) over all prefix lengths for N = 200, 233, 256 and 360.
- Across multipliers p, Spearman(M, largest partial quotient) was 0.98–0.99 for each N.
- The best non-Fibonacci orderings (largest partial quotient 3) scored M = 2.03–2.07, against 1.99 for the Fibonacci
  ordering at N = 233.
- These four values of N are contaminated for H1: report results with and without them.

**Novelty check (required before claiming anything new).** Search for prior work choosing p/N with bounded partial
quotients for MRI ordering. Search terms: tiny golden angles (Wundrak et al. 2016, MRM; verify), generalized golden-ratio
angles, RAGA generalizations, lattice rules in k-space, "Zaremba" together with "MRI". If it exists, present the work as a
replication or extension.

## 3. Questions

**H1 (theory, exact computation; confirmatory)**
- **Range:** N from 20 to 2000. Use every p coprime to N for N ≤ 400; above that, every p with A\* ≤ 6 plus at least 200
  randomly drawn p per N.
- **Compute:** the naive pilot costs O(N²) per (N, p) and is too slow for this range. Use an incremental sorted structure
  that tracks the max gap (numba), or the explicit three-distance formulas for rational rotations, under which the gap
  lengths at every w follow from the convergents of p/N. If time is short, sample N above 400 (every 5th N) and say so.
- **Metric M(p, N):** the maximum over w from 3 to N of w·(max gap)/N, gaps measured in grid units on the cyclic grid.
  Also report the mean over w, and the max/min gap ratio.
- **H1a (check, not new):** every N in the range has some p with A\* ≤ 5. Verify by computation.
- **H1b:** define f(A) = max of M(p, N) over all (N, p) with A\* = A. Predictions: f(A) is finite and does not grow with N,
  for A = 1…10; f increases with A; and f(5) − f(1) is small relative to f(1). Report the values, and prove a bound if you can.
- **Deliverable:** a table of the best multiplier for every N (`results/tables/zaremba_orderings.tsv`), listing p, A\*, M,
  the mean over w, and the successive angle increment (§8, hardware lens).

**H2 (real data; confirmatory)**
- **Data:** the RAGA phantom grids with N = 21, 55, 89 and 233, all delivered. Add 377, 987 and 1597 if you have fetched them.
- **Orderings for N = 233:**
  - p = 144 (Fibonacci, A\* = 1);
  - for A\* = 2, 3 and 5, the smallest p with that value;
  - p = 1 (sequential);
  - 20 random permutations (seed 20261128).
- **Window lengths:**
  - Fibonacci w: 5, 8, 13, 21, 34, 55, 89;
  - non-Fibonacci w: 10, 20, 30, 40, 60, 75, 100.
  The phantom is static, so reordering the grid in retrospect is exact.
- **Metrics:**
  1. the point-spread function's sidelobe-to-peak ratio, computed from the window's trajectory alone (fix the main-lobe
     exclusion radius in the pre-registration);
  2. NRMSE and SSIM of the window reconstruction against the full-N reconstruction from the same pipeline, using magnitude
     images inside a phantom mask (threshold the reference).
- **Predictions:**
  - Spearman correlation between the prefix normalized max gap at w and NRMSE, across (p, w) pairs: at least 0.6;
  - the orderings with A\* ≤ 3 stay within 5% NRMSE of p = 144 for every w ≥ 13;
  - the sequential ordering is worst at every w < N.

**H3 (simulation; confirmatory)**
- **Spoke counts:** non-Fibonacci N = 64, 100, 128, 200, 256, 300, 360, 400, 500, 512.
- **Orderings to compare:**
  - the Zaremba ordering (lowest M among p with A\* ≤ 5);
  - the irrational golden angle (111.25° step for full spokes);
  - tiny golden angles (cite their definitions);
  - RAGA on the nearest Fibonacci grid N' ≠ N;
  - sequential.
- **Ground truth:** the full-233 reconstruction of `data_res_S0233` (optionally also a PTB phantom). Use coil maps estimated
  from the data (ESPIRiT in sigpy or BART) and a NUFFT forward model along each trajectory. Add complex Gaussian noise
  matched to the data's SNR, with 20 noise draws per condition.
- **Reconstruction:** the same method for every ordering.
- **Prediction:** the Zaremba ordering is equivalent to the golden angle in NRMSE, using a two one-sided test with a ±5% margin
  at every w tested, while keeping an evenly spaced grid.

**Exploratory**
- **H4 (3D):** kooshball 3D-radial orderings.
  - Compare 2D golden means (Chan et al. 2009, MRM; verify), rank-1 lattice orderings n·(1, g)/N mod 1 with a good generating
    vector g (the 2D analogue of Zaremba), Kronecker sequences built from cubic Pisot numbers (e.g. the plastic number), and
    spherical Fibonacci points.
  - Map each to the hemisphere with an area-preserving map.
  - Measure, for each prefix: the count of distinct nearest-neighbour distances in the parameter square (compare with the
    five distance theorem), spherical-cap discrepancy, and the 3D point-spread function (simulation).
  - **Question:** do rotation equivalence and bounded partial quotients have a lattice analogue that would give a "3D RAGA" for
    any N?
- **H5 (real dynamic data):** the PTB golden-angle radial T1 datasets (`zenodo_20347380`, `zenodo_13207352`). Bin spokes
  retrospectively with Fibonacci versus nearby non-Fibonacci bin sizes. Prediction: Fibonacci bins give two-gap coverage and
  fewer artefacts. This is probably already known, so treat it as a replication on real data.
- **H6 (3D GRPE phantom, `zenodo_4600937`):** extract the phase-encoding-plane ordering from the ISMRMRD trajectories, measure
  its gap structure, and compare it with Zaremba and lattice alternatives, in simulation only.

## 4. Data notes

**Reading BART files.** A `.cfl` file holds complex64 values in column-major order, with the dimensions given in the `.hdr`:

```python
np.fromfile(f + '.cfl', np.complex64).reshape(dims, order='F')
```

**RAGA resolution sets**
- `data_res_SNNNN`: dimensions [1, 512 readout samples, N spokes, 18 coils]. `_ind` maps acquisition order n to grid index.
- Establish the angle convention yourself: full spokes over π or 2π, the offset, readout oversampling (probably 2×), and
  whether gradient-delay correction is needed (e.g. BART `estdelay`).
- To validate the convention, reconstruct the full-N image: it must be a clean phantom. Document the convention you used.

**Tiers**
- Tier A uses only delivered files.
- Tier B adds the large files (S0377, S0987 and S1597, plus the bin and in vivo sets). Fetch them with
  `fetch_large_files.sh`, on a machine that can reach zenodo.org.

**PTB files** are ISMRMRD `.h5`, with trajectories stored in the acquisitions. `t1_golden_radial.seq` is a Pulseq sequence.

**Reconstruction**
- Primary: NUFFT gridding with density compensation (Voronoi or Ram-Lak), combined by root-sum-of-squares across coils.
  It is simple and makes few assumptions.
- Secondary: iterative SENSE or compressed-sensing reconstruction (sigpy or BART `pics`). Tune the regularization on N = 89,
  then apply the same value everywhere.

## 5. Positive controls (P1); run these before H2 and H3

| Control | Test |
|---|---|
| PC1 | Every prefix of the golden angle and of RAGA shows at most three distinct gaps. Verify rotation equivalence over all s and w for N ≤ 233. |
| PC2 | Reproduce the RAGA paper's main qualitative result: RAGA's point-spread function and sidelobe-to-peak ratio are close to the golden angle's, from trajectories alone. |
| PC3 | The full-233 reconstruction is a clean phantom (no streaks, correct geometry). |

**Gate:** PC1–PC3 must pass. If PC3 fails after reasonable effort (convention, delay correction), run H2 on trajectory metrics
only and report that.

## 6. Statistics

- **H1:** exact enumeration over the stated range. Report f(A) together with the (N, p) that attains it.
- **H2:**
  - Spearman correlations with bootstrap 95% confidence intervals over (p, w) pairs;
  - paired comparisons between orderings across w using Wilcoxon tests, Holm-corrected across the pre-specified comparisons;
  - repeat for each available N.
- **H3:** mean ± standard deviation over noise draws; two one-sided tests with a ±5% NRMSE margin against the golden angle;
  Holm correction across N.
- **Holdout:** H1 is exact enumeration, so it needs none. For H2 and H3, hold out N = 89 (H2) and N = 300 and 500 (H3) for
  confirming exploratory refinements, such as a new tie-breaking rule for choosing p.

## 7. Deliverables (in addition to the master list)

- `results/theory.md`:
  - the rotation-equivalence lemma with a proof;
  - the link between prefix gaps and the convergents of p/N, with citations to the three-distance literature for rational
    rotations;
  - every statement labelled Theorem, Proposition, Conjecture or Observation.
- `results/tables/zaremba_orderings.tsv`: a practical table of the best multiplier for every N from 20 to 2000.
- Figures:
  - M against A\* across all (N, p);
  - f(A);
  - NRMSE against w for each ordering (H2, H3);
  - example point-spread functions;
  - 3D exploratory plots.
- If H2 or H3 is positive, a short note on how the PTB Pulseq file could be modified to implement a Zaremba ordering. Do not
  claim scanner validation.

## 8. Lens sweep seeds (P2): write at least 6 transfer cards

1. **Diophantine approximation.** Continued fractions, the three-distance theorem for rotations, Ostrowski numeration
   (which can index the gap transitions as w grows).
2. **Quasi-Monte Carlo.** Good lattice points, Korobov rules, discrepancy, the Koksma–Hlawka inequality. Zaremba's own
   motivation; it may give discrepancy bounds you can import directly.
3. **Homogeneous dynamics.** Haynes–Marklof: gap problems via the space of lattices, and the five distance theorem, for H4.
4. **Additive combinatorics and expanders.** The 2026 proof uses expansion in SL₂(ℤ/qℤ), and Shkredov counts how many good p
   exist. If many near-optimal p exist for each N, they leave room to optimize a second objective (next lens).
5. **MRI physics and hardware.** Eddy currents favour small angle steps between successive spokes, which is why tiny golden
   angles exist. Among p with A\* ≤ 5, which give small steps (p/N close to a tiny-golden-angle ratio)? Treat it as a
   two-objective trade-off and map the Pareto front.
6. **Quasicrystals.** The golden-angle sequence is a Fibonacci-chain quasicrystal, and RAGA orderings are its periodic
   approximants. Zaremba orderings are then approximants with bounded local complexity. What does approximant theory predict
   about the gap statistics?
7. **Phyllotaxis.** Plants use the golden angle for packing (Vogel spiral, Douady–Couder dynamics). Other noble angles, such as
   the Lucas angle near 99.5°, are alternatives that biology also produces. Test them.
8. **Signal processing (bridge to #3).** Use Ramanujan sums and Farey dictionaries to describe the periodic aliasing patterns a
   given ordering produces. Predict artefact locations from p/N.
9. **Combinatorial designs.** Orderings as permutation polynomials over ℤ/N, and links to Costas arrays and Golomb rulers.
   Are there non-multiplicative orderings that beat multiplicative ones on M?

## 9. Limitations to state in the report

- Phantom data dominate; the in vivo data are Tier B only.
- The retrospective reordering is exact only because the phantom is static.
- Simulation results depend on the forward model and coil maps.
- The 2026 Zaremba results are preprints, and the constant they prove is not 5.
- The four piloted values of N were seen before pre-registration.
- fastMRI is not used; its data are Cartesian anyway.
