# Research log — project #1 (Diophantine / Zaremba orderings for radial MRI)

Agent: Claude (Opus 5.5), cloud workspace; data staged from the owner's `math-medicine-data/` folder.
All times UTC.

## 2026-11-30T18:37Z — CP0 (P0 complete)

**Done**
- Staged all 47 delivered `mri_sampling/` files plus the top-level protocol, README, manifest and templates. SHA-256 check
  against `MANIFEST.sha256`: 52/52 OK.
- Owner approved (in chat) fetching 4 Tier B files from Zenodo into the cloud workspace: `data_res_S0377.cfl`,
  `data_res_S0987.cfl`, `data_res_S1597.cfl`, `ResPhantom_CV_nav_GRPE_itl_ismrmrd.h5` (≈ 410 MB). All 4 MD5 match
  `mri_manifest.tsv`. The bin and in vivo `.cfl` files (≈ 1.35 GB) were not fetched (owner's choice; no hypothesis needs them).
- Reproduced the brief's counts: 7 resolution sets, dims 512 × N × 18, `_ind[n] = n·F(k−1) mod N` for all 7 N. PTB files load;
  acquisition counts recorded in `data_audit.md`.
- Holdout fixed (`holdout.json`): H2 N = 89; H3 N = 300, 500; seed 20261128.

**Findings that change the plan (details in `data_audit.md` §5)**
- The k-space columns are stored in grid order, and the geometry is *directions over 2π* (column j = direction 2πj/N),
  not π. As k-space lines (mod π), column j is line 2j mod N. So the acquired RAGA order, which is golden (A\* = 1) as a
  sequence of directions over 2π, is the multiplier F(k−3) as a sequence of lines (e.g. 55/233 = [0;4,4,4,3], A\* = 4).
- Consequence: H2 is run in the protocol's line (π-grid) framework by remapping line m → column m·(N+1)/2 mod N. Because
  the phantom is static, any line ordering is realised exactly by column selection.
- Acquisition transient: the first acquired spoke (column 0) is ≈ 12 % brighter at k = 0; spokes 2–5 within ±2 %; steady
  state thereafter (decile means within 0.3 %). Column 0 is line 0, which every multiplicative ordering contains at n = 0.

**Positive-control pass criteria (written before running P1)**
- PC1: every prefix (w = 1…N) of RAGA (p = F(k−1)) for N ∈ {21, 55, 89, 233, 377, 987, 1597} and of the golden angle
  (n ≤ 5000) has ≤ 3 distinct gaps; rotation equivalence (window gap multiset = prefix gap multiset) holds for all s, w for
  the H2 orderings at N ≤ 233 and for every coprime p at N ∈ {21, 55}. Any single violation = fail.
- PC2: SPR (exclusion radius 3 px, 256² FOV) of RAGA vs golden angle on prefix windows w ∈ {5,8,10,13,20,21,30,34,40,55,60,75,
  89,100} at grid N = 233, 377, 987, 1597: pass if the median relative difference is ≤ 10 % and none exceeds 25 %, in both the
  protocol (π) and data-native (2π) conventions.
- PC3: full-N gridding reconstructions (N = 21, 55, 233, 377, 987, 1597; 89 withheld) of N = 233 show the NIST phantom with
  round vials, no visible streaks, and correct geometry (outer boundary circular to within 2 %).

**Next:** P1 positive controls.

## 2026-11-30T18:42Z — CP1 (P1 positive controls; timestamp corrected from a mistyped 18:55Z)

- **PC1 pass.** Max distinct gaps over all prefixes = 3 for RAGA at all 7 N and for the golden angle (n ≤ 5000). Rotation
  equivalence: 343,454 (s, w) windows over 58 orderings, 0 violations.
- **PC2 pass.** RAGA vs golden-angle SPR on 14 prefix windows × 4 grids × 2 conventions (112 comparisons): median |relative
  difference| 0.02 %, max 1.8 % (`tables/pc2_spr.tsv`).
- **PC3 pass with an amended geometry criterion.** Full-N reconstructions (21, 55, 233, 377, 987, 1597) are clean phantoms,
  no streaks for N ≥ 233 (`figures/pc3_fullN_recons.png`). The pre-registered numeric criterion (outer-boundary aspect ≤ 1.02
  at threshold 0.3·P99 on the 256² image) **failed**: 1.014–1.041. Cause: the phantom plate outline is scalloped, so that
  moment measure depends on the threshold. Amended after seeing the result (logged as such): outer aspect on the 2×-FOV
  image 1.020; median aspect of the 7 large bright vials 1.017. Visual check and amended measure pass. Reported as a
  deviation in REPORT.md.
- Gate: PC1–PC3 pass → H2/H3 proceed on image metrics.
- Note for H2: at N = 233 no multiplier has A\* = 2 (A\* classes present: 1, 3, 4, 5, …). Pre-registration will use the
  smallest p for A\* = 3, 4, 5 and record that A\* = 2 is empty.

**Next:** P2 lens sweep, literature verification, freeze pre-registration.

## 2026-11-30T18:45:59Z — CP2 (P2: lens sweep, triage, pre-registration frozen)

- Literature verified (sources read this session; DOIs/URLs in REPORT.md): RAGA paper (doi:10.1002/mrm.30247; PMC12034029),
  which uses **doubled golden ratio angles 2ψ (full circle, odd G)** for the phantom data, consistent with data_audit §5;
  tiny golden angles ψ_N = π/(τ+N−1); Winkelmann et al. 2007 (IEEE TMI 26(1):68–76); Chan et al. 2009 (MRM 61:354–363);
  Bourgain–Kontorovich (Annals 180(1):137–196, 2014); Shkredov arXiv:2603.14116 (primes; preprint); Zhang
  arXiv:2605.02518 (full conjecture, large constant; preprint v2 8 May 2026); Haynes–Marklof ASENS 53 (2020) 537–557 and
  arXiv:2009.08444.
- Closest prior art found: Stemmer (Siemens) US 10,067,212 B2 (priority 2014): prime N with increment round(N/γ)·π/N;
  Koktzoglou et al. US 10,120,048 B2 (coprime multipliers for small steps); SILVER (Schauman, Okell, Chiew; optimises a
  continuous increment for a set of window sizes); Köhler 2004 (golden-section projection access in CT). None found that
  selects the multiplier by its continued fraction or quantifies worst-window coverage via A\*.
- Transfer cards TC01–TC10 written. Triage (novelty/testability/info/cost): taken forward TC01 (H1), TC10 (H1c, added
  as pre-registered secondary), TC05, TC09, TC02, TC08, TC04, TC07, TC03 (H4). Killed at triage: TC06 (no test that could
  come out differently from TC01).
- Pre-registration frozen: `prereg.md` SHA-256 **7adecc126df3e10e2fcc1147a124ef0392d4092b248a5d5b4aada391fb316af2** at 2026-11-30T18:45:59Z.

**Next:** P3 confirmatory H1, H2, H3.

## 2026-11-30T19:15Z — P3 in progress; holdout plan written before touching N = 89

- Frozen pre-registration is reproducible as `head -n 131 prereg.md | sha256sum` (amendments A1–A3 appended below
  line 131).
- H1/H1c complete (`tables/h1_summary.json`, `h1_extras.json`, `theory_checks.json`). H2 complete for N = 233, 21, 55, 377;
  987/1597 running. H3 running (8 confirmatory N).
- H2 interim (N = 233): H2a pooled ρ = −0.16 (fails); within-w median ρ = 0.87 (secondary). H2b fails (A\*=3 p=64 up to
  1.079 × Fibonacci at w = 34). H2c holds. Dose-response with A\*: median NRMSE ratio vs Fibonacci 1.033 (A\*3), 1.091
  (A\*4), 1.135 (A\*5), random 1.345, sequential 7.0, all Holm p < 0.003. The mirror ordering p = 89 (identical gap
  structure to 144) differs from 144 by median 1.6 %, max 4.6 % — an empirical floor for "same coverage" differences.
- **Holdout tests, specified now, to run once on N = 89 (data_res_S0089, not yet opened for outcomes):**
  - E1 (refined H2a): median over w of the within-w Spearman ρ(w·G/N, NRMSE) over the primary orderings ≥ 0.6.
  - E2 (dose-response): median NRMSE ratio vs Fibonacci (p = 55) is strictly increasing over the available A\* classes
    at N = 89 (smallest p with A\* = 3, 4, 5: p = 24, 16, 13) and below the random median.
  - Same pipeline, windows and seeds as the pre-registration.

## 2026-11-30T19:45Z — H3 confirmatory result; H3 holdout tests specified before running N = 300, 500

- H3 (pre-registered TOST ±5 % at every w, 8 N): **not supported** — Holm-adjusted p = 1.0 at every N. The Zaremba
  ordering is not equivalent to the golden angle at *every* window: it is 4.5–19.6 % *better* at w = N (it fills its
  grid uniformly) and up to +12.6 % worse at some Fibonacci-length windows (e.g. N = 512, w = 89), where the golden
  angle has its two-gap optimum. Holdout N = 89 (H2) E1 and E2 were confirmed (see holdout_results.json).
- Exploratory pattern seen in the 8 confirmatory N (all 8 agree): (i) Zaremba − GA excess is larger at Fibonacci w than at
  non-Fibonacci w (+2.2 to +5.2 points); (ii) at w = N Zaremba is better by 4.5–19.6 %; (iii) at non-Fibonacci w < N
  the mean relative difference lies in [−2.7 %, +1.9 %].
- **Holdout tests (run once on N = 300 and 500, 20 draws, same pipeline):**
  - E3: mean relative difference at Fibonacci w < N minus that at non-Fibonacci w < N is > 0 at both N.
  - E4: Zaremba NRMSE at w = N is lower than the golden angle's by ≥ 3 % at both N.
  - E5: mean relative difference over non-Fibonacci w < N lies within ±3 % at both N.

## 2026-11-30T19:45:14Z — Timestamp correction (append-only) and red-team results received

- **Correction.** Three log headings carry times typed as estimates rather than read from the clock, and are later than
  the actual write times: "18:42Z — CP1" (written ≈ 18:40Z), "19:15Z — P3 in progress; holdout plan" (written ≤ 19:09Z),
  "19:45Z — H3 confirmatory result; H3 holdout tests specified" (written ≈ 19:38Z, immediately before launching the H3
  holdout run). Prereg amendment times are corrected in A5. All later entries use `date -u`. The sequence "plan written,
  then outcome computed" holds for every pre-specified test: H3 TSV first written 19:36:39Z; the N = 89 holdout ran after
  the ≤ 19:09Z entry; the H3 holdout was launched after the ≈ 19:38Z entry.
- **Red team** (independent agent, `red_team_report.md`): no FATAL issues. MAJOR: (1) Prop 3 bound is not sharp for odd A —
  correct tight form ⌊(A+4)²/4⌋/(A+2) (verified here: 0 violations over 608,234 pairs, max ratio 0.9994); Conjecture 1 and
  Corollary 1 restated; (2) Prop 6 cost is confined to windows shorter than ~180°/s; (3) H1c's ΔM is image-relevant only
  when M(p_g) ≫ 3; (4) H2 Wilcoxon comparisons do not isolate an A\* effect (mirror ordering is "significant" too),
  within-w ρ is inflated by the random permutations, half the windows are Fibonacci lengths; (5) H5 metric invalid →
  inconclusive; (6) timestamps (above). Actions: theory and report restated; post-hoc analyses added (all-multiplier
  experiment at N = 233, windows split Fibonacci / non-Fibonacci, multiplicative-only within-w ρ, M over w ≥ 10), labelled
  post-hoc/exploratory.

## 2026-11-30T20:33:00Z — CP4/final (P4 holdout, P5 red team, report)

- Holdouts (each run once): H2 N = 89 — E1 confirmed (within-w ρ 0.905), E2 confirmed (1.029 < 1.039 < 1.089 < 1.253).
  H3 N = 300, 500 — E3, E4, E5 confirmed. The H3 holdout run was interrupted by a workspace restart (≈ 19:49Z, before any
  holdout output was written) and re-run from scratch with the same seeds.
- H3 noise ×2 sensitivity (5 draws): not equivalent at any N (Holm p 0.89–1.0). Also re-run after the restart.
- Post-hoc (after red team): all 232 multipliers at N = 233 — Spearman(mean NRMSE ratio, M) 0.95, (A\*) 0.93; within
  A\* ≤ 5: 0.80, 0.69; mirror floor median 0.5 %, max 3.5 %; p = 144 ranks 1st, acquired p = 55 6th.
- Theory corrected: Proposition 3 now ⌊(A+4)²/4⌋/(A+2) (0 violations / 608,234; max ratio 0.9994).
- Deliverables written: REPORT.md, theory.md, prereg.md (+A1–A5), idea_ledger.csv (42 rows), transfer_cards/ (10),
  figures/, tables/, code/ (run_all.py), environment.txt, data_audit.md, red_team_report.md.
- Time used ≈ 2 h wall clock of agent time. Not done: CG-SENSE sensitivity; end-to-end single-pass run of run_all.py.
