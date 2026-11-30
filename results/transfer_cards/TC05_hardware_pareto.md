# Transfer card TC05 — Small successive steps force a large first partial quotient (eddy-current trade-off)

- **Lens:** MRI physics and hardware (eddy currents favour small angle steps; tiny golden angles).
- **Formal structure:** for x_n = n·p mod N on a π-grid, the successive step is s = min(p, N−p)·180°/N; the first partial
  quotient of min(p,N−p)/N is ⌊N/min(p,N−p)⌋ ≈ 180°/s.
- **Where it appears:** tiny golden angles ψ_N = π/(τ+N−1) (Wundrak et al., IEEE TMI 2015 34(6):1262–1269; MRM 2016
  75(6):2372–2378; definition read in Scholand et al. MRM 2024 Eq. 3); their continued fraction is [0; N, 1, 1, 1, …].
- **Tool imported:** none beyond the continued-fraction identity; a two-objective (M, s) Pareto front.
- **Correspondence:** tiny golden angle index ↔ first partial quotient; eddy-current tolerance ↔ maximum step.
- **Where it breaks:** eddy currents depend on gradient waveform changes including readout direction reversal; the step
  metric is a proxy only.
- **Prediction:** A\* ≥ ⌊180°/s⌋ − 1, so for steps below ~36° every ordering has A\* ≥ 4; the Pareto front M(s) rises as
  s falls roughly like f(180°/s); the tiny-golden-angle ψ7 (23.63°) prefixes have M ≈ 3.0–3.6.
- **Test:** for each N (20–2000), Pareto front of (min step, M) over all p (exploratory, from the H1 enumeration).
- **Null:** orderings with step < 30° and M ≤ 2.2.
- **Scores:** novelty 3 (hardware trade-off mapped against A\* not found) · testability 5 · information value 4 · cost 1 h
- **Lane:** exploratory
- **Outcome:** ledger L05, L06.
