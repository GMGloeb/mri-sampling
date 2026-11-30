# Transfer card TC08 — The largest angular gap predicts the alias-free radius of each window (bridge to #3)

- **Lens:** signal processing (sampling theory; Ramanujan sums / Farey dictionaries from project #3).
- **Formal structure:** angular sampling set Θ_w ⊂ [0, π) with gaps g_i; its radial PSF.
- **Where it appears:** for equispaced angles Δθ the radial PSF is alias-free within radius ≈ 1/Δθ pixels (standard radial
  sampling result; Nyquist N_spokes = (π/2)·N_img ↔ alias-free over the FOV). Ramanujan-subspace / Farey dictionary
  analysis predicts which periodic components appear when a finite set of rationals p/N is sampled.
- **Tool imported:** r_free ≈ 1/G_max with G_max the largest gap in radians; Farey neighbours of p/N predict the angular
  periods of residual aliasing.
- **Correspondence:** angular gap ↔ sampling interval; streak onset radius ↔ Nyquist radius.
- **Where it breaks:** non-uniform sets have mixed aliasing; the onset is set by the largest gap only approximately.
- **Prediction:** across orderings and windows, r_onset · G_max (onset where |PSF| first exceeds 2·median-sidelobe level)
  is constant within ±25 %; SPR correlates with G_max more strongly (|ρ| larger) than with w alone.
- **Test:** trajectories only, N = 233 grid, H2 orderings × windows (exploratory).
- **Null:** coefficient of variation of r_onset·G_max > 0.4.
- **Scores:** novelty 2 · testability 5 · information value 3 · cost 1 h
- **Lane:** exploratory
- **Outcome:** ledger L09.
