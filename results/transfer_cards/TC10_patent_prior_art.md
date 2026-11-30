# Transfer card TC10 — The nearest-golden multiplier round(N/φ) (Stemmer 2014) as the natural competitor

- **Lens:** MRI engineering practice / patent literature.
- **Formal structure:** for arbitrary N, p_g = the integer nearest N/φ that is coprime to N.
- **Where it appears:** A. Stemmer, US 10,067,212 B2 (Siemens; priority 7 Aug 2014): prime N, increment Δk ≈ N/γ on a
  π/N grid; uniformity of windows asserted but "not proven with mathematical rigor" (patent text, read via Google Patents).
  Also Koktzoglou et al., US 10,120,048 B2 (priority 28 Jul 2014): coprime multipliers m on a 180°/N grid chosen for small
  steps; no window analysis.
- **Tool imported:** the ordering itself, as a comparator.
- **Correspondence:** p_g is the convergent-free "closest to golden" choice; the Zaremba choice optimises the whole
  continued fraction.
- **Where it breaks:** n/a.
- **Prediction:** p_g agrees with the golden head of the expansion (1,1,1,…) but its tail is unconstrained, so for a
  material fraction of N (≥ 20 %) A\*(p_g, N) > 5 and M(p_g) − M(Zaremba) ≥ 0.2.
- **Test:** pre-registered secondary H1c on the full H1 enumeration.
- **Null:** fraction of N with M(p_g) − M_Z ≥ 0.2 below 5 %.
- **Scores:** novelty 4 (direct comparison not found) · testability 5 · information value 5 · cost 0.3 h
- **Lane:** pre-registered secondary (H1c), reported separately from H1a/H1b.
- **Outcome:** ledger L03.
