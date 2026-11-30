# Transfer card TC02 — The (time, angle) set of a multiplicative ordering is a Korobov lattice

- **Lens:** quasi-Monte Carlo (good lattice points, Korobov rank-1 lattice rules, discrepancy, Koksma–Hlawka).
- **Formal structure:** the N points (n/N, n·p/N mod 1), n = 0…N−1, in the unit torus.
- **Where it appears:** Zaremba's "bons treillis" (1972); 2D Korobov lattices whose discrepancy is controlled by the partial
  quotients of p/N (sum of partial quotients; Borda 2024, doi:10.1007/s10231-024-01440-4; Bykovskii-type bounds surveyed in
  arXiv:1407.2380).
- **Tool imported:** discrepancy of 2D Korobov lattices ≲ (Σ a_i)/N; a time window [s, s+w) is a horizontal strip of the
  lattice, so a low-discrepancy lattice gives every window an angle set with low 1D discrepancy.
- **Correspondence:** acquisition time ↔ first coordinate; spoke angle ↔ second coordinate; sliding window ↔ strip;
  Zaremba's "good p" ↔ good spoke multiplier.
- **Where it breaks:** star discrepancy is anchored at the origin and averages over boxes, while M is a worst-case gap
  statistic; the lattice view treats time as periodic (true here: x_{n+N} = x_n).
- **Prediction:** across p at fixed N, Spearman(2D star discrepancy, M) ≥ 0.8; the M-optimal p is within the best 10 % of p
  by discrepancy.
- **Test:** exact 2D star discrepancy (O(N²) per p) for every p at N ∈ {101, 144, 233, 256} (exploratory).
- **Null:** ρ < 0.5, or M-optimal p ranked poorly by discrepancy.
- **Confounds:** discrepancy also penalises time-angle correlation that M ignores.
- **Scores:** novelty 3 (QMC link stated in the protocol; MRI use of Korobov lattices for spoke order not found) ·
  testability 5 · information value 3 · cost 1 h
- **Lane:** exploratory
- **Outcome:** ledger L08.
