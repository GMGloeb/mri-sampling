# Transfer card TC04 — Many good multipliers exist for every N (room for a second objective)

- **Lens:** additive combinatorics / expanders (Bourgain–Kontorovich; Shkredov; Zhang 2026).
- **Formal structure:** the set Z_A(N) = {p ≤ N/2 : gcd(p,N)=1, A\*(p,N) ≤ A}.
- **Where it appears:** Hensley's density heuristics; Shkredov (arXiv:2603.14116) gives Ω(q^{1−O(1/M)}) good numerators for
  large M; Bourgain–Kontorovich (Annals 180 (2014) 137–196) density-one result.
- **Tool imported:** #Z_A(N) grows like a power N^{2δ_A − 1}, where δ_A is the Hausdorff dimension of the bounded-type set
  (heuristic exponent; δ_5 is not read from a source here, so the exponent is fitted, not imported).
- **Correspondence:** good numerators ↔ good spoke multipliers; abundance ↔ freedom to optimise eddy-current step size.
- **Where it breaks:** A\* uses min over p and N−p, which roughly doubles counts; small N are noisy.
- **Prediction:** #Z_5(N) grows as a power of N with exponent between 0.4 and 0.8; #Z_5(N) ≥ 1 for every N ≥ 20 (H1a);
  #Z_5(N) ≥ 10 for all N ≥ 500.
- **Test:** count from the H1 enumeration; log–log fit (exploratory).
- **Null:** counts that stay O(1) or exponent outside [0.3, 0.9].
- **Scores:** novelty 1 · testability 5 · information value 2 · cost 0.2 h
- **Lane:** exploratory (computed alongside H1)
- **Outcome:** ledger L04.
