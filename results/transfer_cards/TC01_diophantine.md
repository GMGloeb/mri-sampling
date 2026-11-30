# Transfer card TC01 — Three-distance theorem for rational rotations bounds the worst window

- **Lens (field):** Diophantine approximation (continued fractions, three-distance theorem, Ostrowski numeration).
- **Formal structure in this problem:** the orbit {n·p mod N : 0 ≤ n < w} of a rotation of the cyclic group ℤ/N; the
  statistic is w·(largest gap)/N, maximised over w.
- **Where that structure appears in the lens field:** the three-distance theorem (Sós 1958; Świerczkowski 1959): for n points
  {jα}, write n = r·q_k + q_{k−1} + s (1 ≤ r ≤ a_{k+1}, 0 ≤ s < q_k); the gaps are η_k, η_{k−1} − rη_k and
  η_{k−1} − (r−1)η_k, with η_k = ‖q_k α‖ (statement and notation as in arXiv:1904.10815 §1 and arXiv:2104.09089 §2).
- **Tool imported:** the explicit gap formula plus the identity q_k η_{k−1} + q_{k−1} η_k = 1.
- **Correspondence:** spoke ordering x_n = n·p mod N ↔ rotation by α = p/N; prefix length w ↔ n; the largest gap is
  η_{k−1} − (r−1)η_k; partial quotient a_{k+1} ↔ how many times r can grow before the gap structure refines.
- **Where it breaks:** for rational α the expansion terminates; at the last level the gaps reach 1 grid unit and the
  formula is cut off by the grid. The A\* convention (min over p and N−p, final 2 → 1,1) must be respected.
- **Prediction (written before H1):** substituting n ≈ (r+1)q_k + q_{k−1} gives
  n·L ≈ (r+1+u)(1−(r−1)t)/(1+ut) with t = η_k/η_{k−1} ≈ 1/(a_{k+1}+θ), u = q_{k−1}/q_k. Maximising over r gives
  f(A) ≈ (A+2+u+θ)²/(4(A+θ)) ≈ A/4 + 1 + O(1/A): f(1) ≈ 1.9–2.0, f(3) ≈ 2.2–2.4, f(5) ≈ 2.6–2.8, f(10) ≈ 3.5–3.9,
  bounded in N for fixed A, increasing in A, roughly linearly with slope ≈ 1/4 for large A.
- **Test:** H1 exhaustive enumeration (N = 20…2000).
- **Null / falsifier:** f(A) growing with N for fixed A, or not monotone in A, or slope far from 1/4.
- **Confounds:** the rational tail (last partial quotients) and the A\* convention; the four piloted N.
- **Scores:** novelty 2 (closest: classical three-distance literature; RAGA paper derives Fibonacci case) · testability 5 ·
  information value 4 · cost 1 h
- **Lane:** confirmatory (H1)
- **Outcome:** see idea ledger L01–L03.
