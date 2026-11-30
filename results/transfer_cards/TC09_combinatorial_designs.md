# Transfer card TC09 — Non-multiplicative orderings: van der Corput beats prefixes but loses sliding windows

- **Lens:** combinatorial designs / low-discrepancy sequences (bit-reversal / van der Corput, permutation polynomials,
  Costas arrays).
- **Formal structure:** a permutation σ of ℤ/N; prefix statistic M_prefix and sliding statistic
  M_slide = max over s, w of w·maxgap(σ(s..s+w−1))/N.
- **Where it appears:** van der Corput sequence (radical inverse) is the classical 1D low-discrepancy sequence; bit-reversal
  view ordering in MRI/CT.
- **Tool imported:** for N = 2^m the bit-reversal ordering has w·maxgap/N < 2 for every prefix.
- **Correspondence:** multiplicative orderings satisfy rotation equivalence (M_slide = M_prefix, Proposition in theory.md);
  bit-reversal does not.
- **Where it breaks:** bit-reversal needs N = 2^m (or a mixed radix).
- **Prediction:** at N = 256 and 512, bit-reversal M_prefix < 2.0 (better than any multiplicative p at that N), but
  M_slide ≥ 3 (worse than the Zaremba ordering, whose M_slide = M_prefix ≈ 2.0–2.1).
- **Test:** exact computation (exploratory).
- **Null:** bit-reversal M_slide ≤ Zaremba M.
- **Scores:** novelty 2 · testability 5 · information value 4 · cost 0.5 h
- **Lane:** exploratory
- **Outcome:** ledger L11.
