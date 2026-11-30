# Theory notes — spoke orderings x_n = n·p mod N

Every statement is labelled **Theorem** (published, cited), **Proposition** (proved here, or verified by exhaustive
computation over a stated range), **Conjecture**, or **Observation** (empirical pattern). Scripts: `code/theory_checks.py`,
`code/pc_controls.py`, `code/h1_enumerate.py`, `code/h1_extras.py`; numbers in `tables/theory_checks.json`,
`tables/h1_summary.json`, `tables/h1_extras.json`.

## 0. Setting and notation

N evenly spaced lines (full spokes) on [0, π), indexed by ℤ/N. An ordering is a sequence x_0, x_1, …; the multiplicative
ordering is x_n = n·p mod N with gcd(p, N) = 1. For a window of w consecutive spokes starting at s, G_s(w) is the largest
cyclic gap (grid units) between the sorted points {x_s, …, x_{s+w−1}}; the prefix case s = 0 is G(w). The worst-window
coverage is M(p, N) = max_{3≤w≤N} w·G(w)/N (1 is perfect; any w points have G ≥ N/w, so w·G/N ≥ 1).

Continued fraction p/N = [0; a_1, …, a_m] (a_m ≥ 2), convergents p_k/q_k (q_{−1} = 0, q_0 = 1, q_m = N),
η_k = |q_k p − p_k N| (η_{−1} = N, η_0 = p, η_m = 0), so η_{k+1} = η_{k−1} − a_{k+1}η_k.

A\*(p, N) is the protocol's quantity: min over {p, N−p} of the largest partial quotient, a final 2 written as 1,1.
A_eff(p, N) is the same with the final quotient always counted as a_m − 1. Always A_eff ≤ A\*.

## 1. Rotation equivalence

**Proposition 1 (rotation equivalence; proof).** For the multiplicative ordering, every window is a rotation of the prefix
of the same length: {x_s, …, x_{s+w−1}} = x_s + {x_0, …, x_{w−1}} (mod N). Hence G_s(w) = G(w) for all s, and the
worst sliding-window coverage equals M(p, N). The same holds for an irrational rotation x_n = nα mod 1.

*Proof.* x_{s+n} = (s+n)p = sp + np = x_s + x_n (mod N). A rotation of the circle preserves the multiset of gaps. ∎

Verified directly (PC1) for 343,454 (s, w) windows over 58 orderings (N ≤ 233), 0 violations.

**Observation 1 (non-multiplicative orderings lose it).** The bit-reversal (van der Corput) ordering at N = 256 has the
best prefix value of any ordering checked (prefix M = 1.992) but its worst sliding window gives 2.977; at N = 512, 1.996
vs 2.988. The Zaremba orderings at the same N have M = 2.031 (N = 256, p = 75) and 2.078 (N = 512, p = 149) for prefixes
and sliding windows alike (TC09, `tables/h1_extras.json`).

## 2. Gaps are governed by the continued fraction

**Theorem 1 (three-distance theorem; Sós 1958, Świerczkowski 1959; see e.g. arXiv:1904.10815 §1, arXiv:2104.09089 §2).**
The points {0, α, …, (n−1)α} mod 1 cut the circle into gaps of at most three lengths, one being the sum of the other two;
the lengths and multiplicities are given by the continued fraction of α.

The explicit form used below was written from memory, not read from a source, so it is stated as a Proposition and was
verified by exhaustive computation:

**Proposition 2 (largest prefix gap of a rational rotation; exhaustive verification).** For 1 ≤ n ≤ N−1 write
n = r·q_k + q_{k−1} + s with 0 ≤ k < m, 1 ≤ r ≤ a_{k+1}, 0 ≤ s < q_k (these ranges tile [1, N−1]). Then the gap lengths
are η_k (n − q_k times), η_{k−1} − rη_k (s times) and η_{k−1} − (r−1)η_k (q_k − s ≥ 1 times), so
G(n) = η_{k−1} − (r−1)η_k. Verified for every 3 ≤ N ≤ 400, every p coprime to N and every n < N: 12,937,904 cases,
0 mismatches. The explicit lengths could not be re-read in a source in this session (web access ran out), so for
N > 400 Proposition 2 rests on the classical three-distance theorem (Theorem 1) in the form stated here; candidate
explicit references named by the red team, not read by the author: Alessandri & Berthé, L'Enseignement Math. 44 (1998);
Marklof & Strömbergsson, Amer. Math. Monthly (2017).

Note that at the last level (k = m−1), n ≤ N−1 forces r ≤ a_m − 1: the final partial quotient only ever acts as a_m − 1.
This is why the protocol's "final 2 → 1,1" convention is natural; it should be extended to every final quotient (A_eff).

## 3. A sharp bound on worst-window coverage

**Proposition 3 (bound; proof conditional on Proposition 2, plus exhaustive verification).** For all N and p coprime
to N,

  M(p, N) < ⌊(A + 4)²/4⌋ / (A + 2),   A = A_eff(p, N) ≤ A\*(p, N).

(The first version of this note stated the weaker (A+4)²/(4(A+2)); the red-team review pointed out that r is an
integer, which gives the floor. For even A the two coincide.)

*Proof.* By Proposition 1 it suffices to bound prefixes, and by the mirror symmetry p ↔ N−p (x ↦ −x preserves gaps) we
may take the expansion with the smaller A_eff. Fix n ≤ N−1 at level k as in Proposition 2. Then
n ≤ (r+1)q_k + q_{k−1} − 1 and G = η_{k−1} − (r−1)η_k. The convergents satisfy q_k η_{k−1} + q_{k−1} η_k = N (from
p_k q_{k−1} − p_{k−1} q_k = ±1). Put ρ = η_k/η_{k−1} ∈ [0, 1), u = q_{k−1}/q_k ∈ [0, 1]. Dividing,

  n·G/N < (r + 1 + u)(1 − (r−1)ρ) / (1 + uρ) =: h(u).

h is monotone in u (h′ has the sign of 1 − ρ(r+1)), so h ≤ max(h(0), h(1)).
- If ρ(r+1) > 1 the maximum is h(0) = (r+1)(1 − (r−1)ρ) < (r+1) − (r−1) = 2.
- Otherwise the maximum is h(1) = (r+2)(1 − (r−1)ρ)/(1+ρ), decreasing in ρ. Since η_{k−1} = a η_k + η_{k+1} with
  0 ≤ η_{k+1} < η_k (a = a_{k+1}), ρ > 1/(a+1); and at the last level r ≤ a_m − 1 with ρ = 1/a_m, which is the same as
  a = a_m − 1. So h(1) < (r+2)(a+2−r)/(a+2) ≤ ⌊(a+4)²/4⌋/(a+2), the maximum over integers r (r = a/2 or (a±1)/2).
Case 1 gives < 2 ≤ ⌊(a+4)²/4⌋/(a+2) (equality 2 at a = 1), and the right side increases with a ≤ A. ∎

Exhaustive check over every pair with 20 ≤ N ≤ 2000 (608,234 pairs), computed directly and independently of
Proposition 2: 0 violations; max M/bound = 0.9994. Per class, f(A)/bound = 0.975–0.9994; the A = 1 class reaches
1.9987 against the bound 2.

| A (A_eff) | 1 | 2 | 3 | 4 | 5 | 6 | 8 | 10 | 15 |
|---|---|---|---|---|---|---|---|---|---|
| bound ⌊(A+4)²/4⌋/(A+2) | 2.000 | 2.250 | 2.400 | 2.667 | 2.857 | 3.125 | 3.600 | 4.083 | 5.294 |
| observed max M | 1.999 | 2.195 | 2.372 | 2.625 | 2.831 | 3.092 | 3.572 | 4.059 | 5.277 |

Asymptotically the bound is A/4 + 3/2 + O(1/A), matching the fitted slope 0.243 of f(A\*) over A\* = 5…15.
Classical context (named by the red team, not read by the author): the irrational analogue — {nα} is quasi-uniform iff
α is badly approximable — is in Goda, arXiv:2404.16352 (building on Halton 1965); de Bruijn & Erdős (1949) give the
lower benchmark limsup n·(max gap) ≥ 1/ln 2 ≈ 1.44 for any sequence.

**Corollary 1.** If every N admits p with A_eff ≤ K, every N admits an ordering whose every sliding window satisfies
w·G/N < (K+4)²/(4(K+2)) — RAGA-type guarantees for every spoke count. Zaremba's conjecture is exactly the existence of
such K. Status: proved for a density-one set of N (**Theorem**, Bourgain & Kontorovich, Ann. Math. 180 (2014) 137–196);
claimed for all prime N (Shkredov, arXiv:2603.14116, preprint) and for all N with a large absolute constant (Zhang,
arXiv:2605.02518 v2, preprint, which states that reaching 5 "requires a new idea"). With K = 5 the corollary gives
M < 20/7 ≈ 2.857; Zaremba's K = 5 is a **Conjecture**. In practice the choice of p is simply argmin M (the A\* ≤ 5
constraint never binds for N ≤ 2000); the continued fraction supplies the *guarantee*, not the selection.

**Proposition 4 (computation, 20 ≤ N ≤ 2000).** Every N has p with A\* ≤ 5; only N = 54 and 150 need A\* = 5 (all others
≤ 4; 10 N reach A\* = 1, 854 need 2, 1085 need 3, 30 need 4). The M-optimal p over **all** p always has A\* ≤ 5, and
min_p M(p, N) ranges 1.905–2.407 (median 2.076; 99th percentile 2.187); the maximum, 2.407, is at N = 54.

## 4. The doubled golden angle, as lines

**Proposition 5 (identity).** The doubled golden ratio angle 2ψ_1 = 2π/φ used for full spokes over 2π (Scholand et al.
2024, Eq. 12) acts on lines (mod π) as rotation by π·(2/φ − 1) = π/φ³, and φ³ = 2 + √5 = [4; 4, 4, …].
*Proof.* 2 − φ = 1/φ² gives 2/φ − 1 = 1/φ³; x = 2+√5 satisfies x = 4 + 1/x. ∎
So, as k-space lines, the RAGA phantom data (2ψ_1 approximations 2F(k−1)/F(k)) are the A\* = 4–5 orderings
F(k−3)/F(k) (data_audit §5), not the Fibonacci A\* = 1 ordering.

**Observation 2.** Irrational prefixes up to n = 2000 (lines over π): golden angle M = 1.893; doubled golden angle (1/φ³)
M = 2.339; tiny golden angles ψ2…ψ4 M = 1.893 (their first quotient a only affects windows w ≲ a, which stay below 1.893), ψ5 1.932, ψ6 2.187,
ψ7 2.425; for every noble [0; a, 1, 1, …] the restriction to w ≥ 50 gives 1.893. The Lucas angle 99.5° read on lines gives
2.337.

## 5. Small steps cost coverage

**Proposition 6 (proof).** If the successive step is s = min(p, N−p)·180°/N, then A\*(p, N) ≥ ⌊180°/s⌋ − 1.
*Proof.* With p′ = min(p, N−p), p′/N = [0; a_1, …] with a_1 = ⌊N/p′⌋ = ⌊180°/s⌋, and (N−p′)/N = [0; 1, a_1 − 1, …].
Both expansions contain a quotient ≥ a_1 − 1 (if a_1 is the final quotient the protocol's convention can lower it by one,
still ≥ a_1 − 1). ∎ The exhaustive enumeration shows the bound is attained for every threshold tested (TC05).

**Qualification (red team).** A large *first* quotient only degrades windows shorter than about 180°/s (known for tiny
golden angles, Wundrak et al. 2015). With M taken over w ≥ 3 the best ordering with s ≤ 15° has median M 3.57, but with a
window floor of ⌈180/s⌉+1 it is 2.21 (red-team `tc05_w10.py`, N = 100…2000 step 3). So the "cost" of small steps is
mostly a small-window effect; worst cases persist for some N (max 4.26 at ≤ 15° even with the floor).

## 6. Bridge to quasi-Monte Carlo

**Observation 3.** The time–angle point set {(n/N, x_n/N)} of a multiplicative ordering is the 2D Korobov lattice with
generator (1, p), the object of Zaremba's original "good lattice points" problem. Its exact 2D star discrepancy ranks
multipliers similarly to M: Spearman 0.77–0.88 at N = 101, 144, 233, 256; the M-optimal p ranks 4th–11th by discrepancy
(TC02).

## 7. Open

**Conjecture 1 (restated after review).** sup over p, N with A_eff = A of M(p, N) equals ⌊(A+4)²/4⌋/(A+2). Supported by
f(A)/bound = 0.975–0.9994 and rising with N in every class; not proved. (The first statement, with (A+4)²/(4(A+2)), is
false for odd A.)

**Observation 4 (M's window floor).** M over w ≥ 3 over-penalises orderings whose large quotient is the first one. On
real data at N = 233 (post-hoc, all 232 multipliers, `tables/posthoc_h2.json`) M over w ≥ 10 ranks multipliers by
mean NRMSE about as well as M over w ≥ 3 (Spearman 0.96 vs 0.95; 0.80 vs 0.80 within A\* ≤ 5) on a window set that
includes w = 5 and 8; the red team, using windows w ≥ 10 only, found an A\* = 8 multiplier (p = 209) ranked 2nd. The
window floor should match the shortest window of interest.
