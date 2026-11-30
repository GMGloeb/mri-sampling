# Transfer card TC06 — Zaremba orderings as bounded-complexity periodic approximants

- **Lens:** quasicrystals (Fibonacci chain, periodic approximants, Sturmian words).
- **Formal structure:** the cyclic word of gap lengths (long/short/middle) around the circle for each prefix.
- **Where it appears:** Fibonacci chain and its periodic approximants; Sturmian/rotation words have complexity n+1
  (Morse–Hedlund); gaps problems in cut-and-project sets (Haynes, Koivusalo, Sadun, Walton 2016, cited in arXiv:1707.04094).
- **Tool imported:** factor complexity of rotation words; approximant ↔ rational rotation.
- **Correspondence:** RAGA ↔ periodic approximant of the Fibonacci chain; Zaremba ordering ↔ approximant of a
  bounded-type (but not golden) rotation.
- **Where it breaks:** every rational rotation word is a Sturmian approximant regardless of A\*, so complexity alone cannot
  separate good from bad p; only the gap-length ratios do, which is TC01 again.
- **Prediction:** no information beyond TC01 (the ratio of long to short gap ≤ A\*+1 is the same statement).
- **Test:** none run (redundant with TC01; analogy only).
- **Scores:** novelty 1 · testability 2 · information value 1 · cost 1 h
- **Lane:** not taken forward (triaged out)
- **Outcome:** killed at triage (no computation that could come out the other way beyond TC01).
