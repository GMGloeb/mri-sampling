# Transfer card TC03 — Five-distance theorem as the 3D analogue of three gaps

- **Lens:** homogeneous dynamics (space of lattices; Haynes & Marklof).
- **Formal structure:** a 2D Kronecker sequence nα⃗ mod ℤ² (the parameter square of a kooshball ordering) and the multiset
  of nearest-neighbour distances of its first w points.
- **Where it appears:** Haynes & Marklof, "A five distance theorem for Kronecker sequences" (arXiv:2009.08444): in two
  dimensions, at most five distinct nearest-neighbour distances (for the Euclidean norm); unbounded number of gaps in the
  higher-dimensional Steinhaus problem for almost every parameter (Ann. Sci. ÉNS 53 (2020) 537–557, doi:10.24033/asens.2427).
- **Tool imported:** bounded count of nearest-neighbour distance values for every prefix of a 2D Kronecker sequence.
- **Correspondence:** 3D spoke direction ↔ point in the parameter square (via an area-preserving map); prefix ↔ n ≤ w.
- **Where it breaks:** the area-preserving map from the square to the hemisphere distorts distances, so a bounded count in
  the square does not mean a bounded count on the sphere; rank-1 lattice (rational) versions have different counts.
- **Prediction:** in the parameter square, golden-means and plastic-number Kronecker sequences show ≤ 5 distinct NN distances
  for every prefix; rank-1 lattices (n/N, n g/N) also ≤ 5; on the sphere the counts are larger and grow with w.
- **Test:** H4 (exploratory) — exact distinct-distance counts (with a 1e-9 relative tolerance) on the torus.
- **Null:** counts > 5 in the square for the Kronecker sequences.
- **Scores:** novelty 2 · testability 5 · information value 3 · cost 2 h
- **Lane:** exploratory (H4)
- **Outcome:** ledger L10.
