# Data audit (P0)

## 1. Checksums against `mri_manifest.tsv` (MD5)

| record | file | bytes | delivered in pack | present here | MD5 ok |
|---|---|---|---|---|---|
| 12728657 | data_bin_ga.cfl | 367948800 | no: | no | — |
| 12728657 | data_bin_ga.hdr | 52 | yes | yes | yes |
| 12728657 | data_bin_raga.cfl | 217152000 | no: | no | — |
| 12728657 | data_bin_raga.hdr | 52 | yes | yes | yes |
| 12728657 | data_bin_raga_ind.cfl | 30160 | yes | yes | yes |
| 12728657 | data_bin_raga_ind.hdr | 49 | yes | yes | yes |
| 12728657 | data_invivo_ga.cfl | 362400000 | no: | no | — |
| 12728657 | data_invivo_ga.hdr | 51 | yes | yes | yes |
| 12728657 | data_invivo_raga.cfl | 361920000 | no: | no | — |
| 12728657 | data_invivo_raga.hdr | 51 | yes | yes | yes |
| 12728657 | data_invivo_raga_ind.cfl | 30160 | yes | yes | yes |
| 12728657 | data_invivo_raga_ind.hdr | 48 | yes | yes | yes |
| 12728657 | data_res_S0021.cfl | 1548288 | yes | yes | yes |
| 12728657 | data_res_S0021.hdr | 50 | yes | yes | yes |
| 12728657 | data_res_S0021_ind.cfl | 168 | yes | yes | yes |
| 12728657 | data_res_S0021_ind.hdr | 47 | yes | yes | yes |
| 12728657 | data_res_S0055.cfl | 4055040 | yes | yes | yes |
| 12728657 | data_res_S0055.hdr | 50 | yes | yes | yes |
| 12728657 | data_res_S0055_ind.cfl | 440 | yes | yes | yes |
| 12728657 | data_res_S0055_ind.hdr | 47 | yes | yes | yes |
| 12728657 | data_res_S0089.cfl | 6561792 | yes | yes | yes |
| 12728657 | data_res_S0089.hdr | 50 | yes | yes | yes |
| 12728657 | data_res_S0089_ind.cfl | 712 | yes | yes | yes |
| 12728657 | data_res_S0089_ind.hdr | 47 | yes | yes | yes |
| 12728657 | data_res_S0233.cfl | 17178624 | yes | yes | yes |
| 12728657 | data_res_S0233.hdr | 51 | yes | yes | yes |
| 12728657 | data_res_S0233_ind.cfl | 1864 | yes | yes | yes |
| 12728657 | data_res_S0233_ind.hdr | 48 | yes | yes | yes |
| 12728657 | data_res_S0377.cfl | 27795456 | no: | yes | yes |
| 12728657 | data_res_S0377.hdr | 51 | yes | yes | yes |
| 12728657 | data_res_S0377_ind.cfl | 3016 | yes | yes | yes |
| 12728657 | data_res_S0377_ind.hdr | 48 | yes | yes | yes |
| 12728657 | data_res_S0987.cfl | 72769536 | no: | yes | yes |
| 12728657 | data_res_S0987.hdr | 51 | yes | yes | yes |
| 12728657 | data_res_S0987_ind.cfl | 7896 | yes | yes | yes |
| 12728657 | data_res_S0987_ind.hdr | 48 | yes | yes | yes |
| 12728657 | data_res_S1597.cfl | 117743616 | no: | yes | yes |
| 12728657 | data_res_S1597.hdr | 52 | yes | yes | yes |
| 12728657 | data_res_S1597_ind.cfl | 12776 | yes | yes | yes |
| 12728657 | data_res_S1597_ind.hdr | 49 | yes | yes | yes |
| 13207352 | 2D_GRad_map_t1.h5 | 4748844 | yes | yes | yes |
| 20347380 | t1_golden_radial.h5 | 18646656 | yes | yes | yes |
| 20347380 | t1_golden_radial.npy | 18432128 | yes | yes | yes |
| 20347380 | t1_golden_radial.seq | 412996 | yes | yes | yes |
| 20347380 | t1_golden_radial_header.h5 | 3450464 | yes | yes | yes |
| 20347380 | t1_golden_radial_timestamps.npy | 3328 | yes | yes | yes |
| 4600937 | 3DRPE_Lowres.h5 | 20944408 | yes | yes | yes |
| 4600937 | 3DRPE_Lowres_Dualecho.h5 | 41870744 | no: | no | — |
| 4600937 | README.txt | 2919 | yes | yes | yes |
| 4600937 | ResPhantom_CV_nav_GRPE_itl_ismrmrd.h5 | 192121832 | no: | yes | yes |

Manifest rows: 50; present here: 45; MD5 verified: 45.

## 2. RAGA resolution sets (zenodo 12728657)

| N | k-space dims (readout × spoke × coil) | `_ind` is a permutation | `_ind[n] = n·F(k−1) mod N` | echo centroid (samples) |
|---|---|---|---|---|
| 21 | 512 × 21 × 18 | True | True | 256.49 |
| 55 | 512 × 55 × 18 | True | True | 256.48 |
| 89 | 512 × 89 × 18 | True | True | 256.48 |
| 233 | 512 × 233 × 18 | True | True | 256.48 |
| 377 | 512 × 377 × 18 | True | True | 256.49 |
| 987 | 512 × 987 × 18 | True | True | 256.48 |
| 1597 | 512 × 1597 × 18 | True | True | 256.48 |

Other RAGA-record headers (only `.hdr`/`_ind` delivered; large `.cfl` not fetched by owner choice):

- `data_bin_ga`: dims [1, 400, 1597, 18, 1, 1, 1, 1, 1, 1, 4, 1, 1, 1, 1, 1]
- `data_bin_raga`: dims [1, 400, 377, 18, 1, 1, 1, 1, 1, 1, 10, 1, 1, 1, 1, 1]
- `data_invivo_ga`: dims [1, 400, 755, 30, 1, 1, 1, 1, 1, 1, 5, 1, 1, 1, 1, 1]
- `data_invivo_raga`: dims [1, 400, 754, 30, 1, 1, 1, 1, 1, 1, 5, 1, 1, 1, 1, 1]

## 3. PTB ISMRMRD / numpy files

- `zenodo_13207352/2D_GRad_map_t1.h5`: 443 acquisitions; samples/acq [256]; channels [4]; trajectory dims [0, 2]
- `zenodo_20347380/t1_golden_radial_header.h5`: 400 acquisitions; samples/acq [360]; channels [1]; trajectory dims [2]
- `zenodo_4600937/3DRPE_Lowres.h5`: 4609 acquisitions; samples/acq [128]; channels [4]; trajectory dims [0]
- `zenodo_4600937/ResPhantom_CV_nav_GRPE_itl_ismrmrd.h5`: 16384 acquisitions; samples/acq [256]; channels [4]; trajectory dims [3]
- `zenodo_20347380/t1_golden_radial.npy`: array (360, 400, 16) complex64; timestamps (400,), median spacing 5000 (native units)

## 4. Holdout (fixed by protocol §6, created before any outcome analysis)

- H2 holdout: N = 89 (data_res_S0089 not opened for outcome metrics before P4).
- H3 holdout: N = 300 and 500.
- Random-permutation seed: 20261128.

## 5. Geometry convention (established while setting up PC3)

- Columns of `data_res_S*` are stored in **grid order**: column j is the full spoke with direction **2πj/N** (directions over 2π). Reconstructing with angle j·π/N, or with the `_ind` permutation applied, gives a scrambled image; j·2π/N gives a clean phantom (see `figures/pc3_convention.png`). Every delivered N is odd, so the N directions give N distinct lines; the even Fibonacci numbers (34, 144, 610) are absent from the record, consistent with this convention.
- `_ind[n]` is the column acquired at time n, i.e. the acquired direction sequence is 2π·(n·F(k−1) mod N)/N.
- As k-space **lines** (mod π), column j is line m = 2j mod N on the π-grid; line m is stored in column m·(N+1)/2 mod N. The acquired sequence of lines is therefore m_n = n·(2F(k−1) mod N) = n·F(k−3) mod N:

| N | direction multiplier F(k−1) | A\* (directions) | line multiplier 2F(k−1) mod N | its continued fraction | A\* (lines) |
|---|---|---|---|---|---|
| 21 | 13 | 1 | 5 | [4, 5] | 5 |
| 55 | 34 | 1 | 13 | [4, 4, 3] | 4 |
| 89 | 55 | 1 | 21 | [4, 4, 5] | 5 |
| 233 | 144 | 1 | 55 | [4, 4, 4, 3] | 4 |
| 377 | 233 | 1 | 89 | [4, 4, 4, 5] | 5 |
| 987 | 610 | 1 | 233 | [4, 4, 4, 4, 3] | 4 |
| 1597 | 987 | 1 | 377 | [4, 4, 4, 4, 5] | 5 |

- The protocol frames everything in lines on the π-grid; H2 orderings are realised by selecting column m·(N+1)/2 mod N for line m. Because the phantom is static this is exact (apart from the transient below).
- Readout: 512 samples, 2× oversampled; echo centroid ≈ 256.48 samples with a small anisotropic component (≈ −0.17 cos 2θ samples at N = 233). A per-dataset model a + b cos2θ + c sin2θ is fitted to the echo centroid of all spokes and applied to every subset (calibration; identical for every ordering).
- Signal transient: the first acquired spoke (column 0 = line 0) is ≈ 12 % brighter at k = 0; spokes 2–5 within ±2 %; steady state afterwards (acquisition-decile means within 0.3 %).
