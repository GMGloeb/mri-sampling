# Agent brief — Diophantine angle sequences for radial MRI (project #1)

## Question
Golden-angle radial MRI works because the three-gap (Steinhaus) theorem keeps the spokes {nφ} nearly evenly spread for every
prefix length. Rational approximation of golden angles (RAGA; Scholand et al., MRM 2024, doi:10.1002/mrm.30247) replaces the
irrational step with a Fibonacci ratio on an evenly spaced grid. Explore which other number-theoretic angle sequences (other
badly approximable numbers, noble numbers, other continued-fraction convergent pairs, low-discrepancy sequences) do as well or
better, first in 2D and then in 3D, where no clean three-gap theorem exists.

Research only. Phantom and volunteer data; no clinical claims.

## Data in this folder
`data/zenodo_12728657/` — **RAGA paper data** (CC BY 4.0, doi:10.5281/zenodo.12728657), BART `.cfl/.hdr` format.
- `data_res_S{0021,0055,0089,0233,0377,0987,1597}` — single-slice NIST T1 phantom, FLASH, 512 readout samples × N spokes × 18 coils
  (dims from the .hdr files). `_ind` files hold the spoke order. **Verified here: for every N, spoke n sits at index
  n·F(k−1) mod F(k) with N = F(k)** (13/21, 34/55, 55/89, 144/233, 233/377, 610/987, 987/1597).
  So RAGA is multiplication by a Fibonacci number modulo the next one; replace the pair to test other sequences.
- `data_bin_{ga,raga}` (+ `_ind`) — single-shot IR FLASH phantom, golden-angle vs RAGA; `data_bin_ga` is 400 × 1597 × 18 × 4 frames.
- `data_invivo_{ga,raga}` (+ `_ind`) — in vivo (cardiac volunteer per the paper), 400 × ~755 × 30 coils × 5.
- Large files (> 25 MB) are **not** here yet: run `bash fetch_large_files.sh` on a machine that can reach zenodo.org.
  It downloads the 9 large files (≈1.76 GB) and checks each MD5 against `mri_manifest.tsv`. Small files are already here and verified.

`data/zenodo_4600937/` — PTB 3D golden-angle radial phase-encoding (GRPE) resolution phantom, ISMRMRD `.h5` (CC BY 4.0). The 3D case.
`data/zenodo_13207352/` — PTB 2D dynamic golden radial T1MES phantom, ISMRMRD `.h5`, trajectory stored in file (CC BY 4.0).
`data/zenodo_20347380/` — PTB continuous golden-angle radial T1 mapping (May 2026): Pulseq `.seq`, raw readouts (`.npy`/`.h5`),
timestamps (CC BY 4.0). The `.seq` file means a new angle scheme can be written as a Pulseq sequence for a real scanner.

`mri_manifest.tsv` — all 50 files across the four records: size, MD5, URL, and whether delivered here.

## Not included (owner action needed)
- **fastMRI** (NYU/FAIR, ~1.35 TB knee k-space; Cartesian 2D TSE): each dataset requires the owner to sign up and agree to its
  data sharing agreement at https://fastmri.med.nyu.edu/. Do not pull it from the S3 bucket without that agreement.
- **mridata.org** (Stanford fully sampled 3D FSE knees, CC BY-NC 4.0): use of the site is subject to its Terms of Service; the
  owner should accept those before download.
- Code to clone: BART (https://github.com/mrirecon/bart; RAGA is implemented there), `ismrmrd` Python package,
  `pulseq`/`pypulseq`, fastMRI tools (https://github.com/facebookresearch/fastMRI).

## Suggested plan
1. Reproduce: reconstruct `data_res_S*` with BART (`bart nufft` / `bart pics`), recompute the point-spread function and
   sidelobe-to-peak ratio (SPR) as in the RAGA paper.
2. Theory side: for each candidate sequence compute the angular gap multiset for every prefix length (three-gap check), the max/min
   gap ratio, and the star discrepancy; for rational schemes, n·p mod q, look at how the gaps depend on the continued fraction of p/q.
3. Retrospective subsampling: since the phantom sets are evenly spaced grids of F(k) spokes, any scheme that picks subsets of a
   grid of size F(k) can be simulated exactly from `data_res_S1597` (fetch it). Compare SPR, NRMSE and SSIM against GA and RAGA.
4. 3D: on the PTB GRPE data, compare golden-means phase-encoding orders with alternatives (e.g. Kronecker sequences from cubic
   irrationals, Fibonacci-lattice analogues); quantify coverage with discrepancy and nearest-neighbour gap statistics.

## Licences and citation
Cite each Zenodo DOI. RAGA paper: Scholand N, et al. Rational approximation of golden angles: accelerated reconstructions for
radial MRI. Magn Reson Med 2024. PTB datasets: cite the DOI given in each record (the GRPE README asks for doi:10.5281/zenodo.3647967).
