# mri-sampling — continued fractions, Zaremba's conjecture and radial MRI spoke ordering

Preprint, code and full research record for a two-round, pre-registered study of whether multiplicative spoke
orderings x_n = n·p mod N on an equidistant grid, with p chosen by the continued fraction of p/N (Zaremba), extend
golden-angle/RAGA behaviour to any spoke count N.

Garrett M. Gloeb, University of Nebraska Medical Center, Omaha, Nebraska, USA.

**Paper:** [`manuscript/continued_fractions.pdf`](manuscript/continued_fractions.pdf) (LaTeX source in `paper/`).

## Main results

- **Theory (positive).** Every sliding window of a multiplicative ordering is a rotated prefix. Its worst-window
  coverage M (window length × largest gap / N; 1 = perfect) satisfies M < ⌊(A+4)²/4⌋/(A+2), where A is the largest
  partial quotient. The bound is verified on all 608,234 multipliers with 20 ≤ N ≤ 2000 and is 97.5–99.9 % tight in
  every class. Every such N has an ordering with M ≤ 2.41, against 1.89 for the golden angle.
- **Practical warning.** Rounding N/φ, as one patent does, is worse by ≥ 0.2 in M for 80 % of N, and sometimes
  catastrophically so (e.g. N = 1000).
- **Images (mostly negative, pre-registered).**
  - On real phantom data, reconstruction error ranks multipliers by M (Spearman 0.95). Among reasonable multipliers,
    though, differences are a few per cent.
  - At non-Fibonacci N the Zaremba ordering performs like the golden angle. It is worse at Fibonacci-length windows and
    better at the full grid.
  - Under CG-SENSE at new spoke counts and a new object (round v2) it was on average up to 12 % worse at
    non-Fibonacci windows. The M–error association held (Spearman 0.85, fragile).
  - Window-targeted grid orderings did not beat the golden angle at their target windows.
  - Grid Toeplitz kernels were exact. Our assembly was slower for a single pass of frames; the reviewer's leaner
    version was 3.8–4.9× faster (post hoc).
  - Overall, 7 of 15 pre-registered hypotheses were supported, three of them arithmetic (paper, Table 2).
- **Data finding.** The RAGA phantom data and the PTB 3D GRPE phantom use *doubled* golden angles on full spokes. As
  k-space lines, that is an A = 4 ordering, not the Fibonacci one.

## Layout

| Path | Contents |
|---|---|
| `protocol/` | Study protocol, data brief and templates written before the study |
| `pilot/` | The owner's pilot computation (seen before pre-registration) |
| `data/` | `mri_manifest.tsv` (checksums, URLs) and `fetch_all.sh` (raw data are not in the repo) |
| `results/` | Round v1: `REPORT.md`, `prereg.md` (frozen + amendments), `research_log.md`, `theory.md`, `data_audit.md`, `idea_ledger.csv`, `transfer_cards/`, `red_team_report.md`, `tables/`, `figures/`, `code/` |
| `results_v2/` | Round v2: `prereg_v2.md`, `research_log_v2.md`, `red_team_report_v2.md`, `tables/`, `figures/`, `code/`, `red_team_code_v2/` |
| `paper/` | Preprint: LaTeX source, bibliography, figures, compiled PDF |
| `manuscript/` | Reserved for the peer-reviewed manuscript (empty for now) |

## Reproduce

```bash
python -m venv venv && . venv/bin/activate
pip install numpy scipy pandas matplotlib scikit-learn statsmodels h5py numba finufft scikit-image sigpy
bash data/fetch_all.sh --needed      # ~0.5 GB from Zenodo, MD5-checked
cd results/code && python run_all.py          # round v1 (~2 h on 2 cores)
cd ../../results_v2/code && python run_v2.py  # round v2 (~40 min)
```

Exact package versions are in `results/environment.txt` and `results/requirements_freeze.txt`. Seeds are fixed.

## Integrity notes

- Pre-registrations were frozen before outcome data: v1 `head -n 131 results/prereg.md | sha256sum` →
  `7adecc12…6af2`, and v2 `head -n 89 results_v2/prereg_v2.md | sha256sum` → `c83ee3a8…2b18`.
- Amendment timestamps in v1 were first typed as estimates; they are corrected append-only (amendment A5). The order of
  events (amendment before outcome) is unaffected.
- Post-hoc analyses, added after the red-team review, are labelled as such.

## Data

RAGA data: Scholand et al., Zenodo doi:10.5281/zenodo.12728657 (CC BY 4.0). PTB data: Zenodo records 4600937 (cite
doi:10.5281/zenodo.3647967), 13207352, 20347380 (CC BY 4.0). Please cite the original records when using them.

## AI assistance

The protocol and study was written by the repository owner. Analyses, code, figures, logs and the paper draft were produced by the author and reviewed by an
AI agent (Claude Opus 5.5, Anthropic) following that protocol. Independent instances reviewed each round (`results/red_team_report.md`, `results_v2/red_team_report_v2.md`).

## Licence

- **Code** (all `*.py`, `*.sh` and other source files): MIT License, see [`LICENSE`](LICENSE).
- **Paper, text, figures, tables and result files**: Creative Commons Attribution 4.0 International (CC BY 4.0), see
  [`LICENSE-CC-BY-4.0.txt`](LICENSE-CC-BY-4.0.txt).
- **Raw data** are not redistributed here; they remain under their original Zenodo licences (CC BY 4.0).

© 2026 Garrett M. Gloeb.
